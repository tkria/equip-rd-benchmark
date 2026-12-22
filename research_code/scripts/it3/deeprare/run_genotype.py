#!/usr/bin/env python3
"""DeepRare pilot, genotype-aware mode (HPO terms + GRCh37 VCF + DeepRare's own Exomiser 14.1), host = Claude Haiku 5.5.

Sibling of run_hpo_only.py and built on its overlay (build_runtime): a throw-away runtime copy of the vendored DeepRare of the sibling
repository ``agentic_rd_multidisease_benchmark`` (read-only, never written), host claude-haiku-5-5, live web search disabled, BioLORD
dense retrieval, usage accounting + hard stop, keys from the gitignored .env. On top of that this runner
  * selects the pre-registered matrix (configs/poc.yaml iteration3.deeprare_pilot; choice recorded in docs/iteration3/decisions.md),
  * lifts each candidate VCF (work package wp_fig2_main, grpmax, leave-self-out) GRCh38 -> GRCh37 with CrossMap, counts unliftable
    records and asserts that the causal variant lifts,
  * overlays data.py (optional ``vcf_path`` per case) and diagnosis.py (the upstream diagnosisGene.py Exomiser block, spliced in verbatim),
  * points DeepRare's ExomiserRunner at Exomiser 14.1.0 + data 2402 (properties file written in the runtime copy only).
Phenotype input = the sampled profile of each disease (the phenopacket the other tools used). Case results are resumable.

    uv run python scripts/it3/deeprare/run_genotype.py --arm core --out data/interim/it3/deeprare_geno --budget-usd 110    # arms: pilot, core, hgdp
"""
from __future__ import annotations
import argparse, csv, gzip, json, os, re, shutil, subprocess, sys, threading, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts")); sys.path.insert(0, str(HERE))
import run_hpo_only as hpo  # noqa: E402  (reuses build_runtime, constants; its main() is not executed)

SIBLING, PYTHON, MODEL = hpo.SIBLING, hpo.PYTHON, hpo.MODEL
TOOLS = ROOT / "data/tools_it3/deeprare"
EXOMISER_SRC = TOOLS / "exomiser-cli-14.1.0"
EXOMISER_DATA = TOOLS / "exomiser_data"
EXOMISER_DATA_VERSION = "2402"
CROSSMAP = TOOLS / ".venv-geno/bin/CrossMap"
CHAIN = TOOLS / "liftover/hg38ToHg19.over.chain.gz"
HG19 = TOOLS / "liftover/hg19.fa"
JAVA_BIN = Path.home() / "miniforge3/envs/equip-rd-tools/lib/jvm/bin"
CONDA_LIB = Path.home() / "miniforge3/envs/equip-rd-tools/lib"      # libcurl for CrossMap's pyBigWig
WP = ROOT / "data/interim/it3/wp_fig2_main"
WP_HGDP = ROOT / "data/interim/it3/wp_fig4_main"
CATALOGUE = ROOT / "data/manifests/it3/catalogue_v2/causal_variants_it3_catalogue_v2.tsv"
BACKGROUNDS = ROOT / "data/manifests/it3/backgrounds_it3_1kg.tsv"
HP_JSON = ROOT / "data/raw/ontologies/hp_v2026-06-23.json"
CONTIG_ORDER = {f"chr{c}": i for i, c in enumerate([*map(str, range(1, 23)), "X", "Y", "M"])}
# iteration5.deeprare_v3: the second catalogue on the same backgrounds, candidate VCFs rebuilt with the same rule
CATALOGUE_V3 = ROOT / "data/manifests/it4/catalogue_v3/causal_variants_it4_catalogue_v3.tsv"
PROFILES_V3 = ROOT / "data/manifests/it4/catalogue_v3/phenotype_profiles_sampled.tsv"
WP_V3_1KG = ROOT / "data/interim/it5/wp_v3_1kg_grpmax"
WP_V3_HGDP = ROOT / "data/interim/it5/wp_v3_hgdp_grpmax_2pg"
STRATA = ["AD_missense", "AD_nonsense", "AR_missense", "AR_nonsense"]


# ----------------------------------------------------------------------------- selection
def _build(diseases: list[dict], bgs: list[dict], wp: Path, rule: str, lso: int, primary: float) -> list[dict]:
    runs = list(csv.DictReader(open(wp / "runs.tsv"), delimiter="\t"))
    uniq = {r["run_hash"]: r for r in csv.DictReader(open(wp / "unique_runs.tsv"), delimiter="\t")}
    index = {(r["gene"], r["background_id"]): r for r in runs
             if r["rule"] == rule and float(r["threshold"]) == primary and r["lso"] == str(lso)}
    out = []
    for d in sorted(diseases, key=lambda r: r["gene"]):          # fixed case order: gene, then background id
        for b in sorted(bgs, key=lambda r: r["background_id"]):
            r = index[(d["gene"], b["background_id"])]
            assert r["causal_retained"] == "1", f"causal variant filtered out for {d['gene']} {b['background_id']}"
            u = uniq[r["run_hash"]]
            out.append({"index": len(out), "gene": d["gene"], "stratum": d["stratum"], "disease_id": d["disease_ids"].split(";")[0],
                        "disease_name": d["disease_name"], "background_id": b["background_id"], "sample_id": b["sample_id"],
                        "population": b["population"], "run_hash": r["run_hash"], "n_candidates": int(r["n_candidates"]),
                        "causal_key": u["causal_key"], "vcf": str(wp / u["vcf"]), "phenopacket": str(wp / u["phenopacket"])})
    return out


def first_k_per_group(path: Path, k: int, groups: list[str] | None = None) -> list[dict]:
    bgs, seen = [], {}
    for b in sorted(csv.DictReader(open(path), delimiter="\t"), key=lambda r: (r["population"], r["sample_id"])):
        if groups is not None and b["population"] not in groups:
            continue
        seen[b["population"]] = seen.get(b["population"], 0) + 1
        if seen[b["population"]] <= k:
            bgs.append(b)
    return bgs


def select_cases(arm: str = "pilot") -> list[dict]:
    """pilot: the pre-registered 240-case matrix (config deeprare_pilot): first 5 genes per stratum (sorted gene symbol) x first 2
    backgrounds per 1KG population (sorted sample id). core: all catalogue diseases x the same 12 backgrounds (config deeprare_scaleup.core);
    the 240 pilot cases keep indices 0..239, the rest follow. hgdp: all diseases x first 2 backgrounds per HGDP group (deeprare_scaleup.hgdp)."""
    from equip_rd.config import iteration3
    if arm in ("core_v3", "hgdp_v3"):
        return select_cases_v3(arm)
    cfg = iteration3(); dp = cfg["deeprare_pilot"]; sc = cfg["deeprare_scaleup"]
    cat = list(csv.DictReader(open(CATALOGUE), delimiter="\t"))
    assert sorted({r["stratum"] for r in cat}) == STRATA
    primary = float(cfg["primary_threshold"])
    assert dp["rule"] == "grpmax" and dp["phenotype_profile"] == "sampled", dp
    if arm in ("pilot", "core", "replicate"):
        pilot_dis = [r for st in STRATA for r in sorted((r for r in cat if r["stratum"] == st), key=lambda r: r["gene"])[: dp["diseases_per_stratum"]]]
        bgs = first_k_per_group(BACKGROUNDS, dp["backgrounds_per_population"])
        pilot = _build(pilot_dis, bgs, WP, dp["rule"], 1, primary)
        assert len(pilot) == len(pilot_dis) * len(bgs) == 240
        if arm == "pilot":
            return pilot
        if arm == "replicate":
            # iteration4.deeprare_replicate: the 20 pilot diseases on the 12 core and 14 HGDP backgrounds, identical settings
            h = sc["hgdp"]
            hb = first_k_per_group(ROOT / "data/manifests/it3/backgrounds_it3_hgdp.tsv", h["backgrounds_per_group"], h["groups"])
            out = pilot + _build(pilot_dis, hb, WP_HGDP, h["rule"], h["lso"], primary)
            for i, x in enumerate(out):
                x["index"] = i
            assert len(out) == 520, len(out)
            return out
        c = sc["core"]
        assert c["rule"] == "grpmax" and c["lso"] == 1 and c["backgrounds_per_population"] == dp["backgrounds_per_population"] and c["diseases"] == "all"
        full = _build(cat, bgs, WP, c["rule"], c["lso"], primary)
        have = {(x["gene"], x["sample_id"]) for x in pilot}
        out = pilot + [x for x in full if (x["gene"], x["sample_id"]) not in have]
        for i, x in enumerate(out):
            x["index"] = i
        assert len(out) == len(cat) * len(bgs) and len({(x["gene"], x["sample_id"]) for x in out}) == len(out)
        return out
    assert arm == "hgdp"
    h = sc["hgdp"]
    assert h["rule"] == "grpmax" and h["lso"] == 0 and h["diseases"] == "all"
    bgs = first_k_per_group(ROOT / "data/manifests/it3/backgrounds_it3_hgdp.tsv", h["backgrounds_per_group"], h["groups"])
    assert len(bgs) == len(h["groups"]) * h["backgrounds_per_group"], len(bgs)
    out = _build(cat, bgs, WP_HGDP, h["rule"], h["lso"], primary)
    assert len(out) == len(cat) * len(bgs)
    return out


def select_cases_v3(arm: str) -> list[dict]:
    """iteration5.deeprare_v3: the 200 second-catalogue diseases x the iteration-3 DeepRare backgrounds, with the rule, threshold and
    leave-self-out setting of the first catalogue's arms. core_v3: first 2 backgrounds per 1KG population (deeprare_scaleup.core);
    hgdp_v3: first 2 per group of deeprare_scaleup.hgdp.groups. Case order: gene, then background id."""
    from equip_rd.config import iteration3
    cfg = iteration3(); dp = cfg["deeprare_pilot"]; sc = cfg["deeprare_scaleup"]
    primary = float(cfg["primary_threshold"])
    cat = list(csv.DictReader(open(CATALOGUE_V3), delimiter="\t"))
    assert sorted({r["stratum"] for r in cat}) == STRATA and len(cat) == 200, len(cat)
    if arm == "core_v3":
        c = sc["core"]
        bgs = first_k_per_group(BACKGROUNDS, dp["backgrounds_per_population"])
        out = _build(cat, bgs, WP_V3_1KG, c["rule"], c["lso"], primary)
    else:
        h = sc["hgdp"]
        bgs = first_k_per_group(ROOT / "data/manifests/it3/backgrounds_it3_hgdp.tsv", h["backgrounds_per_group"], h["groups"])
        out = _build(cat, bgs, WP_V3_HGDP, h["rule"], h["lso"], primary)
    assert len(out) == len(cat) * len(bgs), len(out)
    return out


def add_phenotypes(cases: list[dict]) -> None:
    labels = {}
    for n in json.loads(HP_JSON.read_text())["graphs"][0]["nodes"]:
        labels[n["id"].rsplit("/", 1)[-1].replace("_", ":")] = n.get("lbl", "")
    by_gene: dict[str, list[str]] = {}
    for c in cases:
        terms = [f["type"]["id"] for f in json.loads(Path(c["phenopacket"]).read_text())["phenotypicFeatures"]]
        assert terms, c["gene"]
        # the sampled profile is identical for every background of a disease (seed rule), check it
        assert by_gene.setdefault(c["gene"], terms) == terms, f"profile differs between backgrounds for {c['gene']}"
        c["hpo_terms"] = terms; c["labels"] = [labels.get(t, t) for t in terms]
    v3 = {r["gene"]: r["hpo_terms"].split(";") for r in csv.DictReader(open(PROFILES_V3), delimiter="\t")}
    if set(by_gene) <= set(v3):
        # second catalogue: no phenotype-only DeepRare arm exists, so check against the frozen sampled profiles (iteration5 design)
        bad = [g for g, t in by_gene.items() if sorted(v3[g]) != sorted(t)]
        assert not bad, f"phenotype profile differs from the frozen second-catalogue profiles for {bad}"
        return
    # and it is the same profile the phenotype-only DeepRare arm used
    ref = {c["gene"]: c["hpo_terms"] for c in hpo.make_cases(ROOT, None, "sampled")}
    bad = [g for g, t in by_gene.items() if ref.get(g) != t]
    assert not bad, f"phenotype profile differs from the HPO-only arm for {bad}"


# ----------------------------------------------------------------------------- liftover
def liftover(c: dict, lifted_dir: Path) -> dict:
    """GRCh38 -> GRCh37 with CrossMap. Returns per-case counts; raises if the causal variant does not lift."""
    tag = f"{c['gene']}.{c['sample_id']}"
    dest = lifted_dir / f"{tag}.vcf"; stats_f = lifted_dir / f"{tag}.liftover.json"
    if dest.exists() and stats_f.exists():
        return json.loads(stats_f.read_text())
    raw = lifted_dir / f"{tag}.crossmap.vcf"
    src = lifted_dir / f"{tag}.hg38.vcf"
    src.write_bytes(gzip.open(c["vcf"]).read())            # CrossMap reads plain VCF most reliably
    r = subprocess.run([str(CROSSMAP), "vcf", str(CHAIN), str(src), str(HG19), str(raw)], capture_output=True, text=True,
                       env=dict(os.environ, DYLD_FALLBACK_LIBRARY_PATH=str(CONDA_LIB)))
    if r.returncode != 0 or not raw.exists():
        raise RuntimeError(f"CrossMap failed for {tag}: {r.stderr[-500:]}")
    header, body = [], []
    for line in open(raw):
        (header if line.startswith("#") else body).append(line)
    n_in = sum(1 for l in open(src) if not l.startswith("#"))
    unmap = raw.with_name(raw.name + ".unmap")
    n_unmap = sum(1 for l in open(unmap) if not l.startswith("#")) if unmap.exists() else 0
    rows = [l.rstrip("\n").split("\t") for l in body]
    rows.sort(key=lambda f: (CONTIG_ORDER.get(f[0], 99), int(f[1])))
    ck = c["causal_key"].replace("chr", "", 1)               # chr2:215001636:G:A -> record ID 2:215001636:G:A
    hit = [f for f in rows if f[2] == ck]
    stats = {"gene": c["gene"], "sample_id": c["sample_id"], "n_input": n_in, "n_lifted": len(rows), "n_unliftable": n_unmap,
             "causal_hg38": c["causal_key"], "causal_lifted": bool(hit),
             "causal_hg19": f"{hit[0][0]}:{hit[0][1]}:{hit[0][3]}:{hit[0][4]}" if hit else "",
             "causal_gt": hit[0][9] if hit else ""}
    assert n_in == len(rows) + n_unmap, f"{tag}: {n_in} in != {len(rows)} lifted + {n_unmap} unmapped"
    assert hit, f"{tag}: causal variant {c['causal_key']} did NOT lift to GRCh37 (stats {stats})"
    assert len(hit) == 1, f"{tag}: causal variant appears {len(hit)} times after liftover"
    with open(dest, "w") as h:
        h.writelines(header)
        h.writelines("\t".join(f) + "\n" for f in rows)
    for p in (src, raw, unmap):
        if p.exists():
            p.unlink()
    stats_f.write_text(json.dumps(stats))
    return stats


# ----------------------------------------------------------------------------- runtime overlay
def build_genotype_runtime(runtime_dir: Path, retrieval: str) -> Path:
    runtime = hpo.build_runtime(runtime_dir, retrieval)

    def real_dir(d: Path) -> None:
        """Symlinked directory -> real directory of per-file symlinks (writes can never reach the read-only sibling repo)."""
        if d.is_symlink():
            target = Path(os.readlink(d)); d.unlink(); d.mkdir()
            for child in target.iterdir():
                if child.name != "__pycache__":
                    (d / child.name).symlink_to(child)

    def overlay(rel: str, text: str) -> None:
        p = runtime / rel
        real_dir(p.parent)
        if p.is_symlink() or p.exists():
            p.unlink()
        p.write_text(text, encoding="utf-8")
        assert not str(p.resolve()).startswith(str(SIBLING)), f"overlay {rel} resolves into the sibling repository"

    # data.py: the 'case' dataset passes an optional vcf_path as the 5th patient element (as DeepRare's Xinhua branch does)
    dt = (SIBLING / "vendor/DeepRare/data.py").read_text(encoding="utf-8")
    old = """                    phenotype_list,
                    phenotype_ids,
                ))
        elif self.dataset_name in ['hunan']:"""
    assert dt.count(old) == 1, "data.py case-branch anchor not found"
    new = """                    phenotype_list,
                    phenotype_ids,
                    *( [str(p['vcf_path'])] if 'vcf_path' in p and pd.notna(p['vcf_path']) and str(p['vcf_path']) else [] ),
                ))
        elif self.dataset_name in ['hunan']:"""
    overlay("data.py", dt.replace(old, new))

    # diagnosis.py: splice the upstream diagnosisGene.py Exomiser block (verbatim) into the instrumented runtime diagnosis.py
    gene_src = (SIBLING / "vendor/DeepRare/diagnosisGene.py").read_text(encoding="utf-8")
    m = re.search(r"    # Run Exomiser diagnosis inference\n.*?(?=\n\n    ### Return the patient information)", gene_src, re.S)
    assert m, "Exomiser block not found in diagnosisGene.py"
    block = m.group(0)
    dg = (runtime / "diagnosis.py").read_text(encoding="utf-8")
    assert not (runtime / "diagnosis.py").is_symlink()
    for old, new in [
        ("import torch\n", "import os\nimport torch\n"),
        ("from tools.llm_agent import Check_Agent, Check_Patient_Agent\n",
         "from tools.llm_agent import Check_Agent, Check_Patient_Agent\nfrom tools.exomizer_inference import ExomiserRunner\n"),
        ("    phenotype_ids = patient[3]\n", "    phenotype_ids = patient[3]\n    vcf_path = patient[4] if len(patient) > 4 else None\n"),
        ("\n    ### Return the patient information", "\n" + block + "\n\n    ### Return the patient information"),
    ]:
        assert dg.count(old) == 1, f"diagnosis.py anchor not found exactly once: {old!r}"
        dg = dg.replace(old, new)
    overlay("diagnosis.py", dg)

    # shared hard stop: the accounting in api/interface.py also sums a peer arm's usage log against a combined limit
    ia = (runtime / "api/interface.py").read_text(encoding="utf-8")
    old = '        if total + usd > float(_os.environ.get("DEEPRARE_HARD_STOP_USD", "60")):\n'
    assert ia.count(old) == 1 and not (runtime / "api/interface.py").is_symlink()
    peer = ('        _pp = _os.environ.get("DEEPRARE_PEER_USAGE_LOG"); _peer = 0.0\n'
            '        if _pp and _os.path.exists(_pp):\n'
            '            for _l in open(_pp):\n'
            '                try: _peer += _json.loads(_l)["usd_est"]\n'
            '                except Exception: pass\n'
            '        _comb = float(_os.environ.get("DEEPRARE_COMBINED_STOP_USD", "1e12"))\n'
            '        if total + _peer + usd > _comb:\n'
            '            open(path + ".STOP", "w").write("combined budget hard stop")\n'
            '            raise SystemExit("DEEPRARE COMBINED BUDGET HARD STOP")\n')
    overlay("api/interface.py", ia.replace(old, peer + old))

    # Exomiser 14.1.0 + hg19 data 2402: jar copied (26 KB), lib symlinked, own application.properties (the shipped one says 2410)
    ex = runtime / "exomiser"; ex.mkdir(exist_ok=True)
    shutil.copy2(EXOMISER_SRC / "exomiser-cli-14.1.0.jar", ex / "exomiser-cli-14.1.0.jar")
    if not (ex / "lib").exists():
        (ex / "lib").symlink_to(EXOMISER_SRC / "lib")
    props = (EXOMISER_SRC / "application.properties").read_text()
    props, n1 = re.subn(r"^exomiser\.hg19\.data-version=.*$", f"exomiser.hg19.data-version={EXOMISER_DATA_VERSION}", props, flags=re.M)
    props, n2 = re.subn(r"^exomiser\.phenotype\.data-version=.*$", f"exomiser.phenotype.data-version={EXOMISER_DATA_VERSION}", props, flags=re.M)
    assert n1 == 1 and n2 == 1
    # the shipped 14.1.0 file ends "logging.level.com.zaxxer.hikari=ERROR 17.0.7" (stray text; Spring refuses to start)
    props, n3 = re.subn(r"^(logging\.level\.com\.zaxxer\.hikari)=.*$", r"\1=ERROR", props, flags=re.M)
    assert n3 == 1
    (ex / "application.properties").write_text(props + f"\nexomiser.data-directory={EXOMISER_DATA}\n")
    return runtime


# ----------------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True); ap.add_argument("--limit", type=int, default=None, help="first N cases of the matrix (testing)")
    ap.add_argument("--only", default=None, help="comma list of gene.sample_id to run (testing)")
    ap.add_argument("--peer-out", default=None, help="other arm's output dir: its usage log is added to this arm's for the combined stop")
    ap.add_argument("--combined-stop-usd", type=float, default=None, help="limit on (this arm's usage-log total + peer's), same upper-bound scale")
    ap.add_argument("--arm", choices=("pilot", "core", "hgdp", "replicate", "core_v3", "hgdp_v3"), default="core")
    ap.add_argument("--compact-exomiser", action="store_true",
                    help="after a case finishes, keep only the top-20 gene list of DeepRare's internal Exomiser report (top20.json) and delete the HTML")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--budget-usd", type=float, default=None,
                    help="cap on NEW upper-bound spend of this arm; the baseline (usage already logged in --out at the first start) is stored in budget.json so restarts do not reset it")
    ap.add_argument("--timeout", type=int, default=3600); ap.add_argument("--attempts", type=int, default=2)
    ap.add_argument("--retrieval", choices=("biolord", "lexical"), default="biolord")
    ap.add_argument("--prepare-only", action="store_true", help="select cases and lift VCFs, do not call DeepRare")
    a = ap.parse_args()
    for line in (ROOT / ".env").read_text().splitlines():
        if "=" in line and not line.startswith("#"):
            k, v = line.split("=", 1); os.environ.setdefault(k, v)
    out = Path(a.out).resolve(); out.mkdir(parents=True, exist_ok=True)
    assert out.is_relative_to(ROOT / "data"), "outputs belong under data/ (gitignored)"

    cases = select_cases(a.arm); add_phenotypes(cases)
    if (out / "cases.json").exists():                      # indices of finished cases must never move (resumability)
        for o in json.loads((out / "cases.json").read_text()):
            n = cases[o["index"]]
            assert (n["gene"], n["sample_id"]) == (o["gene"], o["sample_id"]), f"case index {o['index']} changed between runs"
    todo = cases
    if a.only:
        want = set(a.only.split(",")); todo = [c for c in cases if f"{c['gene']}.{c['sample_id']}" in want]
    if a.limit:
        todo = todo[: a.limit]
    print(f"matrix: {len(cases)} cases, {len({c['gene'] for c in cases})} diseases, {len({c['background_id'] for c in cases})} backgrounds; running {len(todo)}", flush=True)
    sel_keys = ["index", "gene", "stratum", "disease_id", "disease_name", "background_id", "sample_id", "population", "run_hash", "n_candidates", "causal_key"]
    with open(out / "selection.tsv", "w") as h:
        h.write("\t".join(sel_keys) + "\n")
        for c in cases:
            h.write("\t".join(str(c[k]) for k in sel_keys) + "\n")
    (out / "cases.json").write_text(json.dumps(cases, indent=1))

    # liftover (small jobs; hg19.fa.fai already exists, so threads are safe)
    lifted = out / "lifted"; lifted.mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as lex:
        lstats = list(lex.map(lambda c: liftover(c, lifted), todo))
    for c in todo:
        c["lifted_vcf"] = str(lifted / f"{c['gene']}.{c['sample_id']}.vcf")
    ex_keys = ["gene", "sample_id", "n_input", "n_lifted", "n_unliftable", "causal_hg38", "causal_lifted", "causal_hg19", "causal_gt"]
    old = {}
    if (out / "liftover.tsv").exists():
        old = {(r["gene"], r["sample_id"]): r for r in csv.DictReader(open(out / "liftover.tsv"), delimiter="\t")}
    for s in lstats:
        old[(s["gene"], s["sample_id"])] = {k: str(s[k]) for k in ex_keys}
    with open(out / "liftover.tsv", "w") as h:
        h.write("\t".join(ex_keys) + "\n")
        for r in old.values():
            h.write("\t".join(r[k] for k in ex_keys) + "\n")
    print(f"liftover: {len(lstats)} VCFs lifted, unliftable records total {sum(s['n_unliftable'] for s in lstats)} of {sum(s['n_input'] for s in lstats)}; causal lifted in all", flush=True)
    for c in cases:                                        # path for every case so that cases.csv is complete and index-stable
        c.setdefault("lifted_vcf", str(lifted / f"{c['gene']}.{c['sample_id']}.vcf"))
    if a.prepare_only:
        return 0

    usage = out / "usage.jsonl"
    spent0 = sum(json.loads(l)["usd_est"] for l in open(usage)) if usage.exists() else 0.0
    bfile = out / "budget.json"
    bud = json.loads(bfile.read_text()) if bfile.exists() else {}
    if a.budget_usd is not None:
        bud = {"baseline_usd": bud.get("baseline_usd", spent0), "cap_new_usd": a.budget_usd}
    elif not bud:
        raise SystemExit("--budget-usd is required at the first start of an arm")
    bfile.write_text(json.dumps(bud))
    hard = bud["baseline_usd"] + bud["cap_new_usd"]
    print(f"budget: baseline ${bud['baseline_usd']:.2f} + new cap ${bud['cap_new_usd']:.2f} -> hard stop ${hard:.2f} (spent so far ${spent0:.2f})", flush=True)
    runtime = build_genotype_runtime(out / "runtime", a.retrieval)
    with open(runtime / "dataset/cases.csv", "w", newline="", encoding="utf-8") as h:
        w = csv.writer(h); w.writerow(["hpo_terms", "phenotype_labels", "ground_truth", "vcf_path"])
        for c in cases:                       # ground truth is stored for evaluation only (never given to the prompt)
            w.writerow([";".join(c["hpo_terms"]), ";".join(c["labels"]), c["disease_name"], c["lifted_vcf"]])
    res = out / "case"; res.mkdir(exist_ok=True)
    (out / "exomiser").mkdir(exist_ok=True); (out / "external").mkdir(exist_ok=True); (out / "logs").mkdir(exist_ok=True)
    env = os.environ.copy()
    env.update(HUGGINGFACE_HUB_CACHE=str(SIBLING / "external/huggingface/hub"), DEEPRARE_USAGE_LOG=str(usage),
               DEEPRARE_HARD_STOP_USD=str(hard), DEEPRARE_MAX_TOKENS="8000", TOKENIZERS_PARALLELISM="false",
               DEEPRARE_EMB_NPY=str(ROOT / "data/interim/it3/deeprare_embed/rds_biolord.npy"),
               DEEPRARE_EMB_IDS=str(ROOT / "data/interim/it3/deeprare_embed/rds_ids.txt"),
               **({"DEEPRARE_PEER_USAGE_LOG": str(Path(a.peer_out).resolve() / "usage.jsonl"), "DEEPRARE_COMBINED_STOP_USD": str(a.combined_stop_usd)}
                  if a.peer_out and a.combined_stop_usd else {}),
               PATH=str(JAVA_BIN) + os.pathsep + env["PATH"])

    def run(c):
        tag = f"{c['gene']}.{c['sample_id']}"
        if (out / "usage.jsonl.STOP").exists():
            return c["index"], "STOPPED"
        if list(res.glob(f"**/patient_{c['index']}.json")):
            return c["index"], "done-before"
        e = dict(env, DEEPRARE_CASE_ID=tag, DEEPRARE_EXTERNAL_LOG=str(out / "external" / f"{tag}.jsonl"))
        cmd = ["nice", "-n", "10", str(PYTHON), "main.py", "--model", "claude", "--claude_apikey", os.environ["ANTHROPIC_API_KEY"],
               "--claude_model", MODEL, "--openai_apikey", "unused", "--openai_model", "gpt-4o-mini",
               "--dataset_name", "case", "--results_folder", str(res), "--search_engine", "duckduckgo", "--seed", "42",
               "--case_indices", str(c["index"]),
               "--exomiser_jar", str(runtime / "exomiser/exomiser-cli-14.1.0.jar"),
               "--exomiser_save_path", str(out / "exomiser" / tag)]
        rc = None
        for attempt in range(1, a.attempts + 1):
            with open(out / "logs" / f"{tag}.log", "a") as log:
                log.write(f"\n=== attempt {attempt} ===\n"); log.flush()
                try:
                    rc = subprocess.run(cmd, cwd=runtime, env=e, stdout=log, stderr=subprocess.STDOUT, timeout=a.timeout).returncode
                except subprocess.TimeoutExpired:
                    rc = -9
            if list(res.glob(f"**/patient_{c['index']}.json")) or (out / "usage.jsonl.STOP").exists():
                break
        ok = bool(list(res.glob(f"**/patient_{c['index']}.json")))
        if ok and a.compact_exomiser:
            r = subprocess.run([str(PYTHON), str(ROOT / "scripts/it4/deeprare_compact_exomiser.py"), str(out / "exomiser" / tag)],
                               capture_output=True, text=True)
            if r.returncode != 0:
                return c["index"], f"ok, compaction FAILED: {r.stderr[-300:]}"
        return c["index"], ("ok" if ok else f"FAILED rc={rc}")

    t0 = time.time()
    with ThreadPoolExecutor(a.workers) as ex:
        for idx, rc in ex.map(run, todo):
            spent = sum(json.loads(l)["usd_est"] for l in open(usage)) if usage.exists() else 0.0
            print(f"case {idx} ({cases[idx]['gene']}.{cases[idx]['sample_id']}): {rc} | est. spend ${spent:.2f} | {time.time() - t0:.0f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
