#!/usr/bin/env python3
"""Build a ranking work package: per-run candidate VCFs + a runs manifest.

For each (case, background, condition) the candidate set is derived from the threshold-agnostic
frequency tables (``frequency_tables.py``) and written as one VCF (``it3_candidates``). Runs whose
candidate set + case + phenotype are identical share one Exomiser analysis (content hash), so e.g.
threshold-curve points that change nothing, or Fig 3 points that equal Fig 2, cost nothing extra.

A condition is {rule, threshold, lso}. The causal allele is injected with the genotype its
inheritance requires when the SAME frequency rule keeps it (decided from the panel record, as-is:
a background never contributed the spiked allele). A filtered causal allele is recorded
(causal_retained = 0) and not ranked.

Outputs under --out:
  runs.tsv        one row per (case, background, condition) -> run_hash, causal_retained, n_candidates
  unique_runs.tsv one row per unique Exomiser analysis (run_hash, case, sample, vcf, phenopacket, modes)
  vcfs/<hash>.vcf.gz, cases/<gene>.<sample>.ranker.json
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from equip_rd import frequency as fq  # noqa: E402
from equip_rd.cases import build_profile, load_hpo_ontology  # noqa: E402
from equip_rd.config import iteration3, load_poc_config  # noqa: E402
from equip_rd.it3_candidates import build_store, load_store, write_run_vcf  # noqa: E402
from equip_rd.it3_filter import decide, is_candidate  # noqa: E402

for mod in ("run_layer1", "run_exomiser"):
    spec = importlib.util.spec_from_file_location(mod, ROOT / f"scripts/{mod}.py")
    globals()[mod] = m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
spec = importlib.util.spec_from_file_location("frequency_tables", ROOT / "scripts/it3/frequency_tables.py")
ft = importlib.util.module_from_spec(spec); spec.loader.exec_module(ft)

CONTIGS = [f"chr{i}" for i in range(1, 23)]
HPO = ROOT / "data/raw/ontologies/hp_v2026-06-23.json"
HPOA = ROOT / "data/raw/ontologies/phenotype_v2026-06-23.hpoa"
META = {"created": "2026-10-15T00:00:00Z", "createdBy": "EQUIP-RD scripts/it3/make_runs.py",
        "phenopacketSchemaVersion": "2.0",
        "resources": [{"id": "hp", "iriPrefix": "http://purl.obolibrary.org/obo/HP_", "name": "Human Phenotype Ontology",
                       "namespacePrefix": "HP", "url": "https://github.com/obophenotype/human-phenotype-ontology/releases/download/v2026-06-23/hp.json",
                       "version": "v2026-06-23"}]}


def ranker_packet(terms: tuple[str, ...], sample_id: str, dest: Path) -> None:
    packet = {"id": f"ranker-{sample_id}", "subject": {"id": sample_id, "sex": "UNKNOWN_SEX"},
              "phenotypicFeatures": [{"type": {"id": t}} for t in terms], "metaData": META}
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(packet, indent=2, sort_keys=True) + "\n")


def _store(args):
    cache, sample, out, bcftools = args
    if not out.exists():
        build_store(cache, sample, CONTIGS, out, bcftools)
    return sample


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--freq-dir", required=True); ap.add_argument("--cache-dir", required=True)
    ap.add_argument("--manifest", required=True, help="background manifest (background_id, sample_id, population)")
    ap.add_argument("--catalogue", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--conditions", required=True,
                    help="comma list rule:threshold:lso, e.g. grpmax:0.01:0,global:0.01:0,faf95:0.01:1")
    ap.add_argument("--genes", nargs="*", default=None); ap.add_argument("--backgrounds-per-population", type=int, default=None)
    ap.add_argument("--phenotype", choices=("sampled", "full"), default="sampled")
    ap.add_argument("--store-dir", default=str(ROOT / "data/interim/it3/stores"))
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--bcftools", default=str(Path.home() / "miniforge3/envs/equip-rd-tools/bin/bcftools"))
    a = ap.parse_args()
    os.environ["PATH"] = str(Path(a.bcftools).parent) + os.pathsep + os.environ["PATH"]
    cfg_all, cfg = load_poc_config(ROOT), iteration3()
    out = Path(a.out); (out / "vcfs").mkdir(parents=True, exist_ok=True)
    conds = [(r, float(t), bool(int(l))) for r, t, l in (c.split(":") for c in a.conditions.split(","))]

    bgs = list(csv.DictReader(open(a.manifest), delimiter="\t"))
    if a.backgrounds_per_population:
        seen, keep = {}, []
        for b in sorted(bgs, key=lambda r: (r["population"], r["sample_id"])):
            seen[b["population"]] = seen.get(b["population"], 0) + 1
            if seen[b["population"]] <= a.backgrounds_per_population:
                keep.append(b)
        bgs = keep
    cat = [r for r in csv.DictReader(open(a.catalogue), delimiter="\t") if not a.genes or r["gene"] in a.genes]

    # stores (carried records per background), built in parallel once and reused
    sd = Path(a.store_dir); sd.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(a.workers) as ex:
        list(ex.map(_store, [(Path(a.cache_dir), b["sample_id"], sd / f"{b['background_id']}.tsv.gz", a.bcftools) for b in bgs]))

    # frequency tables for the selected backgrounds
    wanted = {b["background_id"] for b in bgs} | {f"CAUSAL__{r['gene']}" for r in cat}
    t = pd.concat([pd.read_parquet(p) for p in sorted(Path(a.freq_dir).glob("*.parquet"))])
    t = t[t.background_id.isin(wanted)]
    t["bg"] = t.background_id.astype(str); t["rule_s"] = t.rule.astype(str)

    # causal allele decisions (panel record, as-is)
    gpol = fq.GroupMaxPolicy.from_config(cfg_all); pol = fq.MissingnessPolicy.all_from_config(cfg_all)[0]
    keys = [r["variant_key"] for r in cat]
    pos = [(k.split(":")[0], int(k.split(":")[1])) for k in keys]
    work = out / "_work"; work.mkdir(exist_ok=True)
    ann = run_layer1.annotate_from_panel(ft.PANEL, pos, cfg_all, work)
    faf = ft.fafmax_lookup(pos, work, a.bcftools)
    causal_dec = {}
    for r in cat:
        k = r["variant_key"]; an = ann.get(k, fq.FrequencyAnnotation.absent())
        for rule, th, _ in conds:
            if rule in ("global", "grpmax", "faf95") or rule.startswith("rescue"):
                # 'rescue*' adds a local panel that never contains the spiked allele: causal decision = gnomAD group-max
                d = decide(an, "grpmax" if rule.startswith("rescue") else rule, gpol, pol, fafmax=faf.get(k))
                causal_dec[(r["gene"], rule, th)] = bool(is_candidate(np.array([d.action]), np.array([np.nan if d.af is None else d.af]), th)[0])
            else:        # custom rule tables (Fig 3) carry the causal allele's decision as CAUSAL__<gene> rows
                c = t[(t.bg == f"CAUSAL__{r['gene']}") & (t.rule_s == rule)]
                if len(c) != 1:
                    raise SystemExit(f"no causal decision for {r['gene']} under rule {rule}")
                causal_dec[(r["gene"], rule, th)] = bool(is_candidate(c.action.astype(str).to_numpy(), c.af.to_numpy(float), th)[0])

    onto = load_hpo_ontology(HPO)
    hpoa_rows = [dict(zip(["database_id", "disease_name", "qualifier", "hpo_id", "reference", "evidence", "onset", "frequency",
                           "sex", "modifier", "aspect", "biocuration"], l.rstrip("\n").split("\t")))
                 for l in open(HPOA) if not l.startswith("#") and not l.startswith("database_id")]
    sampled = cfg["phenotype_profiles"]["sampled"]
    runs, uniq = [], {}
    stores = {}
    for r in cat:
        gene, disease = r["gene"], r["disease_ids"].split(";")[0]
        pcfg = {"profile_id": "p", "source": "hpoa", "aspect": "P", "exclude_negated": True, "exclude_inheritance_terms": True,
                "order": "sorted_by_hpo_id"}
        if a.phenotype == "sampled":
            pcfg.update(construction="sampled_scrambled_v1", n_terms=sampled["n_terms"], scramble_factor=sampled["scramble_factor"],
                        base_seed=sampled["base_seed"])
        else:
            pcfg.update(construction="all_curated_terms")
        prof = build_profile(hpoa_rows, disease, pcfg, ontology=onto, seed_key=r["case_set_id"] + "__" + gene)
        modes = "|".join(run_exomiser.exomiser_inheritance_modes(r["inheritance_model"]))
        ck = r["variant_key"]; cc, cp, cr, ca = ck.split(":"); cgt = r["spike_genotype"]
        for b in bgs:
            bid, sample = b["background_id"], b["sample_id"]
            pkt = out / "cases" / f"{gene}.{sample}.ranker.json"
            if not pkt.exists():
                ranker_packet(prof.terms, sample, pkt)
            if bid not in stores:
                stores[bid] = load_store(sd / f"{bid}.tsv.gz")
            sub = t[t.bg == bid]
            for rule, th, lso in conds:
                s = sub[(sub.rule_s == rule) & (sub.lso == lso)]
                if s.empty and lso:
                    s = sub[(sub.rule_s == rule) & (~sub.lso)]       # non-1KG cohorts have no LSO arm
                cand = is_candidate(s.action.astype(str).to_numpy(), s.af.to_numpy(float), th)
                keep = set(zip(s.chrom.astype(str)[cand], s.pos[cand].astype(int), s.ref.astype(str)[cand], s.alt.astype(str)[cand]))
                keep.discard((cc, int(cp), cr, ca))
                retained = causal_dec[(gene, rule, th)]
                h = hashlib.sha256(("|".join([gene, sample, str(retained), prof.fingerprint]) + "\n" +
                                    "\n".join(f"{c}:{p}:{rr}:{aa}" for c, p, rr, aa in sorted(keep))).encode()).hexdigest()[:20]
                runs.append(dict(gene=gene, background_id=bid, sample_id=sample, population=b["population"], rule=rule,
                                 threshold=th, lso=int(lso), run_hash=h if retained else "", causal_retained=int(retained),
                                 n_candidates=len(keep) + int(retained)))
                if retained and h not in uniq:
                    vcf = out / "vcfs" / f"{h}.vcf.gz"
                    write_run_vcf(stores[bid], keep, sample, CONTIGS, vcf, causal=(cc, int(cp), cr, ca, cgt))
                    uniq[h] = dict(run_hash=h, gene=gene, sample_id=sample, background_id=bid, inheritance_model=r["inheritance_model"],
                                   modes=modes, causal_key=ck, vcf=str(vcf.relative_to(out)), phenopacket=str(pkt.relative_to(out)))
    pd.DataFrame(runs).to_csv(out / "runs.tsv", sep="\t", index=False)
    pd.DataFrame(list(uniq.values())).to_csv(out / "unique_runs.tsv", sep="\t", index=False)
    print(f"{len(runs)} runs -> {len(uniq)} unique Exomiser analyses ({len(runs) - len(uniq)} reused or not ranked)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
