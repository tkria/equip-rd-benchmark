#!/usr/bin/env python3
"""Populate this repository's data/, src/ and research_code/ from the EQUIP-RD research repository.

This is the one re-runnable step that produced every released data file; nothing under data/ is edited by hand.
It is kept so that the derivation stays auditable. It needs the private research repository and the large
resources it links to, and runs in that repository's environment:

    uv run --project ../equip-rd python tools/import_from_research_repo.py --research ../equip-rd --kit .

What is written, and what is deliberately left out:

  data/diseases.tsv, phenotype_profiles.tsv, genomes.tsv       the 300 diseases, their HPO profiles, the 260 genomes
  data/genomes_1000g/<genome>.tsv.gz                           coding SNVs of the 120 1000 Genomes genomes
  data/frequency_1000g/<chrom>.parquet                         gnomAD v4.1 filter decisions for those SNVs
  data/causal_frequency.tsv                                    gnomAD decisions for the 300 causal variants
  data/analysis_region.bed.gz                                  the coding region
  data/predictors/alphamissense.tsv                            AlphaMissense (CC BY 4.0) for the 1000 Genomes SNVs and causal variants
  data/baselines/{exomiser,lirical,deeprare}.tsv.gz            per-case ranks of the tools in the paper (ranks only)
  data/hgdp/                                                   HGDP sample IDs, local-panel sizes, checksums to verify a rebuild
  data/source_data/                                            the tables behind the figures and the text, under plain names
  src/equip_rd/, configs/poc.yaml, research_code/              code copied verbatim from the research repository
  configs/tools/                                               the paper's Exomiser analysis files; checksums of its tool data

Left out of the release (decision of 2026-12-09): the exploratory HGDP group that the paper does not report (the
groups in the research config's iteration4.out_of_reference_groups_added). Its genomes, ranks, result-table rows, config
entries and mentions in the copied code are removed; the paper's 260 genomes remain. The excluded group is read from
the config at run time, so this tool does not name it, and the guard step fails if any published file still does.

Not released (decisions of 2026-12-08): HGDP genotypes and HGDP-derived frequency rows (rebuilt by `make hgdp`);
dbNSFP-derived scores (REVEL, ClinPred, BayesDel: non-commercial, no derivatives); DeepRare free-text answers; raw
Exomiser and LIRICAL output; the HGDP metadata snapshot and CADD scores of the early pilot tables.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROUND = {"it3_catalogue_v2": 1, "it4_catalogue_v3": 2}
def _names():
    """The plain-name map of src/equip_rd/names.py, loaded by path (the research package is also called equip_rd)."""
    spec = importlib.util.spec_from_file_location("kit_names", Path(__file__).resolve().parents[1] / "src/equip_rd/names.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


SOURCE_DATA = _names().SOURCE_DATA          # plain name -> name in the research repository and the manuscript
SUPPLEMENT = {"table_s1_diseases": "Supplementary_Table_1_diseases", "table_s2_comparisons": "Supplementary_Table_2_comparisons"}
MANUSCRIPT = "manuscript/_codex_2026-12-08"

# Verbatim copies the kit runs (research path -> kit path)
CODE = {f"src/equip_rd/{m}.py": f"src/equip_rd/{m}.py"
        for m in ("__init__", "config", "frequency", "faf", "it3_filter", "it3_candidates", "variants", "bootstrap")}
CODE.update({f"src/equip_rd/figures/{m}.py": f"src/equip_rd/figures/{m}.py"
             for m in ("__init__", "contracts", "style", "style_pub", "panels", "panels_it4", "panels_it5", "panels_it5_supp")})
CODE["configs/poc.yaml"] = "configs/poc.yaml"
# Verbatim copies kept as an audit trail of how the inputs and results were made (not run by the kit)
AUDIT = [
    "scripts/build_gnomad_af_panel.py", "scripts/build_coding_regions.py", "scripts/build_callable_harmonised_region.py",
    "scripts/run_layer1.py", "scripts/run_exomiser.py", "src/equip_rd/cases.py", "src/equip_rd/it4_runs.py",
    "src/equip_rd/ranking.py", "scripts/it3/select_catalogue_v2.py", "scripts/it4/select_catalogue_v3.py",
    "scripts/it4/freeze_profiles.py", "scripts/it3/build_it3_caches.sh", "scripts/it3/g7_extract_hgdp.sh",
    "scripts/it3/frequency_tables.py", "scripts/it3/make_runs.py", "scripts/it3/rank_runs.py", "scripts/it3/lirical_runs.py",
    "scripts/it3/fig3_tables.py", "scripts/it3/extract_predictors.py", "scripts/it5/extract_predictors_union.py",
    "scripts/it4/rescue_tables.py", "scripts/it4/relatedness_king.py", "scripts/it4/analyse_recall.py",
    "scripts/it5/analyse_predictors.py", "scripts/it5/catalogue_tables.py", "scripts/it5/supp_tables.py",
    "scripts/it3/deeprare/run_genotype.py", "scripts/it3/deeprare/score.py",
]

# Copies adapted for the release: text replacements applied after copying, each asserted to occur exactly n times.
# {KEY}, {LABEL} and {key} are filled at run time with the excluded group's config key, label and lower-case key.
ADAPT = {
    "src/equip_rd/figures/panels_it4.py": [
        ('def _groups(cfg, cfg4, *, {key}=True, controls=True):\n    g = list(cfg["out_of_reference_groups"])\n    if {key}:',
         'def _groups(cfg, cfg4, *, exploratory=True, controls=True):\n    g = list(cfg["out_of_reference_groups"])\n'
         '    if exploratory:', 1),
        ('"{KEY}": "{LABEL}*", ', '', 1),
        ('"""Filled marker; {LABEL} (exploratory) open."""', '"""Filled marker; an exploratory group open."""', 1),
        ('{LABEL} as an exploratory out-of-reference group', 'exploratory out-of-reference groups', 1),
        ('_p_residual_{key}', '_p_residual', 2),
        ('_groups(cfg, cfg4, {key}=False, controls=False)', '_groups(cfg, cfg4, exploratory=False, controls=False)', 1),
    ],
    "src/equip_rd/figures/panels_it5.py": [
        ('"{KEY}": "{LABEL}", ', '', 1),
        ('def _absent(cfg, cfg4, {key}=True):\n    return P4._groups(cfg, cfg4, {key}={key}, controls=False)',
         'def _absent(cfg, cfg4, exploratory=True):\n    return P4._groups(cfg, cfg4, exploratory=exploratory, controls=False)', 1),
        ('_absent(cfg, cfg4, {key}=False)', '_absent(cfg, cfg4, exploratory=False)', 4),
        ('P4._groups(cfg, cfg4, {key}=False)', 'P4._groups(cfg, cfg4, exploratory=False)', 1),
    ],
    "src/equip_rd/figures/panels_it5_supp.py": [
        (' The exploratory {LABEL} group (six genomes) is not shown.', '', 1),
        ('P4._groups(cfg, cfg4, {key}=False, controls=controls)', 'P4._groups(cfg, cfg4, exploratory=False, controls=controls)', 1),
        ('M._absent(cfg, cfg4, {key}=False)', 'M._absent(cfg, cfg4, exploratory=False)', 4),
    ],
    "configs/poc.yaml": [
        ('  # One more HGDP group absent from gnomAD (all 6 {LABEL} samples release=false in gnomAD v3.1).\n'
         '  out_of_reference_groups_added:\n    {KEY}: {label: {LABEL}, hgdp_populations: [{LABEL}], n: 6, status: exploratory}\n',
         '  # HGDP groups added to the out-of-reference set as exploratory: none in this release.\n'
         '  out_of_reference_groups_added: {}\n', 1),
        ('    {KEY}: [HYRI]\n', '', 1),
        (', groups: all_plus_{KEY}', '', 2),
        ('    {key}_v2: {rules: [global, grpmax, faf95], lso: 0}\n', '', 1),
    ],
    "research_code/scripts/it4/analyse_recall.py": [
        ('{LABEL} is\nexploratory: shown with intervals', 'Exploratory\ngroups are shown with intervals', 1),
        ('(IT4 / "wp_it4_{key}_v2", "HGDP", None), ', '', 1),
        ('(IT4 / "wp_it4_{key}_v2", "HGDP"), ', '', 1),
        ('# {LABEL}: exploratory, never in a Holm family', '# exploratory groups: never in a Holm family', 1),
    ],
    "research_code/scripts/it4/rescue_tables.py": [
        (', ROOT / "data/interim/it4/freq/{key}6"]', ']', 1),
    ],
    "research_code/scripts/it4/relatedness_king.py": [
        ('plus the {LABEL} genomes from', 'plus the six genomes of an additional HGDP group (not in this release) from', 1),
    ],
    "research_code/scripts/it4/select_catalogue_v3.py": [
        ('carried by any {LABEL} genome (the', 'carried by any genome of an additional HGDP group (not in this release; the', 1),
    ],
    "research_code/scripts/it5/extract_predictors_union.py": [
        ('146 HGDP backgrounds ({LABEL} included)', '146 HGDP backgrounds (six of them from a group not in this release)', 1),
    ],
    "research_code/scripts/it5/supp_tables.py": [
        ('EXCLUDED = "{KEY}"        # the exploratory {LABEL} group (six genomes) is not part of the manuscript',
         'EXCLUDED = None        # an exploratory HGDP group (six genomes) is not part of the manuscript', 1),
    ],
}


def gz_write(path: Path, text: str) -> None:
    """Deterministic gzip (no timestamp or file name in the header)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as h:
        h.write(text.encode())


def tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".gz":
        gz_write(path, df.to_csv(sep="\t", index=False, lineterminator="\n"))
    else:
        df.to_csv(path, sep="\t", index=False, lineterminator="\n")


def module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def git_commit(root: Path) -> str:
    return subprocess.run(["git", "-C", str(root), "rev-parse", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()


class Importer:
    def __init__(self, research: Path, kit: Path):
        self.R, self.K = research.resolve(), kit.resolve()
        self.D = self.K / "data"
        sys.path.insert(0, str(self.R / "src"))
        sys.path.insert(0, str(self.R / "scripts"))
        from equip_rd.config import bcftools, iteration3, iteration4, load_poc_config
        self.cfg_all, self.cfg3, self.cfg4 = load_poc_config(self.R), iteration3(), iteration4()
        self.bcftools = bcftools()
        os.environ["PATH"] = str(Path(self.bcftools).parent) + os.pathsep + os.environ.get("PATH", "")
        self.cat = pd.read_csv(self.R / "data/manifests/it4/catalogue_union_v2_v3.tsv", sep="\t", dtype=str)
        assert len(self.cat) == 300 and self.cat.gene.is_unique
        b1 = pd.read_csv(self.R / "data/manifests/it3/backgrounds_it3_1kg.tsv", sep="\t", dtype=str)
        b2 = pd.read_csv(self.R / "data/manifests/it4/backgrounds_it4_hgdp146.tsv", sep="\t", dtype=str)
        assert len(b1) == 120 and len(b2) == 146
        added = self.cfg4["out_of_reference_groups_added"]
        self.excluded = set(added)                                        # group keys
        assert len(added) == 1, "the replacements in ADAPT are written for one excluded group"
        (k, v), = added.items()
        self.fill = {"{KEY}": k, "{LABEL}": v["label"], "{key}": k.lower()}
        self.excluded_samples = set(b2[b2.population.isin(self.excluded)].sample_id)
        self.excluded_genomes = set(b2[b2.population.isin(self.excluded)].background_id)
        self.bg1, self.bg2 = b1, b2[~b2.population.isin(self.excluded)].reset_index(drop=True)
        assert len(self.bg2) == 140 and len(self.excluded_genomes) == 6

    # -- diseases and phenotypes ------------------------------------------------------------------------------
    def diseases(self) -> None:
        c = self.cat
        out = pd.DataFrame({
            "gene": c.gene, "disease_ids": c.disease_ids, "disease_name": c.disease_name, "variant_key": c.variant_key,
            "clinvar_variation_id": c.clinvar_variation_id, "clinvar_significance": c.clinical_significance,
            "clinvar_review_status": c.review_status, "inheritance": c.inheritance_model, "genotype": c.spike_genotype,
            "consequence": c.consequence, "stratum": c.stratum, "organ_system_hpo": c.primary_hpo_branch,
            "organ_system": c.primary_hpo_branch_label, "selection_round": c.case_set_id.map(ROUND).astype(int),
            "profile_seed_key": c.case_set_id + "__" + c.gene, "clinvar_release": c.clinvar_release,
            "absent_from_clinvar_release": c.baseline_clinvar_release, "hpo_release": c.hpo_release,
        }).sort_values("gene")
        tsv(out, self.D / "diseases.tsv")

    def profiles(self) -> None:
        wps = {1: self.R / "data/interim/it3/wp_fig2_main/cases", 2: self.R / "data/interim/it4/wp_it4_v3_1kg/cases"}
        frozen = pd.read_csv(self.R / "data/manifests/it4/catalogue_v3/phenotype_profiles_sampled.tsv", sep="\t", dtype=str)
        frozen = dict(zip(frozen.gene, frozen.hpo_terms))
        rows = []
        for _, r in self.cat.sort_values("gene").iterrows():
            files = sorted(wps[ROUND[r.case_set_id]].glob(f"{r.gene}.*.ranker.json"))
            assert len(files) == 120, (r.gene, len(files))
            terms = {tuple(f["type"]["id"] for f in json.loads(p.read_text())["phenotypicFeatures"]) for p in files}
            assert len(terms) == 1, f"{r.gene}: profile differs between genomes"
            t = terms.pop()
            if r.gene in frozen:
                assert ";".join(t) == frozen[r.gene], f"{r.gene}: packet differs from the frozen profile"
            rows.append(dict(gene=r.gene, disease_id=r.disease_ids.split(";")[0], n_terms=len(t), hpo_terms=";".join(t),
                             fingerprint=hashlib.sha256(",".join(t).encode()).hexdigest()[:16]))
        tsv(pd.DataFrame(rows), self.D / "phenotype_profiles.tsv")

    # -- genomes ----------------------------------------------------------------------------------------------
    def genomes(self) -> None:
        oor, ctrl = self.cfg3["out_of_reference_groups"], self.cfg3["same_callset_controls"]
        role = {**{g: "absent" for g in oor}, **{g: "control" for g in ctrl}}
        label = {g: v["label"] for d in (oor, ctrl) for g, v in d.items()}
        a = pd.DataFrame({"genome_id": self.bg1.background_id, "sample_id": self.bg1.sample_id, "cohort": "1000G",
                          "population": self.bg1.population, "source_population": self.bg1.population,
                          "role": np.where(self.bg1.population == "CEU", "comparison", "represented"),
                          "group_label": self.bg1.population, "genotypes_in_repository": "yes"})
        b = pd.DataFrame({"genome_id": self.bg2.background_id, "sample_id": self.bg2.sample_id, "cohort": "HGDP",
                          "population": self.bg2.population, "source_population": self.bg2.hgdp_population,
                          "role": self.bg2.population.map(role), "group_label": self.bg2.population.map(label),
                          "genotypes_in_repository": "no (make hgdp)"})
        out = pd.concat([a, b], ignore_index=True)
        assert out.role.notna().all() and len(out) == 260
        tsv(out, self.D / "genomes.tsv")
        (self.D / "hgdp").mkdir(parents=True, exist_ok=True)
        (self.D / "hgdp/samples.txt").write_text("".join(s + "\n" for s in self.bg2.sample_id))

    @staticmethod
    def snv_lines(store: Path) -> list[str]:
        with gzip.open(store, "rt") as h:
            return [l for l in h if len((p := l.split("\t"))[3]) == 1 and len(p[4]) == 1]

    def genome_files(self) -> None:
        stores = self.R / "data/interim/it3/stores"
        for g in self.bg1.background_id:
            gz_write(self.D / "genomes_1000g" / f"{g}.tsv.gz", "".join(self.snv_lines(stores / f"{g}.tsv.gz")))

    def frequency(self) -> None:
        dst = self.D / "frequency_1000g"; dst.mkdir(parents=True, exist_ok=True)
        for p in sorted((self.R / "data/interim/it3/freq/1kg120").glob("chr*.parquet")):
            shutil.copyfile(p, dst / p.name)

    def causal(self) -> None:
        from equip_rd import frequency as fq
        from equip_rd.it3_filter import decide, is_candidate
        mr = module("make_runs", self.R / "scripts/it3/make_runs.py")
        gpol, pol = fq.GroupMaxPolicy.from_config(self.cfg_all), fq.MissingnessPolicy.all_from_config(self.cfg_all)[0]
        keys = list(self.cat.variant_key)
        pos = [(k.split(":")[0], int(k.split(":")[1])) for k in keys]
        work = self.K / "_import_work"; work.mkdir(exist_ok=True)
        ann = mr.run_layer1.annotate_from_panel(mr.ft.PANEL, pos, self.cfg_all, work)
        faf = mr.ft.fafmax_lookup(pos, work, self.bcftools)
        shutil.rmtree(work)
        rows = []
        for _, r in self.cat.iterrows():
            an = ann.get(r.variant_key, fq.FrequencyAnnotation.absent())
            for rule in self.cfg3["frequency_rules"]:
                d = decide(an, rule, gpol, pol, fafmax=faf.get(r.variant_key))
                rows.append(dict(gene=r.gene, variant_key=r.variant_key, rule=rule, status=d.status, action=d.action,
                                 af=np.nan if d.af is None else d.af))
        out = pd.DataFrame(rows).sort_values(["gene", "rule"])
        # cross-check with the runs the paper ranked: the causal allele kept at 1% iff the shipped decision keeps it
        kept = {}
        for wp in ("it3/wp_fig2_main", "it4/wp_it4_v3_1kg"):
            r = pd.read_csv(self.R / "data/interim" / wp / "runs.tsv", sep="\t", dtype=str)
            kept.update({(g, rule): int(v) for (g, rule), v in r.groupby(["gene", "rule"]).causal_retained.first().items()})
        mine = is_candidate(out.action.to_numpy(), out.af.to_numpy(float), 0.01).astype(int)
        bad = [(g, rl) for (g, rl), m in zip(zip(out.gene, out.rule), mine) if kept[(g, rl)] != m]
        assert not bad, f"causal decisions disagree with runs.tsv: {bad[:5]}"
        out["af"] = out.af.map(lambda v: "" if pd.isna(v) else repr(float(v)))
        tsv(out, self.D / "causal_frequency.tsv")

    def region(self) -> None:
        src = self.R / "data/interim/iteration2_scaleup/callable/harmonised_analysis_region.bed.gz"
        shutil.copyfile(src, self.D / "analysis_region.bed.gz")
        shutil.copyfile(Path(str(src) + ".tbi"), self.D / "analysis_region.bed.gz.tbi")

    def predictors(self) -> None:
        keys = set(self.cat.variant_key)
        for f in sorted((self.D / "genomes_1000g").glob("*.tsv.gz")):
            with gzip.open(f, "rt") as h:
                keys |= {f"{c}:{p}:{r}:{a}" for c, p, _, r, a, _ in (l.rstrip("\n").split("\t") for l in h)}
        am = pd.read_csv(self.R / "data/interim/it5/predictors/scores/alphamissense.tsv", sep="\t", dtype=str)
        am = am[am.variant_key.isin(keys)].sort_values("variant_key")
        tsv(am, self.D / "predictors/alphamissense.tsv")

    # -- baselines --------------------------------------------------------------------------------------------
    def baselines(self) -> None:
        from equip_rd import it4_runs as RR
        ar = module("analyse_recall", self.R / "scripts/it4/analyse_recall.py")
        cols = ["gene", "genome_id", "population", "cohort", "rule", "threshold", "leave_self_out", "run_hash",
                "causal_retained", "n_candidates"]

        def base(wp, cohort, rule=None):
            r = RR.runs(wp).rename(columns={"background_id": "genome_id", "lso": "leave_self_out"})
            if rule:
                r["rule"] = rule
            return r.assign(cohort=cohort)[cols]

        ex = []
        for wp, cohort, rule in ar.EXOMISER_WPS:
            wp = RR.IT3 / wp if isinstance(wp, str) else wp
            res = RR._parts(wp / "results")
            d = base(wp, cohort, rule).merge(res[["run_hash", "gene_rank", "variant_rank_worst"]], on="run_hash", how="left")
            d["ranked"] = d.run_hash.isin(res.run_hash).astype(int)
            ex.append(d.rename(columns={"variant_rank_worst": "variant_rank"}))
        ex = pd.concat(ex, ignore_index=True)
        li = []
        for wp, cohort in ar.LIRICAL_WPS + ar.IT5_LIRICAL_WPS:
            wp = RR.IT3 / wp if isinstance(wp, str) else wp
            res = RR._parts(wp / "lirical_results")
            d = base(wp, cohort).merge(res[["run_hash", "gene_rank_lirical"]], on="run_hash", how="left")
            d["ranked"] = d.run_hash.isin(res.run_hash).astype(int)
            li.append(d.rename(columns={"gene_rank_lirical": "gene_rank"}))
        li = pd.concat(li, ignore_index=True)
        assert not li[li.rule != "grpmax"].ranked.any(), "LIRICAL was run under group-max only"
        li = li[li.rule == "grpmax"]
        dr = []
        for arm, cohort in (("core_sonnet", "1000G"), ("hgdp_sonnet", "HGDP"), ("core_v3", "1000G"), ("hgdp_v3", "HGDP")):
            d = pd.read_csv(RR.DEEPRARE[arm], sep="\t", dtype=str, keep_default_na=False)
            dr.append(pd.DataFrame({"gene": d.gene, "genome_id": d.background_id, "population": d.population,
                                    "cohort": cohort, "rule": "grpmax",
                                    "rank_strict": pd.to_numeric(d.rank_of_true, errors="coerce"),
                                    "rank_lenient": pd.to_numeric(d.rank_of_true_lenient, errors="coerce"),
                                    "answered": (~d.parse_route.eq("empty")).astype(int)}))
        dr = pd.concat(dr, ignore_index=True)
        for d in (ex, li):
            d["cohort"] = d.cohort.replace({"1KG": "1000G"})
            assert not d.duplicated(["gene", "genome_id", "rule", "threshold", "leave_self_out"]).any()
        assert not dr.duplicated(["gene", "genome_id"]).any()
        ex, li, dr = (d[~d.population.isin(self.excluded) & ~d.genome_id.isin(self.excluded_genomes)]
                      for d in (ex, li, dr))
        for name, d in (("exomiser", ex), ("lirical", li), ("deeprare", dr)):
            for c in ("gene_rank", "variant_rank", "rank_strict", "rank_lenient"):
                if c in d:
                    d[c] = d[c].astype("Int64")
            tsv(d.sort_values([c for c in ("cohort", "rule", "gene", "genome_id") if c in d]), self.D / f"baselines/{name}.tsv.gz")

    # -- HGDP: what a rebuild must reproduce ------------------------------------------------------------------
    def hgdp(self) -> None:
        stores = self.R / "data/interim/it3/stores"
        freq = pd.concat([pd.read_parquet(p) for p in sorted((self.R / "data/interim/it4/freq/hgdp146").glob("chr*.parquet"))])
        freq = freq.astype({c: str for c in ("background_id", "chrom", "ref", "alt", "rule", "status", "action")})
        dg, rows = _digest_module(), []
        for g in self.bg2.background_id:
            lines = self.snv_lines(stores / f"{g}.tsv.gz")
            f = freq[freq.background_id == g]
            rows.append(dict(genome_id=g, n_snvs=len(lines), sha256_snvs=dg.snv_digest(lines),
                             n_frequency_rows=len(f), sha256_frequency=dg.frequency_digest(f)))
        tsv(pd.DataFrame(rows), self.D / "hgdp/expected_rebuild.tsv")
        p = pd.read_csv(self.R / "data/interim/it4/rescue/panels.tsv", sep="\t", dtype=str)
        p = p[~p.group.isin(self.excluded) & ~p.background_id.isin(self.excluded_genomes)]
        assert len(p) == 140
        tsv(p.rename(columns={"background_id": "genome_id"}), self.D / "hgdp/local_panel_sizes.tsv")

    # -- source data ------------------------------------------------------------------------------------------
    def source_data(self) -> None:
        dst = self.D / "source_data"; dst.mkdir(parents=True, exist_ok=True)
        removed = {}
        for plain, internal in SOURCE_DATA.items():
            lines = (self.R / "source_data" / f"{internal}.tsv").read_text().splitlines(keepends=True)
            kept = self._without_excluded(lines)
            removed[plain] = len(lines) - len(kept)
            (dst / f"{plain}.tsv").write_text("".join(kept))
            m = self.R / MANUSCRIPT / "source_data" / f"{internal}.tsv"     # the manuscript's copy, same rows removed
            if m.exists():
                assert self._without_excluded(m.read_text().splitlines(keepends=True)) == kept, internal
        for plain, internal in SUPPLEMENT.items():
            src = self.R / MANUSCRIPT / "supplement" / f"{internal}.tsv"
            assert self._without_excluded(src.read_text().splitlines(keepends=True)) == \
                src.read_text().splitlines(keepends=True), f"{internal} has rows of an excluded group"
            shutil.copyfile(src, dst / f"{plain}.tsv")
        print("  rows of the excluded group removed:", {k: v for k, v in removed.items() if v})

    def _without_excluded(self, lines: list[str]) -> list[str]:
        """The table's lines, in order, minus those whose `group` column is an excluded group; every other line is kept
        byte for byte. A table without a `group` column must not name an excluded group in any cell."""
        header = lines[0].rstrip("\n").split("\t")
        if "group" not in header:
            assert not any(set(l.rstrip("\n").split("\t")) & self.excluded for l in lines[1:])
            return lines
        i = header.index("group")
        kept = [lines[0]] + [l for l in lines[1:] if l.rstrip("\n").split("\t")[i] not in self.excluded]
        assert not any(set(l.rstrip("\n").split("\t")) & self.excluded for l in kept[1:])
        return kept

    # -- code -------------------------------------------------------------------------------------------------
    def code(self) -> None:
        for src, dst in CODE.items():
            (self.K / dst).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(self.R / src, self.K / dst)
        for src in AUDIT:
            (self.K / "research_code" / src).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(self.R / src, self.K / "research_code" / src)
        for rel, edits in ADAPT.items():
            p = self.K / rel
            text = p.read_text()
            for old, new, n in edits:
                old = self._fill(old)
                assert text.count(old) == n, f"{rel}: expected {n} x {old[:60]!r}, found {text.count(old)}"
                text = text.replace(old, new)
            p.write_text(text)
        self._check_config()

    def _fill(self, s: str) -> str:
        for k, v in self.fill.items():
            s = s.replace(k, v)
        return s

    def _check_config(self) -> None:
        """The adapted configs/poc.yaml equals the research config minus the excluded group's entries, nothing else."""
        import yaml
        key = self.fill["{KEY}"]

        def scrub(o):
            if isinstance(o, dict):
                return {k: scrub(v) for k, v in o.items()
                        if k not in (key, f"{key.lower()}_v2") and not (k == "groups" and v == f"all_plus_{key}")}
            return [scrub(v) for v in o] if isinstance(o, list) else o
        research = yaml.safe_load((self.R / "configs/poc.yaml").read_text())
        assert scrub(research) == yaml.safe_load((self.K / "configs/poc.yaml").read_text()), "config adaptation"

    # -- guard ------------------------------------------------------------------------------------------------
    def guard(self) -> None:
        """Fail if any file the repository publishes names an excluded group (key or label, as a whole token, any
        case) or one of its genomes or samples."""
        import re
        import pyarrow.parquet as pq
        words = {self.fill["{KEY}"], self.fill["{LABEL}"]}
        token = re.compile(r"(?<![A-Za-z])(" + "|".join(map(re.escape, words)) + r")(?![A-Za-z])", re.I)
        ids = re.compile("|".join(map(re.escape, sorted(self.excluded_samples | self.excluded_genomes))))
        files = subprocess.run(["git", "-C", str(self.K), "ls-files", "--cached", "--others", "--exclude-standard"],
                               capture_output=True, text=True, check=True).stdout.split()
        hits = []
        for rel in files:
            p = self.K / rel
            if not p.is_file() or p.suffix in (".tbi", ".png", ".pdf"):
                continue
            if p.suffix == ".parquet":
                tab = pq.read_table(p)
                text = "\n".join(str(v) for c in tab.column_names if str(tab.schema.field(c).type) in ("string", "large_string")
                                 for v in set(tab.column(c).to_pylist()))
            elif p.suffix == ".gz":
                text = gzip.open(p, "rt", errors="replace").read()
            else:
                text = p.read_text(errors="replace")
            for n, line in enumerate(text.splitlines(), 1):
                if token.search(line) or ids.search(line):
                    hits.append(f"{rel}:{n}: {line.strip()[:120]}")
        assert not hits, "excluded group still named:\n  " + "\n  ".join(hits[:40])
        print(f"  guard: {len(files)} published files, no mention of the excluded group")

    def provenance(self) -> None:
        sums = []
        for p in sorted(self.D.rglob("*")):
            if p.is_file() and p.name != "SHA256SUMS":
                sums.append(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(self.D)}\n")
        (self.D / "SHA256SUMS").write_text("".join(sums))
        (self.K / "tools/import_record.json").write_text(json.dumps({
            "research_commit": git_commit(self.R), "source_data_names": SOURCE_DATA, "supplement_names": SUPPLEMENT,
            "code": CODE, "audit_trail": AUDIT, "adapted": sorted(ADAPT),
            "left_out": "the exploratory HGDP group of the research config (iteration4.out_of_reference_groups_added)"},
            indent=2) + "\n")


class _Tools:
    """configs/tools/: the paper's Exomiser analysis files (verbatim) and checksums of the tool data it ran on."""

    @staticmethod
    def run(imp: "Importer") -> None:
        out = imp.K / "configs/tools"
        out.mkdir(parents=True, exist_ok=True)
        modes = {"autosomal_dominant": "AUTOSOMAL_DOMINANT:", "autosomal_recessive": "AUTOSOMAL_RECESSIVE_HOM_ALT:"}
        for wp in ("wp_fig2_main", "wp_fig4_main"):
            ymls = sorted((imp.R / "data/interim/it3" / wp / "analyses").glob("*.yml"))
            assert len(ymls) == 2, wp
            for label, key in modes.items():
                (y,) = [y for y in ymls if key in y.read_text()]
                dest = out / f"exomiser_analysis_{label}.yml"
                if dest.exists():
                    assert dest.read_bytes() == y.read_bytes(), f"{wp} analysis differs: {label}"
                shutil.copyfile(y, dest)
        ex = imp.R / "data/interim/exomiser"
        li = imp.R / "data/tools_it3/lirical-cli-2.4.1"
        files = [ex / "exomiser-cli-15.1.0/exomiser-cli-15.1.0.jar", li / "lirical-cli-2.4.1.jar"]
        files += sorted((ex / "2406_hg38").glob("*")) + sorted(p for p in (ex / "2406_phenotype").rglob("*") if p.is_file())
        files += sorted(p for p in (li / "data").iterdir() if p.is_file())
        listed = {}
        for line in (ex / "2406_hg38.sha256").read_text().splitlines():
            digest, rel = line.split(maxsplit=1)
            listed[rel.strip()] = digest
        lines = []
        for f in files:
            rel = f.relative_to(ex if f.is_relative_to(ex) else li.parent)
            digest = listed.get(str(rel)) or _sha256_stream(f)      # the 2406_hg38 bundle's own list where it has one
            lines.append(f"{digest}  {rel}")
        (out / "paper_tool_data.sha256").write_text("\n".join(lines) + "\n")


def _sha256_stream(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 24), b""):
            h.update(block)
    return h.hexdigest()


def _digest_module():
    """src/equip_rd/digest.py of this repository, loaded by path (the research package is also called equip_rd)."""
    return module("kit_digest", Path(__file__).resolve().parents[1] / "src/equip_rd/digest.py")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--research", required=True)
    ap.add_argument("--kit", default=str(Path(__file__).resolve().parents[1]))
    ap.add_argument("--only", nargs="*", default=None)
    a = ap.parse_args()
    imp = Importer(Path(a.research), Path(a.kit))
    steps = ["code", "diseases", "profiles", "genomes", "genome_files", "frequency", "causal", "region", "predictors",
             "baselines", "hgdp", "source_data", "tools", "guard", "provenance"]
    for s in steps:
        if a.only and s not in a.only and s not in ("guard", "provenance"):
            continue
        print(f"[import] {s}", flush=True)
        _Tools.run(imp) if s == "tools" else getattr(imp, s)()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
