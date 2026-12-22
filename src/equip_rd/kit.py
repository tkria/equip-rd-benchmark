"""The benchmark kit: load the released tables, build cases, and turn ranks into hits.

A case is one disease (keyed by its causal gene) placed in one genome, under one frequency condition
(rule, threshold, leave-self-out). Its input is a candidate VCF and a phenopacket; its outcome is the rank a
method gives the causal gene. Case construction mirrors the research pipeline exactly (research_code/
scripts/it3/make_runs.py): the same candidate set, the same causal genotype, the same run hash.
"""

from __future__ import annotations

import gzip
import hashlib
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from equip_rd.config import repo_root
from equip_rd.it3_candidates import load_store, write_run_vcf
from equip_rd.it3_filter import is_candidate

ROOT = repo_root()
DATA = ROOT / "data"
WORK = ROOT / "work"
CONTIGS = [f"chr{i}" for i in range(1, 23)]
FREQUENCY_DIRS = {"1000G": DATA / "frequency_1000g", "HGDP": WORK / "hgdp/frequency"}
GENOME_DIRS = {"1000G": DATA / "genomes_1000g", "HGDP": WORK / "hgdp/genomes"}
KS = (1, 5, 10)
EXOMISER_MODES = {"autosomal_dominant": "AD", "autosomal_recessive": "AR_HOM_ALT|AR_COMP_HET"}
PHENOPACKET_META = {
    "created": "2026-10-15T00:00:00Z", "createdBy": "EQUIP-RD benchmark", "phenopacketSchemaVersion": "2.0",
    "resources": [{"id": "hp", "iriPrefix": "http://purl.obolibrary.org/obo/HP_", "name": "Human Phenotype Ontology",
                   "namespacePrefix": "HP", "version": "v2026-06-23",
                   "url": "https://github.com/obophenotype/human-phenotype-ontology/releases/download/v2026-06-23/hp.json"}]}


# -- released tables ---------------------------------------------------------------------------------------------
@lru_cache
def diseases() -> pd.DataFrame:
    return pd.read_csv(DATA / "diseases.tsv", sep="\t", dtype=str)


@lru_cache
def genomes() -> pd.DataFrame:
    return pd.read_csv(DATA / "genomes.tsv", sep="\t", dtype=str)


@lru_cache
def profiles() -> pd.DataFrame:
    return pd.read_csv(DATA / "phenotype_profiles.tsv", sep="\t", dtype=str).set_index("gene")


@lru_cache
def causal_frequency() -> pd.DataFrame:
    return pd.read_csv(DATA / "causal_frequency.tsv", sep="\t", dtype={"af": float}, keep_default_na=False,
                       na_values={"af": [""]})


def baselines(tool: str) -> pd.DataFrame:
    """Per-case ranks of a tool in the paper: 'exomiser', 'lirical' or 'deeprare'."""
    return pd.read_csv(DATA / "baselines" / f"{tool}.tsv.gz", sep="\t", dtype={"run_hash": str, "threshold": str},
                       keep_default_na=False, na_values=["", "NA"])


def leave_self_out(cohort: str, requested: bool | None = None) -> bool:
    """1000 Genomes genomes are in gnomAD, so the paper removes each genome's own alleles (leave-self-out)."""
    if cohort == "HGDP":
        return False                          # HGDP genomes used here are not in gnomAD: as-is
    return True if requested is None else requested


# -- cases -------------------------------------------------------------------------------------------------------
def frequency_rows(cohort: str, rule: str, lso: bool, genome_ids: list[str] | None = None,
                   freq_dir: Path | None = None) -> pd.DataFrame:
    """Frequency decisions of one rule. freq_dir: a directory of your own decision tables (same columns) to test a new
    rule; it may include rows with background_id CAUSAL__<gene> carrying the rule's decision for each causal variant."""
    d = Path(freq_dir) if freq_dir else FREQUENCY_DIRS[cohort]
    if not any(d.glob("*.parquet")):
        raise FileNotFoundError(f"no frequency tables in {d}" + (" (run `make hgdp` first)" if cohort == "HGDP" else ""))
    filters = [("rule", "=", rule), ("lso", "=", lso)]
    if genome_ids is not None:
        filters.append(("background_id", "in", list(genome_ids)))
    cols = ["background_id", "chrom", "pos", "ref", "alt", "action", "af"]
    t = pq.read_table(d, columns=cols, filters=filters).to_pandas()
    for c in ("background_id", "chrom", "ref", "alt", "action"):
        t[c] = t[c].astype(str)
    return t


def causal_kept(gene: str, rule: str, threshold: float, custom: pd.DataFrame | None = None) -> bool:
    """Whether the frequency rule keeps the causal allele (its gnomAD record, as-is: no genome carries it).
    For a rule of your own, `custom` holds its CAUSAL__<gene> rows."""
    if custom is not None and len(custom):
        c = custom[custom.background_id == f"CAUSAL__{gene}"]
    else:
        c = causal_frequency()
        c = c[(c.gene == gene) & (c.rule == rule)]
    if len(c) != 1:
        raise KeyError(f"no causal frequency decision for {gene} under {rule}")
    return bool(is_candidate(c.action.to_numpy(), c.af.to_numpy(float), threshold)[0])


def candidate_keys(rows: pd.DataFrame, threshold: float) -> set[tuple[str, int, str, str]]:
    keep = is_candidate(rows.action.to_numpy(), rows.af.to_numpy(float), threshold)
    r = rows[keep]
    return set(zip(r.chrom, r.pos.astype(int), r.ref, r.alt))


def run_hash(gene: str, sample_id: str, retained: bool, fingerprint: str, keep: set[tuple[str, int, str, str]]) -> str:
    """Content hash of a case: identical inputs share one analysis (as in the research pipeline)."""
    body = "\n".join(f"{c}:{p}:{r}:{a}" for c, p, r, a in sorted(keep))
    return hashlib.sha256(("|".join([gene, sample_id, str(retained), fingerprint]) + "\n" + body).encode()).hexdigest()[:20]


def genome_store(cohort: str, genome_id: str) -> list[tuple]:
    p = GENOME_DIRS[cohort] / f"{genome_id}.tsv.gz"
    if not p.exists():
        raise FileNotFoundError(f"{p}" + (" (run `make hgdp` first)" if cohort == "HGDP" else ""))
    return load_store(p)


def write_phenopacket(terms: list[str], sample_id: str, dest: Path) -> None:
    packet = {"id": f"ranker-{sample_id}", "subject": {"id": sample_id, "sex": "UNKNOWN_SEX"},
              "phenotypicFeatures": [{"type": {"id": t}} for t in terms], "metaData": PHENOPACKET_META}
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(packet, indent=2, sort_keys=True) + "\n")


def build(cohort: str, rule: str, threshold: float, lso: bool, out: Path | None, genes: list[str] | None = None,
          genome_ids: list[str] | None = None, progress=print, freq_dir: Path | None = None) -> pd.DataFrame:
    """Build every case of one cohort and condition. With out=None nothing is written (check mode).
    freq_dir: your own decision tables (see frequency_rows) to build the cases of a new frequency rule."""
    g = genomes()
    g = g[g.cohort == cohort]
    if genome_ids:
        g = g[g.genome_id.isin(genome_ids)]
    dis = diseases()
    if genes:
        dis = dis[dis.gene.isin(genes)]
    prof = profiles()
    wanted = list(g.genome_id) + ([f"CAUSAL__{x}" for x in dis.gene] if freq_dir else [])
    rows = frequency_rows(cohort, rule, lso, wanted, freq_dir)
    if freq_dir and rows.empty:                 # a rule without a leave-self-out arm
        rows = frequency_rows(cohort, rule, False, wanted, freq_dir)
    custom = rows[rows.background_id.str.startswith("CAUSAL__")] if freq_dir else None
    by_genome = dict(tuple(rows.groupby("background_id", sort=False)))
    kept = {gene: causal_kept(gene, rule, threshold, custom) for gene in dis.gene}
    cases = []
    for i, gr in enumerate(g.itertuples(), 1):
        r = by_genome.get(gr.genome_id)
        keep_all = candidate_keys(r, threshold) if r is not None else set()
        store = genome_store(cohort, gr.genome_id) if out is not None else None
        for d in dis.itertuples():
            c, p, ref, alt = d.variant_key.split(":")
            causal = (c, int(p), ref, alt)
            keep = keep_all - {causal}
            retained = kept[d.gene]
            fp = prof.loc[d.gene, "fingerprint"]
            h = run_hash(d.gene, gr.sample_id, retained, fp, keep)
            row = dict(case_id=h if retained else "", gene=d.gene, genome_id=gr.genome_id, sample_id=gr.sample_id,
                       population=gr.population, cohort=cohort, rule=rule, threshold=threshold, leave_self_out=int(lso),
                       causal_retained=int(retained), n_candidates=len(keep) + int(retained),
                       inheritance_modes=EXOMISER_MODES[d.inheritance], vcf="", phenopacket="")
            if out is not None and retained:
                vcf = out / "vcfs" / f"{h}.vcf.gz"
                pkt = out / "phenopackets" / f"{d.gene}.{gr.sample_id}.json"
                if not vcf.exists():
                    write_run_vcf(store, keep, gr.sample_id, CONTIGS, vcf, causal=(*causal, d.genotype))
                if not pkt.exists():
                    write_phenopacket(prof.loc[d.gene, "hpo_terms"].split(";"), gr.sample_id, pkt)
                row.update(vcf=str(vcf.relative_to(out)), phenopacket=str(pkt.relative_to(out)))
            cases.append(row)
        if progress and (i % 20 == 0 or i == len(g)):
            progress(f"  {cohort} {rule} {threshold}: {i}/{len(g)} genomes")
    return pd.DataFrame(cases)


# -- outcomes ----------------------------------------------------------------------------------------------------
def hits(rank: pd.Series, ranked: pd.Series, retained: pd.Series, ks=KS) -> pd.DataFrame:
    """hit = 1 if rank <= k; 0 if ranked lower, not found, or the causal allele was filtered (a miss);
    NaN if the method was not run on a case whose causal allele was kept (never counted as a miss)."""
    rank = pd.to_numeric(rank, errors="coerce")
    rank = rank.where(rank > 0)
    out = {}
    for k in ks:
        h = ((rank <= k) & rank.notna()).astype(float)
        h[retained.to_numpy() == 0] = 0.0
        h[(~ranked.astype(bool).to_numpy()) & (retained.to_numpy() == 1)] = np.nan
        out[f"hit_{k}"] = h
    return pd.DataFrame(out, index=rank.index)


def hit_matrix(d: pd.DataFrame, k: int, genes: list[str], genome_ids: list[str] | None = None) -> np.ndarray:
    """Genomes x diseases matrix of hit_<k> (NaN where not run), columns in the order of `genes`."""
    piv = d.pivot_table(index="genome_id", columns="gene", values=f"hit_{k}", aggfunc="first", dropna=False)
    piv = piv.reindex(columns=genes)
    if genome_ids is not None:
        piv = piv.reindex(index=genome_ids)
    return piv.dropna(how="all").to_numpy(float)


def gz_lines(path: Path) -> list[str]:
    with gzip.open(path, "rt") as h:
        return h.readlines()
