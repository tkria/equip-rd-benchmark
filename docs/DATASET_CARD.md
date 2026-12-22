# Dataset card

## Summary

EQUIP-RD is a benchmark of simulated rare-disease patients built from real genomes: 300 diseases, each with one
known pathogenic coding SNV and a phenotype profile, placed into 260 genomes from 13 populations (120 from the
1000 Genomes Project, 140 from the Human Genome Diversity Project), filtered against gnomAD v4.1 exomes. It measures
whether variant prioritisation performs equally across populations, including groups absent from the reference
database. Genome build GRCh38; autosomes; coding SNVs.

## Benchmark design

| | |
|---|---|
| **Diseases** | 300, one causal gene each. The causal variant is a coding single-nucleotide variant classified pathogenic or likely pathogenic in ClinVar (20260728) by more than one submitter without conflict, and absent from ClinVar 20240730, the release in the Exomiser data bundle. 75 diseases in each of autosomal dominant or recessive × missense or nonsense. |
| **Phenotypes** | One profile per disease, used for every genome: seven of the disease's HPO annotations, four of them replaced by a parent term, plus four unrelated terms (PhEval randomisation). |
| **Genomes** | 120 from the 1000 Genomes Project high-coverage call set: Yoruba (YRI), Han Chinese (CHB), European (CEU, the comparison group), Finnish (FIN), Punjabi (PJL) and Mexican-ancestry (MXL) genomes, 20 each; all these populations are represented in gnomAD. 140 from the Human Genome Diversity Project: four groups absent from gnomAD (Oceanian 28, Biaka 22, Mbuti 13, Indigenous Amazonian 17) and three control groups (Yoruba, Han, French; 20 each). |
| **Simulated patient** | The causal variant placed in a genome at the genotype its inheritance requires (heterozygous for dominant, homozygous for recessive diseases). 300 × 260 = 78,000 cases per frequency condition. |
| **Region** | Coding sequence of MANE v1.5 Select and Plus Clinical transcripts ± 50 bp, outside the GIAB difficult regions; autosomes; SNVs. |
| **Frequency filter** | gnomAD v4.1 exomes at 1%, with three rules: global allele frequency, group-maximum frequency (the default), filtering allele frequency (FAF). A variant without a frequency stays a candidate. 1000 Genomes individuals are part of gnomAD, so each one's own alleles are removed before filtering it. |
| **Outcome** | The rank of the causal gene. A causal variant removed by the filter is a miss. |
| **Comparison** | Recall at ranks 1, 5 and 10 per population; the difference from the comparison group over the same diseases (CEU for 1000 Genomes; the control groups for HGDP) with a 95% interval from 10,000 paired bootstrap replicates; equivalent when the whole interval lies within ± 0.10. |

## Intended use

- Evaluating frequency filters, variant effect predictors and gene prioritisation tools across genetic ancestries.
- Comparing a method with the tools evaluated in the paper (Exomiser 15.1.0, LIRICAL 2.4.1, DeepRare).

## Not intended for

- Estimating diagnostic yield in real patients: the patients are simulated, with one causal variant each, sampled
  phenotypes and coding SNVs only.
- Clinical interpretation of the causal variants or of any individual's genome.
- Inferring anything about the individuals whose genomes are used, or about their communities. The genomes stand in
  for patients of similar ancestry; they are not patients.
- Ranking populations. Group labels describe the source populations of the genomes, as recorded by their projects.

## Composition

| File | Rows | Columns |
|---|---|---|
| `data/diseases.tsv` | 300 | `gene` (key of the disease throughout), `disease_ids` (OMIM), `disease_name`, `variant_key` (`chr:pos:ref:alt`, GRCh38), `clinvar_variation_id`, `clinvar_significance`, `clinvar_review_status`, `inheritance`, `genotype` (placed: `0|1` dominant, `1|1` recessive), `consequence` (missense, nonsense), `stratum`, `organ_system_hpo`, `organ_system` (primary HPO branch), `selection_round` (1: the first 100 diseases; 2: the next 200, chosen after the first results), `profile_seed_key` (seed of the phenotype sampling), `clinvar_release`, `absent_from_clinvar_release`, `hpo_release` |
| `data/phenotype_profiles.tsv` | 300 | `gene`, `disease_id`, `n_terms`, `hpo_terms` (`;`-separated, in the order given to the tools), `fingerprint` (part of `case_id`) |
| `data/genomes.tsv` | 260 | `genome_id`, `sample_id` (1000 Genomes or HGDP identifier), `cohort` (1000G, HGDP), `population` (group code), `source_population` (the project's population label), `role` (comparison: CEU; represented: the other 1000 Genomes populations; absent: OCE, BIA, MBU, AMZ; control: HYRI, HAN, FRA), `group_label`, `genotypes_in_repository` |
| `data/genomes_1000g/<genome_id>.tsv.gz` | 120 files, about 33,000 SNVs each | no header: `chrom`, `pos`, `id`, `ref`, `alt`, `gt` (phased) |
| `data/frequency_1000g/<chrom>.parquet` | 22 files | `background_id` (= `genome_id`), `chrom`, `pos`, `ref`, `alt`, `alt_count`, `rule` (global, grpmax, faf95), `lso` (own alleles removed from gnomAD), `status`, `action` (`evaluate`, `retain_as_candidate`), `af` (compared with the threshold; missing when none) |
| `data/causal_frequency.tsv` | 900 | `gene`, `variant_key`, `rule`, `status`, `action`, `af`: the decision on each causal variant (no genome carries it, so no leave-self-out) |
| `data/analysis_region.bed.gz` (+ `.tbi`) | | the analysis region |
| `data/predictors/alphamissense.tsv` | about 72,000 | `variant_key`, `AlphaMissense`, `AlphaMissense_class`, `AlphaMissense_transcript` |
| `data/baselines/exomiser.tsv.gz` | 332,000 | `gene`, `genome_id`, `population`, `cohort`, `rule` (also the local-panel rules for HGDP), `threshold`, `leave_self_out`, `run_hash` (= `case_id`), `causal_retained`, `n_candidates`, `gene_rank`, `variant_rank` (worst rank among ties), `ranked` |
| `data/baselines/lirical.tsv.gz` | 78,000 | as Exomiser, with `gene_rank` (group-maximum rule only) |
| `data/baselines/deeprare.tsv.gz` | 7,800 | `gene`, `genome_id`, `population`, `cohort`, `rule`, `rank_strict` and `rank_lenient` (rank of the first proposal judged the true disease), `answered` (0: no answer, left out of recall); two genomes per population |
| `data/hgdp/samples.txt` | 140 | HGDP sample identifiers, for extraction |
| `data/hgdp/local_panel_sizes.tsv` | 140 | `sample_id`, `genome_id`, `group`, `n_unpruned`, `n_eligible`, `matched_n`: sizes of each genome's local panel (other members of its group, relatives removed) |
| `data/hgdp/expected_rebuild.tsv` | 140 | `genome_id`, `n_snvs`, `sha256_snvs`, `n_frequency_rows`, `sha256_frequency`: what `make hgdp` must reproduce |
| `data/source_data/*.tsv` | | the tables behind the paper's figures and text (below) |
| `data/SHA256SUMS` | | checksum of every file above |

Ranks are 1-based; an empty rank means the gene (or disease) was not returned or the case was not run
(`ranked` = 0). A case with `causal_retained` = 0 is a miss.

### Source-data tables

| File | In the paper |
|---|---|
| `diseases_by_organ_system.tsv` | Fig. 1 (diseases per HPO organ system) |
| `diseases_by_stratum.tsv` | Table S3 (diseases by inheritance and consequence) |
| `recall_by_rule_fig1_table_s3.tsv` | Fig. 1 genome counts, Table S3 recall, abstract counts (an earlier export of `recall_by_rule.tsv`, identical for the rows used) |
| `candidate_counts_by_stage.tsv`, `candidate_ratio_by_population.tsv` | Fig. 2a, e (candidates per genome and ratio to the comparison group, by rule and stage) |
| `predictor_candidate_ratio.tsv` | Fig. 2b, f; Figs 3, S1, S4 (candidates passing each predictor's cutoff, relative to the comparison group) |
| `predictor_recall.tsv` | Fig. 2c, g; Figs 3, S1, S4 (recall of the causal variant ranked by each predictor alone) |
| `recall_differences.tsv` | Fig. 2d, h; Table S2 (recall differences with intervals, verdicts and Holm-adjusted p) |
| `recall_by_rule.tsv` | Fig. S2 (recall per group, tool and frequency rule) |
| `reference_size_candidates.tsv`, `reference_size_predictor_candidates.tsv`, `reference_size_recall.tsv` | Fig. 3a–d, Figs S1, S3 (reference replaced by down-sampled gnomAD ancestry groups) |
| `reference_size_recall_first_100_diseases.tsv` | text (reference size, first 100 diseases) |
| `local_panel_candidates.tsv`, `local_panel_recall.tsv` | Fig. 3e–h, Fig. S4 (local reference panel for absent and control groups) |
| `local_panel_risk_model.tsv`, `local_panel_clinvar_removal.tsv` | Fig. 3i, Fig. S4 (risk that a panel removes a real causal variant) |
| `table_s1_diseases.tsv`, `table_s2_comparisons.tsv` | Additional files 2 and 3 |

`src/equip_rd/names.py` maps these names to the ones the figure code uses.

## Collection and processing

- **Diseases:** ClinVar 20260728 coding SNVs, pathogenic or likely pathogenic by more than one submitter without
  conflict, outside the GIAB difficult regions, carried by none of the genomes, absent from ClinVar 20240730;
  stratified by inheritance and consequence, with at least four diseases per primary HPO organ system where possible.
- **Phenotypes:** HPO v2026-06-23 annotations of the disease; PhEval-style randomisation with a fixed seed per disease.
- **Genomes:** 1000 Genomes high-coverage phased panel (NYGC, 20220422): unrelated individuals, the first 20 per
  population by sample identifier. HGDP statistically phased call set (Bergström *et al.*, 2020): individuals not part
  of gnomAD. Restricted to the analysis region; multi-allelic sites split and normalised.
- **Frequencies:** gnomAD v4.1 exome sites; global AF, group-maximum AF over the African/African American, Admixed
  American, East Asian, Middle Eastern, non-Finnish European and South Asian groups, and gnomAD's FAF (maximum over
  groups; recomputed exactly when a 1000 Genomes genome's own alleles are removed).
- **Tools:** see `docs/ADDING_A_METHOD.md` and the paper's Methods.

`tools/import_from_research_repo.py` produced every file under `data/` from the research repository; nothing was
edited by hand. `research_code/` holds the scripts that made the inputs.

## Known limitations

- Coding SNVs only; one causal variant per patient; the phenotype profile is sampled from annotations.
- 20 genomes per 1000 Genomes population and 13 to 28 per HGDP group: differences smaller than the minimum detectable
  difference (`mdd`) cannot be resolved.
- Predictors that use allele frequency are not independent of the 1000 Genomes genomes (they are in their training or
  input frequencies).
- The causal variants entered ClinVar after July 2024. Tools whose data, training or run-time lookups use a later
  ClinVar release, or the literature since, may know them; absence from the ClinVar release in the Exomiser data
  guards only against that route. See "Before you start" in `docs/ADDING_A_METHOD.md`.
- DeepRare results cover two genomes per population and depend on a language model and a judging model.

## Individuals and consent

The genomes come from projects whose participants consented to open public release of their data (1000 Genomes
Project; HGDP-CEPH panel). The HGDP genotypes are not redistributed here; they are rebuilt from the public release
by `make hgdp`. No new samples were collected.
