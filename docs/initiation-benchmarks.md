# Initiation model validation benchmarks

ORFdata 0.74.0 · Models: `noderer2014, kozak_prior, orfdata.models`

- **Split policy**: held_out (deterministic SHA-256 grouped by gene_id, keeping isoforms and studies together)
- **Combined probabilities**: Combined translation probabilities are intentionally not fitted. Held-out results show low replicate agreement on weak upstream Kozak edits (50.5% in Ambrosini), modest occupancy-to-protein concordance (Spearman rho=0.225 in Plassmeyer), and coding-flank confounders (NCF1 Var 2 / Var 4). Keeping native units, abstentions, and unassigned fold_change prevents overclaiming calibration.

## Summary metrics

| Benchmark | Slice | Outcome | Method | Eligible / Total | Coverage | Abstention | Accuracy (resolved) | Error (resolved) | Top-k / frontier | 95% cluster CI | Spearman ρ | Notes |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- |
| orfdata_evidence | coding_with_ncorf | site_recovery_any_known | `first_aug` | 1939/1939 | 100.0% | 0.0% | 65.1% | 34.9% | 65.1% | [62.8%, 67.1%] (1747 gene_id) | - | multi_start_mean_recall=0.305; cds_top1=0.150 |
| orfdata_evidence | coding_with_ncorf | site_recovery_any_known | `longest_aug` | 1939/1939 | 100.0% | 0.0% | 96.2% | 3.8% | 96.2% | [95.4%, 97.1%] (1747 gene_id) | - | multi_start_mean_recall=0.452; cds_top1=0.957 |
| orfdata_evidence | coding_with_ncorf | site_recovery_any_known | `max_noderer` | 1939/1939 | 100.0% | 0.0% | 10.2% | 89.8% | 10.2% | [8.8%, 11.8%] (1747 gene_id) | - | multi_start_mean_recall=0.049; cds_top1=0.060 |
| orfdata_evidence | coding_with_ncorf | site_recovery_any_known | `orfdata_seq_only` | 1939/1939 | 41.9% | 58.1% | 66.4% | 33.6% | 89.8% | [63.0%, 69.7%] (764 gene_id) | - | multi_start_mean_recall=0.646; cds_top1=0.314 |
| orfdata_evidence | coding_with_ncorf | site_and_frame_cds | `first_in_frame_aug` | 1939/1939 | 99.9% | 0.1% | 98.3% | 1.7% | 98.3% | [97.7%, 98.9%] (1746 gene_id) | - | multi_start_mean_recall=0.461 |
| orfdata_evidence | coding_with_ncorf | site_and_frame_cds | `orfdata_annotation_frame` | 1939/1939 | 100.0% | 0.0% | 100.0% | 0.0% | 100.0% | [100.0%, 100.0%] (1747 gene_id) | - | multi_start_mean_recall=0.469 |
| orfdata_evidence | coding_with_ncorf | site_recovery_any_known | `orfdata_evidence_informed` | 1939/1939 | 94.3% | 5.7% | 100.0% | 0.0% | 100.0% | [100.0%, 100.0%] (1652 gene_id) | - | multi_start_mean_recall=0.531; cds_top1=0.000 |
| orfdata_evidence | coding_general | site_and_frame_cds | `first_aug` | 323/323 | 100.0% | 0.0% | 58.5% | 41.5% | 58.5% | [53.3%, 64.1%] (323 gene_id) | - |  |
| orfdata_evidence | coding_general | site_and_frame_cds | `longest_aug` | 323/323 | 100.0% | 0.0% | 94.4% | 5.6% | 94.4% | [91.6%, 96.9%] (323 gene_id) | - |  |
| orfdata_evidence | coding_general | site_and_frame_cds | `max_noderer` | 323/323 | 99.4% | 0.6% | 11.5% | 88.5% | 11.5% | [8.1%, 15.6%] (321 gene_id) | - |  |
| orfdata_evidence | coding_general | site_and_frame_cds | `orfdata_seq_only` | 323/323 | 59.1% | 40.9% | 66.5% | 33.5% | 81.7% | [60.2%, 72.8%] (191 gene_id) | - |  |
| orfdata_evidence | coding_general | site_and_frame_cds | `first_in_frame_aug` | 323/323 | 99.4% | 0.6% | 96.6% | 3.4% | 96.0% | [94.4%, 98.4%] (321 gene_id) | - |  |
| orfdata_evidence | coding_general | site_and_frame_cds | `orfdata_annotation_frame` | 323/323 | 100.0% | 0.0% | 100.0% | 0.0% | 100.0% | [100.0%, 100.0%] (323 gene_id) | - |  |
| orfdata_evidence | noncoding_catalog | site_recovery_any_known | `first_aug` | 965/965 | 100.0% | 0.0% | 39.5% | 60.5% | 39.5% | [36.7%, 42.6%] (706 gene_id) | - | multi_start_mean_recall=0.178 |
| orfdata_evidence | noncoding_catalog | site_recovery_any_known | `longest_aug` | 965/965 | 100.0% | 0.0% | 32.2% | 67.8% | 32.2% | [29.3%, 35.0%] (706 gene_id) | - | multi_start_mean_recall=0.182 |
| orfdata_evidence | noncoding_catalog | site_recovery_any_known | `max_noderer` | 965/965 | 100.0% | 0.0% | 10.8% | 89.2% | 10.8% | [8.8%, 12.8%] (706 gene_id) | - | multi_start_mean_recall=0.040 |
| orfdata_evidence | noncoding_catalog | site_recovery_any_known | `orfdata_seq_only` | 965/965 | 49.4% | 50.6% | 42.1% | 57.9% | 69.4% | [37.5%, 47.5%] (381 gene_id) | - | multi_start_mean_recall=0.475 |
| orfdata_evidence | noncoding_catalog | site_recovery_any_known | `orfdata_evidence_informed` | 965/965 | 91.2% | 8.8% | 100.0% | 0.0% | 100.0% | [100.0%, 100.0%] (657 gene_id) | - | multi_start_mean_recall=1.000 |
| sample_gse114002 | isolated_overlapping_uaug_gain | ribosome_loading_direction | `mechanistic_rule_reproduction` | 37/37 | 100.0% | 0.0% | 97.3% | 2.7% | - | [91.9%, 100.0%] (37 reference_interval) | - | Isolated SNV rule reproduction |
| sample_gse114002 | isolated_overlapping_uaug_loss | ribosome_loading_direction | `mechanistic_rule_reproduction` | 11/11 | 100.0% | 0.0% | 100.0% | 0.0% | - | [100.0%, 100.0%] (9 reference_interval) | - | Isolated SNV rule reproduction |
| sample_gse114002 | isolated_uorf_gain_or_loss | ribosome_loading_direction | `mechanistic_rule_reproduction` | 15/15 | 100.0% | 0.0% | 100.0% | 0.0% | - | [100.0%, 100.0%] (15 reference_interval) | - | Isolated SNV rule reproduction |
| sample_gse114002 | isolated_extension_gain_repression_countercheck | ribosome_loading_direction | `mechanistic_rule_reproduction` | 14/14 | 100.0% | 0.0% | 7.1% | 92.9% | - | [0.0%, 21.4%] (14 reference_interval) | - | Negative countercheck (extension != repression) |
| sample_gse114002 | all_snv_pairs | ribosome_loading_direction | `compare_initiation` | 1941/1941 | 5.7% | 94.3% | 87.4% | 12.6% | - | [80.4%, 93.5%] (99 reference_interval) | - | Same eligible 1,941 SNV pairs across methods |
| sample_gse114002 | all_snv_pairs | ribosome_loading_direction | `uaug_count_baseline` | 1941/1941 | 4.3% | 95.7% | 78.3% | 21.7% | - | [69.0%, 87.4%] (79 reference_interval) | - | Same eligible 1,941 SNV pairs across methods |
| sample_gse114002 | all_snv_pairs | ribosome_loading_direction | `main_noderer_baseline` | 1941/1941 | 12.8% | 87.2% | 55.2% | 44.8% | - | [48.9%, 61.8%] (174 reference_interval) | - | Same eligible 1,941 SNV pairs across methods |
| ambrosini_gse210035 | all_aug_preserving_pairs | protein_output_direction_and_magnitude | `noderer_point_direction` | 4988/4988 | 87.6% | 12.4% | 56.0% | 44.0% | - | [52.9%, 59.0%] (224 reference_context) | 0.141 | tied=619; replicate_lib_agree=3091/4988 (62.0%) |
| ambrosini_gse210035 | all_aug_preserving_pairs | protein_output_direction_and_magnitude | `compare_initiation` | 4988/4988 | 6.4% | 93.6% | 63.1% | 36.9% | - | [55.6%, 69.8%] (122 reference_context) | 0.141 | Conservative CI-separated upstream calls; coding-flank edits abstain |
| ambrosini_gse210035 | single_kozak_minus4_to_minus1 | protein_output_direction_and_magnitude | `noderer_point_direction` | 879/879 | 96.1% | 3.9% | 55.9% | 44.1% | - | [52.3%, 59.5%] (224 reference_context) | 0.098 | tied=34; replicate_lib_agree=444/879 (50.5%) |
| ambrosini_gse210035 | single_kozak_minus4_to_minus1 | protein_output_direction_and_magnitude | `compare_initiation` | 879/879 | 14.6% | 85.4% | 56.2% | 43.8% | - | [47.9%, 64.6%] (88 reference_context) | 0.098 | Conservative CI-separated upstream calls; coding-flank edits abstain |
| ambrosini_gse210035 | upstream_only_substitutions | protein_output_direction_and_magnitude | `noderer_point_direction` | 1324/1324 | 96.1% | 3.9% | 57.4% | 42.6% | - | [54.1%, 60.8%] (224 reference_context) | 0.175 | tied=52; replicate_lib_agree=682/1324 (51.5%) |
| ambrosini_gse210035 | upstream_only_substitutions | protein_output_direction_and_magnitude | `compare_initiation` | 1324/1324 | 21.5% | 78.5% | 65.1% | 34.9% | - | [57.4%, 71.6%] (122 reference_context) | 0.175 | Conservative CI-separated upstream calls; coding-flank edits abstain |
| ambrosini_gse210035 | coding_involving_plus4_to_plus7 | protein_output_direction_and_magnitude | `noderer_point_direction` | 3664/3664 | 84.5% | 15.5% | 55.4% | 44.6% | - | [51.1%, 59.4%] (224 reference_context) | 0.133 | tied=567; replicate_lib_agree=2409/3664 (65.7%) |
| ambrosini_gse210035 | coding_involving_plus4_to_plus7 | protein_output_direction_and_magnitude | `compare_initiation` | 3664/3664 | 1.0% | 99.0% | 47.2% | 52.8% | - | [25.0%, 66.7%] (11 reference_context) | 0.133 | Conservative CI-separated upstream calls; coding-flank edits abstain |
| plassmeyer_pmc12859497 | mpra_polysome_vs_luciferase_51 | occupancy_vs_protein_concordance | `assay_cross_comparison` | 51/51 | 100.0% | 0.0% | 60.8% | 39.2% | - | [44.0%, 74.6%] (42 gene) | 0.225 | native_aug_in_1507_design_windows=639/1507 |
| plassmeyer_pmc12859497 | short_constructs_51 | ribosome_loading_direction | `compare_initiation` | 32/51 | 6.2% | 93.8% | 50.0% | 50.0% | - | [0.0%, 100.0%] (2 gene) | - | Clipped short constructs (no padding); unassessed lack native AUG in window |
| plassmeyer_pmc12859497 | short_constructs_51 | protein_output_direction | `compare_initiation` | 32/51 | 6.2% | 93.8% | 50.0% | 50.0% | - | [0.0%, 100.0%] (2 gene) | - | Clipped short constructs evaluated against luciferase protein reporter |
| plassmeyer_pmc12859497 | full_leaders_51 | ribosome_loading_direction | `compare_initiation` | 51/51 | 7.8% | 92.2% | 50.0% | 50.0% | - | [0.0%, 100.0%] (4 gene) | - | Full transcript leaders (SequenceOI) evaluated against HEK polysome/total RNA |
| plassmeyer_pmc12859497 | full_leaders_51 | protein_output_direction | `compare_initiation` | 51/51 | 7.8% | 92.2% | 50.0% | 50.0% | - | [0.0%, 100.0%] (4 gene) | - | Full transcript leaders (SequenceOI) evaluated against luciferase protein reporter |
| diaz_de_arce_pmc5778536 | codon_AAG | non_aug_context_efficiency | `kozak_key_matches` | 1024/1024 | 100.0% | 0.0% | - | - | - | - | 0.000 | med(k=0)=0.3, med(k=1)=0.3, med(k=2)=0.3, fold(2/0)=1.0 |
| diaz_de_arce_pmc5778536 | codon_ACG | non_aug_context_efficiency | `kozak_key_matches` | 1024/1024 | 100.0% | 0.0% | - | - | - | - | 0.819 | med(k=0)=0.4, med(k=1)=1.8, med(k=2)=8.0, fold(2/0)=20.0 |
| diaz_de_arce_pmc5778536 | codon_AGG | non_aug_context_efficiency | `kozak_key_matches` | 1024/1024 | 100.0% | 0.0% | - | - | - | - | 0.000 | med(k=0)=0.2, med(k=1)=0.2, med(k=2)=0.2, fold(2/0)=1.0 |
| diaz_de_arce_pmc5778536 | codon_AUA | non_aug_context_efficiency | `kozak_key_matches` | 1024/1024 | 100.0% | 0.0% | - | - | - | - | 0.591 | med(k=0)=0.6, med(k=1)=1.0, med(k=2)=1.7, fold(2/0)=2.83 |
| diaz_de_arce_pmc5778536 | codon_AUC | non_aug_context_efficiency | `kozak_key_matches` | 1024/1024 | 100.0% | 0.0% | - | - | - | - | 0.413 | med(k=0)=0.4, med(k=1)=0.6, med(k=2)=0.7, fold(2/0)=1.75 |
| diaz_de_arce_pmc5778536 | codon_AUU | non_aug_context_efficiency | `kozak_key_matches` | 1024/1024 | 100.0% | 0.0% | - | - | - | - | 0.678 | med(k=0)=0.4, med(k=1)=1.2, med(k=2)=2.4, fold(2/0)=6.0 |
| diaz_de_arce_pmc5778536 | codon_CUG | non_aug_context_efficiency | `kozak_key_matches` | 1024/1024 | 100.0% | 0.0% | - | - | - | - | 0.796 | med(k=0)=0.5, med(k=1)=2.2, med(k=2)=18.1, fold(2/0)=36.2 |
| diaz_de_arce_pmc5778536 | codon_GUG | non_aug_context_efficiency | `kozak_key_matches` | 1024/1024 | 100.0% | 0.0% | - | - | - | - | 0.740 | med(k=0)=0.3, med(k=1)=1.0, med(k=2)=4.0, fold(2/0)=13.33 |
| diaz_de_arce_pmc5778536 | codon_UUG | non_aug_context_efficiency | `kozak_key_matches` | 1024/1024 | 100.0% | 0.0% | - | - | - | - | 0.459 | med(k=0)=0.3, med(k=1)=0.4, med(k=2)=2.0, fold(2/0)=6.67 |

## Curated assay-specific checks (18/18 passed)

| Check | Gene | Variant / Construct | Transcript | Assay | Outcome | Status | Observed | Citation |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `01_mlh1_c1ag_reporter` | MLH1 | c.1A>G (GFP reporter) | `ENST00000231790.6 (Ensembl 87)` | GFP_reporter | site_choice_and_frame | PASS | noderer_lead=318 (c.103), frame_dN=-34, with_titer=unresolved_alternatives | Parsons et al. (2015) PMC4041856 |
| `02_mlh1_c1ag_cell_free_negative` | MLH1 | c.1A>G (cell-free + MMR) | `ENST00000231790.6 (Ensembl 87)` | cell_free_translation_and_MMR | endogenous_production_and_function | PASS | has_negative=True, reasons=('start_specific_experimental_evidence', 'conflicting_negative_experiment_recorded') | Parsons et al. (2015) PMC4041856 |
| `03_brca2_exon2_skip` | BRCA2 | c.67+3A>G (exon 2 skipped) | `ENST00000380152.7 (Ensembl 87)` | GFP_reporter | site_choice_vs_frame_preservation | PASS | lead=449 (c.323), frame=496 (c.370, dN=-123), with_titer=unresolved_alternatives | Parsons et al. (2015) PMC4041856 |
| `04_elane_start_disruption` | ELANE | c.1A>G (start disruption) | `ENST00000263621 (Ensembl 115)` | immunoblot_and_iPSC_myelopoiesis | multiple_products | PASS | best=221, alts=(155, 485) | Tidwell et al. (2014) Blood, PMC3901069 |
| `05_elane_c_minus3_a_to_t` | ELANE | c.-3A>T | `ENST00000263621 (Ensembl 115)` | immunoblot_and_reporter | frame_retention_and_output_direction | PASS | frame=canonical_retained, output=decreased, noderer=104->89 | Tidwell et al. (2014) Blood, PMC3901069 |
| `06_ifngr2_c1ag_residual_non_aug` | IFNGR2 | c.1A>G | `ENST00000290219 (Ensembl 115)` | patient_cells_and_expression_rescue | residual_protein_and_function | PASS | output=decreased, proximal_non_aug=(131, 140, 143, 146, 155, 158), mechanisms=('canonical_start_lost', 'residual_non_aug_possible_unresolved') | Oleaga-Quintas et al. (2018) Hum Mol Genet 27(22):3919 |
| `07_cdkn2a_c_minus34_g_to_t` | CDKN2A | c.-34G>T | `ENST00000304494 (Ensembl 87)` | melanoma_kindred_and_reporter | protein_output_direction | PASS | output=decreased, mechanisms=('overlapping_uorf_gained',) | Liu et al. (1999) Nat Genet, PMID 9916806 |
| `08_hr_u2hr_start_loss` | HR | U2HR 2T>C | `ENST00000381418 (Ensembl 115)` | MUHH_genetics_and_luciferase | protein_output_direction | PASS | output=increased, main_delta=0, route_changed=True | Wen et al. (2009) Nat Genet, PMID 19122663 |
| `09_gata4_c_minus6_g_to_c` | GATA4 | c.-6G>C | `ENST00000532059 (Ensembl 115)` | functional_translation_assay | protein_output_direction | PASS | noderer=92->91 (ci_sep=False), output=unknown | Mohan et al. (2014) AJMG A, PMID 25099673 |
| `10_f8_kozak_relative_reductions` | F8 | c.-3G>C and c.-1C>T | `ENST00000360256 (Ensembl 115)` | luciferase_Huh7_HepG2 | protein_output_direction_and_relative_magnitude | PASS | c.-3G>C delta=-28 (decreased), c.-1C>T delta=-18 (decreased) | Gallet et al. (2026) Haemophilia, PMID 43194573 |
| `11_ncf1_var2_coding_bases` | NCF1 | Var 2 (+5..+7 G>A, Raji +69.2% protein) | `ENST00000289473 (Ensembl 115)` | Raji_clone_western_and_polysome | protein_output_confounder_limit | PASS | noderer=103->81, coding_flank=True, output=unknown | Ambrosini et al. (2022) NAR, PMC9561285 |
| `12_ncf1_var4_outside_window` | NCF1 | Var 4 (+6..+7 G>A, Raji +49.7% protein) | `ENST00000289473 (Ensembl 115)` | Raji_clone_western_and_polysome | protein_output_confounder_limit | PASS | noderer=103->103, coding_flank=True, output=unknown | Ambrosini et al. (2022) NAR, PMC9561285 |
| `13_plassmeyer_hpr_dual_mechanism` | HPR | chr16:72073929;C\|T;Family=13167;ENST00000356967 | `ENST00000356967` | HEK_MPRA_and_luciferase | conflicting_mechanisms_and_assays | PASS | output=unknown, mechanisms=('uorf_overlap_resolved', 'overlapping_uorf_gained', 'multiple_conflicting_mechanisms') | Plassmeyer et al. (2025) PMC12859497 |
| `14_plassmeyer_nsd2_short_vs_full` | NSD2 | chr4:1952809;G\|A;Family=13654;ENST00000382888 | `ENST00000382888` | HEK_MPRA_vs_LCL_and_luciferase | truncated_vs_full_leader | PASS | short=unknown, full=decreased (('uorf_gained',)) | Plassmeyer et al. (2025) PMC12859497 |
| `15_plassmeyer_smc5_short_vs_full` | SMC5 | chr9:70258993;GGGGCGCCTGGGTGGATGGGCGCTT\|G;Family=13387;ENST00000361138 | `ENST00000361138` | HEK_MPRA_luciferase_and_LCL_western | truncated_vs_full_leader_and_buffering | PASS | short=increased (conf=low), full=increased (('overlapping_uorf_lost',)) | Plassmeyer et al. (2025) PMC12859497 |
| `16_brca1_185delag_met128_minigene` | BRCA1 | c.68_69delAG (Met128 minigene) | `ENST00000357654 (Ensembl 115)` | minigene_translation_reinitiation | reinitiation_site_and_frame | PASS | frame_best=492 (dN=-127), met297_in_alts=True | Buisson et al. (2006) Hum Mutat, PMID 16941470 |
| `17_brca1_185delag_met297_tumor` | BRCA1 | c.68_69delAG (Met297 tumor cells) | `ENST00000357654 (Ensembl 115)` | tumor_cell_endogenous_isoform | reinitiation_site_and_frame | PASS | frame_best=999 (dN=-296), met128_in_alts=True | Wang et al. (2016) JCI, 87033 |
| `18_tmprss2_erg_t1e4_m4a` | TMPRSS2-ERG | T1:E4 fusion and M4a mutation | `ENST00000332149_E1:ENST00000398919_E4+` | fusion_construct_mutagenesis | site_choice_and_output_direction | PASS | junction=78 < m4a=156, lead=156, m4a_mut_output=likely_abolished_or_severely_reduced | Zammarchi et al. (2013) PLoS ONE, PMC3589450 |

## ORFdata evidence stratification and training-data overlap

- Selected transcripts: 3232 (unassessed non-AUG CDS: 5, no AUG: 0)
- Start codon counts: `{'ATG': 5793, 'CTG': 4, 'TTG': 1}`
- ORF class counts: `{'dORF': 253, 'doORF': 34, 'intORF': 344, 'lncRNA': 941, 'processed_transcript': 142, 'uORF': 1470, 'uoORF': 347}`
- Noderer Table S2 overlap: 2247/2252 (1838 unique 11-mer AUG contexts; Noderer Table S2 exhaustively covers all 65,536 synthetic 11-nt AUG flanks; transcript competition, multi-start routes, and endogenous/paired outcomes are out-of-sample.)

## Reproducing these results

The machine-readable tables are stored in `docs/data/initiation-benchmarks/summary.tsv`
and `docs/data/initiation-benchmarks/curated_checks.tsv`. Every external public dataset
is checksum-pinned in `orfdata.models.BENCHMARK_SOURCES` and cached through
`orfdata.SourceStore` (`datacache`) when `download=True` is passed explicitly:

```python
import json
from pathlib import Path
from pyensembl import EnsemblRelease
from orfdata import load_catalog
from orfdata.models import (
    build_orfdata_cases_from_catalog,
    run_initiation_benchmarks,
    write_benchmark_reports,
)

genome = EnsemblRelease(115, species="human")
cases = build_orfdata_cases_from_catalog(
    genome,
    load_catalog(),
    transcript_version_label="ensembl115",
    include_general_coding_contigs=("21", "22"),
)
controls = json.loads(Path("tests/data/initiation/curated_controls.json").read_text())
report = run_initiation_benchmarks(
    orfdata_cases=cases,
    controls_payload=controls,
    download=True,
    split="held_out",
)
write_benchmark_reports(report, "initiation-benchmarks-out")
```

To include live TITER (`zhangsaithu/titer@505e01a`) in curated checks #01
(*MLH1* `c.1A>G`) and #03 (*BRCA2* exon 2 skip) plus optional Gao test
validation (`767` positives / `9,914` negatives, combined AUROC `0.8918`,
average precision `0.6186`), pass a loaded `TiterEnsemble` and
`include_titer_gao=True`:

```python
from orfdata.models import load_titer_ensemble

ensemble = load_titer_ensemble(weights_dir="/path/to/titer")
report_with_titer = run_initiation_benchmarks(
    controls_payload=controls,
    include_screens=(),
    titer_ensemble=ensemble,
    include_titer_gao=True,
    titer_weights_dir="/path/to/titer",
)
```
