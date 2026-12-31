# 0.89.1

- Document OpenProt's CC BY 4.0 licence and current citation for the test fixtures and locally built catalogues (#277). The pinned 2.2 source files and existing builds are unchanged.

# 0.89.0

- Use `orfdata.translation_initiation` to find and compare start sites with `predict_start_sites` and `compare_start_sites`. Use `orfdata.translation_efficiency` for transcript-level predictions and reference tables.
- Score a single proposed start with `score_start_codon_context`. The default Noderer model reports why it cannot score a site such as CUG. An optional scorer can evaluate other codons. Default rankings and model weights are unchanged.
- Explicit imports from `orfdata.models` and `orfdata.translation` and the top-level `orfdata.predict_initiation_efficiency` warn through 0.x. They are scheduled for removal in 1.0.0. See the [migration guide](https://openvax.github.io/orfdata/initiation-models/#updating-python-imports).

# 0.88.0

- Add a common loader for optional translation initiation scorers and an offline TranslationAI adapter. Report predictions separately from start-site selection and record the human transcript pilot (#299).

# 0.87.0

- Build a catalogue offline from a directory of original, checksum-pinned downloads. Explain how to recover when the OpenProt publisher is unavailable (#272).

# 0.86.3

- Use supported submodule imports in tests and fixture generators. Show how to migrate CLI commands and preserve the upstream-only ORF selection before 1.0.0 (#268).

# 0.86.2

- Add `orfdata initiation --titer` to request local scores without enabling downloads (#298).

# 0.86.1

- Reject unterminated quoted fields in reference tables before they can swallow subsequent rows (#296).

# 0.86.0

- **Breaking API change (#292).** Use `SimpleTranslationEfficiency`, `OrthrusTranslationEfficiency` and `UTRLMTranslationEfficiency`. The corresponding functions are `load_simple_translation_efficiency`, `train_simple_translation_efficiency`, `simple_translation_efficiency_path`, `download_translation_efficiency_training_data` and `load_translation_efficiency_training_data`.
- Predictions and reference lookups label natural-log residuals with `units="ln_compositional_regression_residual"`. Use `mean_ln_translation_efficiency_residual`, `std_ln_translation_efficiency_residual`, the human and mouse source means, and `ln_translation_efficiency_residual_<panel>` in reference tables. The CPU batch output keeps native panel names and supplies units in DataFrame attributes. Custom heads require an explicit scale.
- Use `translation-efficiency-training-*`, `simple-translation-efficiency-weights-*` and `simple-translation-efficiency-*` in `orfdata data`. Published Ensembl 115 Parquet files and v3 weight archives remain usable without downloading or fitting again.

# 0.85.1

- Run full extracted-source-distribution lint and tests once per CI run (Python 3.13) while keeping sdist build, metadata (`twine check`), archive-content, isolated-install, bundled-catalog, and CLI checks across all supported Python versions (#288).

# 0.85.0

- Publish checksummed, pretrained SimpleTE models for human, mouse and joint prediction. Use `load_simple_te("human", download=True)` or `orfdata data fetch simple-te-weights-human`. Subsequent loads work offline without the training tables.
- Count the upstream AUG feature once in SimpleTE v3 (#289). The corrected layout has 331 sequence columns. Model archives record the architecture and training data revision separately. Download v3 weights or retrain once using the existing cached inputs. Older fits remain in their own cache.

# 0.84.0

- Include SimpleTE in the base install and make it the default live predictor. Replace XGBoost with scikit-learn and store verified, pickle-free arrays. Run training once to refresh older fits. Existing training downloads are reused.
- Rename the `translation` command to `translation-efficiency`. Select `--model ribonn` or `model="ribonn"` for live RiboNN predictions, including dog transfer. Precomputed RiboNN tables are unchanged.
- Train one species-conditioned human and mouse model with `orfdata translation-efficiency train --species human mouse`. Predict with `--model joint` and one target species.
- Expose training data, trained models and precomputed scores through `orfdata data` with `--kind translation-efficiency` (#286).

# 0.83.0

- Add the optional SimpleTE model for human and mouse spliced mRNAs. Download measured training data, train and cache separate CPU fits, and score individual transcripts or batches. The default RiboNN predictor and reference tables are unchanged.

# 0.82.0

- Add `orfdata.translation` and `orfdata translation` for spliced mRNA features and transcript-specific predictions (#282). Ensembl 115 human, mouse and dog Parquet tables have separate checksummed releases, explicit missingness and exact reference checks. Dog scores use cross-species transfer.
- Add optional live RiboNN inference from the verified Zenodo archive, ViennaRNA folding, and adapters for caller-supplied Orthrus TE probes and UTR-LM TE heads. Preserve native prediction units separately from Ribo-seq measurements.
- Reject invalid Noderer offsets and CDS ends inside start codons. Keep incomplete Kozak contexts unscored when classifying upstream blockers (#283).

# 0.81.1

- Fix destroyed annotated start codons mutated to a stop codon (`ATG -> TAA/TAG/TGA`) receiving a non-zero `aa_length` and translating the stop codon as `'M'` (`CandidateStart.translate()` now returns `""` with `stop_offset == start_offset` and `aa_length == 0`) (#280).
- Fix `assess_routes` falsely reporting `reinitiation_permissive_upstream=True` from an earlier short uORF across an intervening longer non-strong uORF (#278).
- Validate transcript offset bounds in `layout_blocks`, raising `ValueError` instead of projecting out-of-bounds genomic coordinates when an offset is negative or `>= total_length` (#279).

# 0.81.0

- Treat optional TITER scores as experimental reporting-only evidence by default until held-out validation establishes selection gain (#270):
  - Add `affects_selection: bool = True` to `SiteScore` (serialized in `to_dict()`) and default `TiterSiteScorer` / `titer_site_scorer()` / `TiterEnsemble.score_site(s)` / `TiterPrediction.to_site_score()` to `affects_selection=False`.
  - Keep raw TITER scores, explicit missingness (`unavailable_reason`), `PairedCandidate.score_deltas`, and ordering disagreement flags (`experimental_model_conflict:...` via `experimental_model_conflicts()` in `orfdata.models`) visible on `InitiationSelection.model_conflicts` while preserving the baseline `leading_initiation` and `frame_preserving` calls (for example preserving `c.103` on *MLH1* `c.1A>G`).
  - Pass `affects_selection=True` (or `--titer-affects-selection` on `orfdata initiation`) to opt into conflict abstention (`unresolved_alternatives`).
- Deprecate top-level `orfdata.ReferenceORF` alias in favor of `orfdata.TranscriptORF` for removal in `orfdata 1.0.0`, slimming `orfdata.__all__` to 37 core names while preserving backwards-compatible imports (#268 Phase 2).

# 0.80.0

- Use **translation initiation site (TIS)** terminology consistently across the CLI, public Python API docstrings, and guides, reserving **TSS** for transcription start site (#273):
  - Update `orfdata --help`, `orfdata initiation --help`, `docs/cli.md`, and `docs/initiation-models.md` to identify translation initiation sites, describe both single-site and transcript-wide modes, state zero-based 5′-to-3′ transcript offsets, and add an executable example connecting `assess_initiation` / `compare_initiation` to Varcode's per-effect and paired start-site comparisons.
  - Clarify public docstrings for `InitiationContext`, `predict_initiation_efficiency`, `assess_initiation`, and `compare_initiation` without altering existing imports, commands, or serialized field names.
- Label translation start predictions separately from reference annotations and experimental evidence (#274):
  - Add `format_initiation_summary()` in `orfdata.models` and update `orfdata initiation` output to display **Annotated coding start**, **Predicted translation start** (with provisional, unresolved, or evidence-supported status, alternatives, and conflicts), and **Best frame-preserving start** separately, and label single-site Noderer/TITER scores explicitly as model predictions.
  - Reconcile the `docs/initiation-models.md` guide example against the tested model (`83 (77-90)` `provisional_lead` at offset 6 and `77 (71-83)` `competing_alternative` at offset 18 with `annotation_anchor=18`) and document the four layers (reference annotations, candidate codons, experimental evidence, and model predictions) with regression tests checking the rendered guide table and an unresolved case.

# 0.79.0

- Deprecate the `orfdata download` and `orfdata downloads` CLI aliases for removal in `orfdata 1.0.0`, pointing callers to `orfdata data` (#268):
  - Emit a `DeprecationWarning` and `stderr` notice (leaving `stdout` / `--json` output unchanged) when invoking `orfdata download` or `orfdata downloads`.
  - Update `data_parser()` and `download_cli.run()` default `prog` from `"orfdata download"` to `"orfdata data"`.
  - Update CLI documentation examples from `orfdata download` to `orfdata data`.

# 0.78.0

- Slim the top-level `orfdata` public namespace from 161 to 38 core entry points and deprecate flat submodule re-exports and legacy aliases for removal in `orfdata 1.0.0` (#268):
  - Consolidate all 28 public viral API symbols onto `orfdata.viral` via lazy PEP 562 re-exports from `viral_panel`, `viral_coverage`, `viral_registry`, and `viral_subsets`, eliminating the `viral_subsets` module/function collision on canonical imports.
  - Keep all deprecated top-level flat re-exports (`DEPRECATED_EXPORTS`) and legacy aliases (`DEPRECATED_ALIASES`: `UORFCatalog`, `UORFRecord`, `UORFPeptide`, `load_uorf_catalog`, `PinnedEnsemblGenome`) working with `DeprecationWarning` messages naming `orfdata 1.0.0` and the canonical submodule or replacement.
  - Emit `DeprecationWarning` on `UORFRecord`, `UORFCatalog`, `load_uorf_catalog()`, and `orfdata.genomes.PinnedEnsemblGenome`, and remove the redundant private `orfdata.genomes._pinned` wrapper in favor of `resolve_pinned_genome`.
  - Update documentation and `tools/` examples to use canonical submodule imports (`orfdata.viral`, `orfdata.liftover`, `orfdata.models`, `orfdata.datasets`, `orfdata.catalogs`, `orfdata.rna`, `orfdata.downloads`, `orfdata.data_resources`, `orfdata.genomes`, `orfdata.pairing`).

# 0.77.0

- Expose all sorted, deduplicated full placements from `ChainFile.locate(contig, start, end)` by default (`prefer_same_contig=False`), matching its docstring and eliminating the need for downstream callers such as `varcode` to inspect `ChainFile._index` (#253):
  - Preserve `ChainFile.map()` and `lift_catalog()` fix-patch / same-contig disambiguation via `locate(..., prefer_same_contig=True)`.
  - Validate 1-based inclusive coordinates (`1 <= start <= end`) in `ChainFile.locate` and remove the redundant internal `_pinned` wrapper in `orfdata/liftover.py` in favor of `find_pinned_chain`.

# 0.76.1

- Fix spurious directional changes and broken ties on identical TITER 203-base windows across different batch shapes (#264):
  - Deduplicate and LRU-cache normalized 203-base windows on `TiterEnsemble` (`predict_windows`, `max_window_cache=8192`, `clear_window_cache`) so identical windows across `reference` and `alternate` in `compare_initiation` receive bit-identical scores (`delta == 0.0`) and avoid redundant forward passes.
  - Add floating-point tie tolerance (`scores_numerically_equal`, `SCORE_FLOAT_RTOL=1e-6`, `SCORE_FLOAT_ATOL=1e-6`) in `compare_site_scores` and `compare_allele_scores` so sub-epsilon float32 BLAS batch roundoff never flips `unchanged`/`tie` into `increased`/`decreased` even across uncached ensembles with different batch shapes.
  - Add full paired *BRCA2* exon 2 skip regression tests in `tests/test_titer.py` covering both cached and uncached batch shapes.

# 0.76.0

- Add a simple, explicitly exploratory sequential/competing-ORF ribosome scanning-flux prototype in `orfdata.models.flux` (`simulate_scanning_flux`, `compare_scanning_flux`, `ScanningFluxParams`, `ScanningFluxResult`, `SiteFlux`, `FluxComparison`, `estimate_capture_fraction`) without changing default `assess_initiation` or `compare_initiation` selection/abstention rules (#263):
  - Uses a two-scalar conserved Markov sweep (`f_ready` competent 43S complexes plus `f_reload` post-termination 40S subunits reloading after short upstream ORFs `<= 40` aa) capturing leaky scanning, overlapping uORF attenuation, short-uORF length/spacing reinitiation, and upstream in-frame N-terminal extension flux (`canonical_frame_flux`).
  - Add `evaluate_sample_multi_uaug_flux` in `orfdata.models.benchmarks` benchmarking the zero-fitted-parameter prototype on gene-grouped held-out Sample et al. (GSE114002) human 5' UTRs (`uAUG >= 1`: Spearman rho `0.658`, `r = 0.681` vs `-uAUG` `0.194` and `main Noderer` `0.094`; `uAUG >= 3`: `r = 0.799`), plus unit tests in `tests/test_scanning_flux.py` and documentation in `docs/initiation-models.md`.
  - Fix optional TITER real-weight regression tests in `tests/test_titer.py` to check local weight availability at runtime rather than collection time so `conftest.py` cache isolation works cleanly even when TITER weights are cached on the host.

# 0.75.0

- Add optional local TITER translation initiation context scoring (`orfdata.models.titer`) alongside Noderer 2014 without changing Noderer's API or units (#257):
  - Add pure-NumPy inference (`predict_titer_context`, `predict_titer_contexts`, `TiterEnsemble`, `load_titer_ensemble`, `titer_site_scorer`, `TiterSiteScorer`) reading numeric tensors directly from upstream Keras 2.1.4 HDF5 weights (`zhangsaithu/titer@505e01a`) via optional `h5py` (`pip install 'orfdata[titer]'`), with zero TensorFlow/Keras/PyTorch dependencies, zero import-time loading, and zero unpickling.
  - Pin byte sizes and SHA-256 checksums for all 32 upstream weights (`TITER_WEIGHT_ASSETS`), Gao codon priors (`TITER_PRIOR_ASSET`, parsed statically without unpickling via `read_titer_prior_dict`), and Gao test archive (`TITER_GAO_TEST_ASSET`) as non-redistributable assets resolved from `weights_dir` / `ORFDATA_TITER_WEIGHTS_DIR` or explicit `SourceStore` downloads (`download=True`).
  - Add vectorized batch scoring (`score_batch`) in `enumerate_candidates`, optional live TITER support in `evaluate_curated_controls`, `run_initiation_benchmarks`, `format_candidate_table`, and `orfdata initiation --titer-weights-dir`, plus optional `evaluate_titer_gao_validation` reproducing the expanded Gao test set (767 positives, 9,914 negatives; combined AUROC 0.8918, average precision 0.6186) and the COLO829 SV3, *MLH1* `c.1A>G`, and *BRCA2* exon 2 skip regression checks.

# 0.74.0

- Add reproducible transcript-wide initiation benchmark suite and validation reports across ORFdata evidence, three paired public screens, non-AUG reporter contexts, and all 18 curated clinical checks (#259):
  - Add checksum-pinned public benchmark source registry in `orfdata/models/benchmark_sources.py` using `SourceStore` (`datacache`) for Sample et al. (GSE114002 / GSM3130443), Ambrosini et al. (GSE210035), Plassmeyer et al. (PMC12859497 Tables S1.3/S2.4/S3), and Diaz de Arce et al. (PMC5778536, CC BY-NC 4.0 fetched from upstream without redistribution), with local file override support and zero implicit downloads.
  - Add `orfdata/models/benchmarks.py` (`evaluate_orfdata_evidence`, `evaluate_sample_screen`, `evaluate_ambrosini_screen`, `evaluate_plassmeyer_screen`, `evaluate_diaz_de_arce_non_aug`, `evaluate_curated_controls`, `run_initiation_benchmarks`, `render_benchmark_markdown`, `write_benchmark_reports`) keeping gene/isoform/context-grouped splits, Noderer Table S2 overlap audits, cluster-bootstrap 95% confidence intervals, occupancy vs protein output separation, and explicit baseline comparisons (`first_aug`, `first_in_frame_aug`, `longest_aug`, `max_noderer`, `orfdata.models`) on identical eligible denominators.
  - Fix single-candidate scanning-frontier model-conflict checks in `select_leading_initiation` so optional external scorers disagreeing with Noderer on reachable immediate alternatives (such as TITER vs Noderer on *BRCA2* exon 2 skipped `c.323` vs `c.370`) abstain explicitly as `unresolved_alternatives`.
  - Publish full reproducible validation results in `docs/initiation-benchmarks.md` and TSV tables in `docs/data/initiation-benchmarks/` (`summary.tsv`, `curated_checks.tsv`), plus compact license-clean offline fixtures (`tests/data/initiation/benchmark_fixture/`) and tests (`tests/test_initiation_benchmarks.py`).

# 0.73.0

- Add `orfdata.models` for transcript-wide competing translation initiation assessment and paired allele comparison (#258):
  - Add `assess_initiation(transcript)` and `compare_initiation(reference, alternate, coordinate_map)` in `orfdata.models` (`transcript.py`, `candidates.py`, `routes.py`, `scoring.py`, `ranking.py`, `compare.py`), keeping prediction methods distinct from `orfdata.model` reference ORF types and keeping the existing Noderer API unchanged.
  - Enumerate `ATG`, near-cognate `CTG`/`GTG`/`TTG`, genetic-code starts (tables 1, 2, and 3), and annotated or experimentally supported starts (such as `ACG`), tracking codon class, genetic-code eligibility, start-specific support, and model applicability independently.
  - Discover first in-frame stops or partial 3′ boundaries in one linear reverse pass per reading frame (`find_stop_offsets_by_frame`), materializing protein sequences lazily and preserving very short competing ORFs (1-aa/2-aa uORFs) before export filters.
  - Evaluate scanning, leaky scanning, short-uORF reinitiation, overlapping attenuation, internal initiation (IRES), and missing-5′-flank uncertainty in one `O(K log K)` sweep (`assess_routes`), preserving native Noderer units/95% CIs and optional external site scorers without raw score averaging or uncalibrated cross-codon numeric comparisons.
  - Keep three outputs strictly independent (`leading_initiation`, `frame_preserving`, and `canonical_output` with unassigned `fold_change`), reporting model conflicts, multiple products, and conservative abstentions explicitly.
  - Extend `orfdata initiation SEQUENCE` (when `START_OFFSET` is omitted) to print the compact per-site table or `--json` assessment, document assumptions and held-out ORFdata evidence metrics in `docs/initiation-models.md`, and add offline tests with real Ensembl and Plassmeyer control sequences (`tests/test_initiation_models.py`, `tests/data/initiation/curated_controls.json`).

# 0.72.0

- Predict relative mammalian AUG initiation efficiency and 95% bounds with the offline Noderer 2014 model. Use predict_initiation_efficiency, InitiationContext.initiation_efficiency or the orfdata initiation command (#254, #255).

# 0.71.0

- Import the Wang et al. 2021 mouse tissue/stage RNA-seq, Ribo-seq, ncORF, and linked PRIDE `PXD025201` proteomics dataset (#10):
  - Add `orfdata/sources/mouse_translatome.py` (`importer="wang-mouse-translatome-v1"`) and register build-only open-access dataset `wang-mouse-developmental-translatome` (`2026-12-17.1`, `redistributable: true`) in `orfdata/data/datasets.json` on `GRCm38` / GENCODE `M18` (`C57BL/6`).
  - Import all 48 `GSE94982` RNA-seq and Ribo-seq libraries (6 tissues × E15.5 embryonic / P42 adult × 2 replicates across 22,055 genes; 1,058,640 exon-level TPM measurements with 24 `same_specimen` pairs keeping stages strictly separate), all 9,555 actual mouse noncanonical translated ORFs from `PMC8216458` Table S7 (6,702 uORFs, 830 dORFs, 2,023 lncRNA smORFs with genomic coordinates, exon blocks, sequences, 12-context calls, and 827 MS flags), and PRIDE `PXD025201` MaxQuant proteomics (6,453 protein groups × 16 LC-MS/MS runs across Brain and Liver only, with technical runs sharing biological `sample_id`, `biological_replicate` cross-modality pairings, explicit missing-mate pairings for Heart/Kidney/Lung/Retina, unresolved protein-group `ReferenceMapping`s, and preserved reverse/contaminant/site-only flags).
  - Add `mouse_translatome_coverage()`, compact open-access fixtures (`tests/data/mouse_translatome/`), and tests (`tests/test_mouse_translatome.py`).

# 0.70.0

- Import the Chothani et al. 2022 human smORF RNA-seq, Ribo-seq, translation-efficiency, and MS atlas (#9):
  - Add pure-Python BIFF8 `.xls` reader [orfdata/xls.py](orfdata/xls.py) (`read_xls_sheets()`) using only the Python standard library so legacy supplementary workbooks parse without adding external dependencies.
  - Add `orfdata/sources/chothani.py` (`importer="chothani-human-smorf-v1"`) and register build-only dataset `chothani-human-smorf-translation` (`2026-12-17.1`, `redistributable: false`) in `orfdata/data/datasets.json`, keeping NCBI GEO count/series files public domain while pinning Elsevier User License supplementary tables (`mmc2.xls`, `mmc3.xls`, `mmc4.xlsx`, `mmc9.xlsx`) for local user builds.
  - Preserve 3,398,485 observations across three separated scopes on GRCh38 / Ensembl 92 + FANTOM-CAT: (1) 79 GEO Ribo-seq and 57 29-bp length-matched RNA-seq replicate count libraries across 20,423 canonical genes with 57 exact `same_specimen` pairings, 22 unmatched/re-sequenced Ribo-only pairings, and 79/79 Table S1 periodicity/P-site QC attachment; (2) 11 tissue/cell-type `tissue_aggregate` TPM profiles (`RNAseqL29_TPM` and `Riboseq_TPM`) across all 20,423 canonical genes and all 7,767 smORFs with `parent_rna_context` links and explicit `TargetMapping` classifications retaining all 3,889 non-AUG starts and 4,379 FANTOM-CAT transcripts verbatim; and (3) separate unpaired externally integrated MS support (`5,763` PSMs across `614` smORFs stored as `spectrum_count` / `PSM`, never whole-cell protein abundance).
  - Add `chothani_source_coverage()`, public-domain GEO fixtures (`tests/data/chothani/`), and offline tests (`tests/test_chothani.py`).

# 0.69.0

- Complete the Eraslan et al. 2019 companion human tissue reprocessing view (#8):
  - Add `orfdata/sources/eraslan.py` (`importer="eraslan-human-tissue-v1"`) and register build-only CC-BY-4.0 companion dataset `eraslan-human-tissue-companion` (`2026-12-17.1`) in `orfdata/data/datasets.json`, kept strictly separate from `wang-human-tissue-abundance` with shared Wang specimen IDs (`V122`..`V176`) and explicit `reanalysis_of`, `independent_study=False`, and `additional_biological_replicate=False` metadata.
  - Preserve all three published Eraslan views across the 29 healthy human tissues (`2,856,867` total observations): Table EV1 natural-scale protein iBAQ (`15,210` protein-group rows / `13,664` genes; `120,028` unquantified zeros stored as `not_measured` with `value=None` and unresolved protein-group `ReferenceMapping`s), Table EV2 replicate-level exonic and intronic integer read counts for `13,044` major-isoform transcripts across `54` replicates (`0` preserved as genuine `measured` zero read counts), and Table EV3 matched `log10` mRNA FPKM, median-centered `log10` protein iBAQ, and derived `log10` PTR (`input_measurements` linked, arithmetic validated within `0.002`) for `11,575` genes with whitespace-padded `NA` cells stored as explicit `missing` observations under the joint missingness mask.
  - Record Eraslan's protein-level major-isoform selection as explicit analysis metadata (`not_proof_of_isoform_unique_peptides=True`), expose `eraslan_companion_coverage()` for offline inspection, update `docs/human-tissue.md`, and add compact CC-BY-4.0 fixtures (`tests/data/eraslan/`) and tests (`tests/test_eraslan.py`) including real PyEnsembl Ensembl 83 gene/transcript queries alongside alternative ORF queries.

# 0.68.0

- Complete the curated TransCODE MS import and preserve run/sample-level peptide observations (#15):
  - Add `orfdata/sources/transcode.py` (`importer="transcode-ms-v1"`) and register build-only dataset `transcode-human-ms-evidence` (`2026-12-16.1`) in `orfdata/data/datasets.json`, keeping Nature supplementary tables (`CC BY-NC-ND 4.0`) non-redistributable while pinning upstream checksums alongside MIT-licensed author run counts (`VanHeeschLab/deutsch_kok_et_al_2024`) and CC0 PRIDE `PXD066599` PRM tables.
  - Preserve un-pooled run/sample-level HLA peptide observations (`51,179` rows across `450` samples and `4,542` MS runs linked 100% to Table S8), link every Table S6 pooled HLA count (`3,116` peptides) and Table S7 ORF count (`1,785` ORFs) directly to its contributing records via `input_measurements`, and keep repeated MS runs of one sample distinct from independent biological replicates.
  - Import the curated non-HLA PeptideAtlas 2023-06 digest tables (Table S2 `516` peptides including `32` explicit decoys and `331` `exclude`-flagged rows; Table S3 `183` ORFs), build FDR metrics (Tables S15/S16), synthetic-peptide validation (Table S4, `31` pairs), annotation outcomes and `121` `peptidein` entries (Table S12, kept separate from community spectrum reviews and functional proof), and PRIDE `PXD066599` Skyline PRM light-transition areas (`14` run-level observations, explicitly recording that heavy-isotope calibration ratios are absent).
  - Add `transcode_source_coverage()` for offline inspection of reconciled counts, FDR thresholds, licenses, and the `PXD066599` PRM audit, plus license-clean offline fixtures (`tests/data/transcode/`) and tests (`tests/test_transcode.py`).

# 0.67.0

- Import and version the expanded GENCODE Phase 2 Ribo-seq translated-ORF reference catalogue on GENCODE v45 / GRCh38 (#16):
  - Register optional buildable catalogues `gencode-riboseq-phase2-primary` (10,127 ORFs, priority 15) and `gencode-riboseq-phase2-comprehensive` (28,359 ORFs, priority 18) backed by checksum-pinned EMBL-EBI BED12/FNA/FAA and GENCODE v45 GTF/transcript FASTA assets via `orfdata/sources/gencode_riboseq.py` (`importer="gencode-riboseq-v2"`), keeping the bundled 7,264-ORF Phase 1 catalogue untouched as the offline default.
  - Validate every Phase 2 ORF against pinned GENCODE v45 spliced exon paths, transcript coding DNA, start/stop codons, and NCBI table 1 translations, declaring non-table-1 starts on `ORFModel.start_codon`, preserving raw source labels (`PT` normalized to `processed_transcript`, raw `CDS` preserved verbatim on `PEG10`) separately from GENCODE host transcript biotypes, and keeping computational `.faa` translations strictly separate from MS protein-detection evidence.
  - Add `reconcile_phase1_phase2()` and `gencode_phase2_coverage()` in `orfdata.sources.gencode_riboseq` for versioned Phase 1 to Phase 2 lineage mapping (exact matches, renamed aliases, reused-ID conflict checks, same-stop splits/merges, retirements, and cross-release biotype reclassifications).
  - Fix `ORFCatalog` initiation-context path validation and `annotate_initiation_snv()` for 1-aa start-stop ORFs (6 nt coding length, where downstream context bases `+7..+9` extend past the stop codon).

# 0.66.0

- Complete viral coding-reference curation, non-GDC HDV support, and family-level qualification across all 200 GDC entries (#91, #93, #94, #95, #96, #97, #98, #104):
  - **Curated host associations, ICTV taxonomy, and cancer evidence (#104):** Add `HostAssociation`, `viral_taxonomy()`, and checksummed `orfdata/data/viral/gdc-grch38-d1-vd1-taxonomy.tsv` (built by `tools/build_gdc_viral_taxonomy.py`) covering all 200 historical GDC entries plus non-GDC HDV. Preserve explicit `documented_curated`, `isolation_host`, `experimental`, and `unknown` host evidence (`HPV-mRTRX7` remains unknown host rather than guessing human), `pending_classification` for 13 pending `HPV-m*` isolates, non-human natural host *Macaca mulatta* (`9544`) and IARC Group 3 for SV40 vs IARC Group 1 human MCPyV, multi-host `(9606, 9598)` for HBV/HTLV-1/HDV, reference aliases (`chrEBV` for EBV), and IARC Volume 139 cancer-evidence distinctions (CMV Group 2B, MCPyV/HDV Group 1, HTLV-1 direct causality vs HIV immunosuppression). Register `macaca_mulatta` (`9544`) and `pan_troglodytes` (`9598`) in `orfdata/reference.py`.
  - **Offline non-GDC HDV reference (`NC_001653.2`, #96):** Bundle `orfdata/data/viral/hdv-refseq-CDS.json.gz` (built by `tools/build_hdv_cds.py`) with circular minus-sense antigenomic `S-HDAg` (`NP_077804.1`) and ADAR1 RNA-edited `L-HDAg` (`NP_597693.2`, via `RNAEdit` without mutating reference DNA), kept strictly outside the historical 200-row GDC snapshot.
  - **Curated INSDC polyprotein products & Proteome integration (#96, #97, #104):** Add `orfdata/data/viral/gdc-grch38-d1-vd1-products.json` (built by `tools/build_gdc_viral_products.py`) automatically attaching exact `(genome_sha256, protein_sha256)`-matched INSDC `ProteinProduct`s on installed HCV-1 (10 `mat_peptide`s), HCV-2 (10 `mat_peptide`s), HIV-1 (gag/pol/env mature & signal peptides), and HTLV-1 (5 `mat_peptide`s). Enrich installed `gdc-viruses` `ViralReference` objects by exact genome SHA-256 and allow curated installed references with verified source hashes and host associations into `Proteome.build(..., viral=...)`.
  - **Viral family qualification & fixtures (#91, #93–#98):** Add compact real-source NCBI fixtures and tests covering CMV (`AY446894.2`, `UL30A` `ACG` start + spliced `UL36`), EBV (`chrEBV` alias + `AJ507799.2`), KSHV (`AF148805.2`, spliced lytic `ORF50` + latent `ORF73`), HBV/HCV-1/HDV (`NC_004102.1` F/ARFP + 10 `mat_peptide`s), HTLV-1/HIV-1/HIV-2 (`NC_001802.1` `-1` slippage `gag-pol`, antisense `asp`, `nef` amber readthrough, 15 peptides), MCPyV vs SV40 (`HM011556.1` vs `J02400.1`), and pending/unknown HPV isolates (`U85660.1`, `KC113191.1`).

# 0.65.0

- Complete ORF and RNA model extensions for IRES-linked extra ORFs, recoded translation paths, non-Ensembl/circular/fusion RNAs, and precursor/polyprotein processed products (#63, #65, #66, #67):
  - **Recoded translation paths & programmed frameshifts (#65):** Add `read_orf_path()`, `RecodingEvent`, `TranscriptORF.frameshifts`, `TranscriptORF.ordered_coding_blocks`, `TranscriptORF.recoding_events`, `TranscriptORF.recoding_events_at()`, and `TranscriptORF.map_genomic_positions()` supporting `-2`/`-1`/`+1`/`+2` programmed frameshifts (including `-1` ribosomal-slippage reread bases without fake exon deletions), selenocysteine, stop-codon readthrough, RNA editing, and explicit ribosome skipping distinct from proteolytic processing. Enable `-1` slippage viral CDSs (HTLV-1 `gag-pro` and double-slippage `gag-pro-pol` on `AF033817.1`, raising `gdc-viruses` offered ORFs from 1,758 to 1,760).
  - **Source-defined, circular, fusion, retained-intron, edited, and unmapped RNAs (#66):** Add `GenomicSegment`, `RNAEdit`, `SourceRNA.from_retained_intron()`, `SourceRNA.from_segments()`, `SourceRNA.linearize()`, `SourceRNA.map_genomic_position()`, `SourceRNA.to_dict()` / `from_dict()`, explicit `mapping_status` (`mapped`/`ambiguous`/`unmapped`/`fusion`) failing loudly on invalid genomic queries, `TranscriptORF.coding_loci` for multi-contig fusions, and explicit stopless circular traversal (`stop_complete=False` -> `unbounded_circular=True`).
  - **IRES-supported extra ORFs and linked elements (#63):** Add `IRESRecord`, `IRESImportReport`, `import_ires_entries()`, `TranscriptORF.initiation_features` / `with_initiation_features()`, and `RNAFeature` evidence kinds (`endogenous_translation`, `annotated_cds_support`, `reporter_only`, `sequence_family_match`), assay/condition/publication/minimal-span metadata, `from_dict()`, and `overlaps(..., genome_build=...)` reference checking.
  - **Precursor & polyprotein processed products (#67):** Add `products_from_genbank()` for INSDC `mat_peptide`/`propeptide`/`sig_peptide`/`transit_peptide` across spliced and `-1` slippage CDSs, `TranscriptORF.products` / `with_products()` / `map_products()`, `ProteinProduct.coding_positions()` / `map_precursor_residue()` / `to_dict()` / `from_dict()`, and `products_from_uniprot(..., include_uncertain=True)`.

# 0.64.0

- Add build-only OpenProt 2.2 catalogues for human (`openprot-human`, optional, GRCh38 Ensembl 106, 113,055 records including mitochondrial `IP_306399` on `ENST00000361381.2` under NCBI table 2) and budding yeast (`openprot-yeast`, S288c R64-1-1 Ensembl 106, 3 records), plus `openprot_species_coverage()` explicitly recording present and absent species (#18).
- Support `transcript_suffix` and `bed_chr_prefix` in `orfdata.sources.openprot`, classify non-Ensembl mitochondrial rows as unresolved before checking declared translation tables, and disambiguate tandem-repeat multi-locus OpenProt accessions sharing a transcript with deterministic genomic coordinate suffixes (#18).
- Add `pfizer_atlas_coverage()` in `orfdata.sources.pfizer_rna` documenting the six-species Oziolor et al. coverage manifest, three identical GEO count mirrors, RDS ortholog-matrix audit, missing 44 human native libraries (re-verified Dec 2026), and unresolved RNA/protein specimen pairing (#7, #37).
- Add `copy_source_reconciliation()` in `orfdata.sources.copy` recording the primary-source audit of the four CoPY QconCAT standard-sequence mismatches and duplicate `YNL239W` `LabelFree` label against `qconcat.fasta`, PRIDE `PXD002694`, and Crossref (#13, #34).

# 0.63.10

- Support `datacache` 2.x (`datacache>=1.41.0,<3`) and update tab-completion lazy-import assertions (#244).

# 0.63.9

- Resolve dataset search references in one place (`DatasetRegistry.resolve_search_reference`), carry the selected asset ID through `fetch_dataset_reference`, translate selection errors to CLI `UsageError`, and remove unused `_download_options` (#240).
- Parse reference TSVs with `csv.reader` to reject over-wide or truncated rows before DataFrame construction while preserving quoted tabs and multiline cells (#241).
- Parse nullable `Int64` reference table columns directly via Python `int` without a lossy `float64` intermediate, preserving integers above `2**53` alongside missing cells (#242).

# 0.63.8

- Preserve IDs starting with `#` and quoted multiline fields when reading reference tables (#238).

# 0.63.7

- Synchronize `AGENTS.md` and `CLAUDE.md` (`@AGENTS.md` pointer) with OpenVax ecosystem standards (Python 3.11+, NumPy 2+, Pandas 3+, `datacache`/`mhcgnomes` reuse, pre-LLM code/testing conventions, living Technical Report and preprint snapshot policy).

# 0.63.6

- Use DataCache for metadata HTTP requests with the ORFdata User-Agent, bounded retries and offline handling.

# 0.63.5

- Add `ty` static type checking (`ty>=1.1,<2`, `pandas-stubs>=3,<4`) to
  `[project.optional-dependencies].dev`, `[tool.ty]` in `pyproject.toml`, and
  `./lint.sh` (`ty check --error-on-warning`), resolving all static type
  diagnostics across `orfdata` without suppression comments:
  - Annotate `Occurrence.start`/`end` as `Optional[int]`, tighten `open_viral_references()`
    and `download_viral_references()` return annotations to `DownloadedViralReferences`,
    and narrow optional archive streams, records, and targets before attribute access.
  - Replace heterogeneous dict-unpacking constructor calls with explicit keyword
    arguments and typed containers across `dataset.py`, `evidence.py`, `genomes.py`,
    `pairing.py`, `viral_installed.py`, and `sources/`.
  - Use `self.__dict__` lookups for dynamically attached private fields on
    `TranscriptORF` and `ExtraORFs`, and load the version-tagged `ahocorasick`
    extension via `importlib.import_module()` so type checking stays clean across
    Python 3.11–3.14.

# 0.63.4

- Fix `ORFRecord.bind()`, `ORFCatalog.for_transcript()`, `extra_orfs()`, and
  `ReferenceContext.validate_genome()` rejecting catalog records whose
  `reference_context.assembly_accession` is `None` (such as
  `ncorf-mammals-human`, `ncorf-mammals-mouse`, `openprot-mouse`, and
  `riborf-*`) when bound to PyEnsembl genomes that expose an explicit
  `assembly_accession` (e.g. `GCA_000001405.28`) on the exact same
  `genome_build` and annotation release (#230):
  - Add `orfdata.model.same_annotation()` alongside `same_assembly()` so
    strict binding requires matching assembly and annotation release while
    treating an omitted `assembly_accession` on one side as compatible with
    an explicit accession on the same build (still rejecting conflicting
    explicit accessions, differing annotation versions, or differing strains).
  - Use `same_annotation()` in `TranscriptORF.__init__()` and
    `orfdata.proteome.extra_orfs()` so same-release binding no longer falls
    back to cross-release placement (`elsewhere=True`).

# 0.63.3

- Decompose core monoliths and CLI dispatch tables cleanly without circular
  imports:
  - Extract acyclic core proteome data types into `orfdata._proteome_types`.
  - Deduplicate viral collection cache lookup in `orfdata/viral_panel.py`.
  - Flatten GenBank flat-file parsing in `orfdata/genbank.py` and prevent
    `VERSION` headers following `DEFINITION` from leaking into
    `Record.definition`.
  - Replace deep CLI dispatch ladders with clean handler tables across
    `orfdata/cli.py`, `orfdata/dataset_cli.py`, and `orfdata/download_cli.py`.
  - Narrow and log `pyensembl_cache_dirs()` fallback errors in
    `orfdata/source_store.py` and decompose `orfdata/build.py`.
  - Add missing class/init docstrings and update `notes/README.md`.

# 0.63.2

- Tighten documentation walls in `docs/proteome.md`, `docs/catalogs.md`,
  `docs/viral.md`, and `docs/downloads.md` into concise bullets and tables
  while preserving all headings, anchors, API symbols, provenance tables, and
  runnable examples.

# 0.63.1

- Restore self-contained stdlib FASTA parsing in `orfdata/fasta.py` and lower
  the `datacache` floor back to `datacache>=1.38.0,<2` (keeping bioinformatics
  FASTA parsing out of generic `datacache`).

# 0.63.0

- Deduplicate `orfdata/fasta.py` onto the shared `datacache.fasta` module
  (requiring `datacache>=1.39.0,<2`) while preserving ORFdata's public FASTA
  API and explicit `gzipped=False` defaults.

# 0.62.0

- Deduplicate `orfdata/cli_help.py` onto the shared `datacache.cli_help` module
  (requiring `datacache>=1.38.0,<2`) while preserving ORFdata's status
  classification and compact subcommand formatting.
- Enable `strict: true` in `mkdocs.yml`.

# 0.61.0

- Deduplicate the bundled human upstream-ORF catalogue (`uorf-evidence`) against
  `orf-evidence` (#201):
  - `load_uorf_catalog()`, `UORFCatalog`, `UORFRecord`, and `UORFPeptide` now
    return the 3,771 `uORF`/`uoORF` records as a filtered view over the single
    bundled `orf-evidence` catalogue while still accepting user-supplied legacy
    `isovar.uorf_evidence.v1` files.
  - Deleted `orfdata/data/uorf-evidence/` and removed it from package data,
    trimming ~672 KB from the wheel. `python -m orfdata.build` now builds the
    full `orf-evidence` catalogue by default.
- Recursively freeze nested metadata in `Proteome.layers` and
  `ProteinSequence.evidence_detail` (#145):
  - Nested dictionaries become `MappingProxyType` and nested lists become
    `tuple` on construction, deep-copied from caller inputs so neither external
    dict/list mutations nor attempted in-place edits on `proteome.layers` or
    `evidence_detail` can diverge from cached `proteome.identity`.
  - `save()`, `load()`, `summary()`, `merge()`, and composition helpers retain
    exact metadata and deterministic identities.
- Introduce a unified resource-kind protocol and registry (`orfdata.resource_kinds`:
  `ResourceKind`, `ResourceKindRegistry`, `RESOURCE_KINDS`,
  `registered_resource_kinds`, `get_resource_kind`, `register_resource_kind`,
  `resolve_source_paths`) covering every acquirable kind: `viral`, `inventory`,
  `catalog`, `dataset`, `reference`, `genome`, `chain`, and `records` (#161):
  - Eliminated per-kind `if/elif` dispatch in `downloads.py`,
    `data_resources.py`, `download_cli.py`, and `install.py`; `list`, `status`,
    `info`, `path`, `fetch`, and `setup` run generically over the registry.
- Consolidate all acquisition commands onto `orfdata data fetch` and unify
  `--source-path` grammar (#162, #163):
  - `data fetch` now accepts every kind-specific option (`--genome-fasta` for
    genomes; `--inventory-molecules`, `--no-annotation-fill`,
    `--alternate-annotations` for viral collections; `--source-path` for every
    acquirable kind including chains, search references, records, inventories,
    and published viral collections), validated per kind before any download.
  - Focused acquisition commands (`data catalog/dataset/reference/genome/chains/viral`,
    `catalogs download/build`, `datasets download/build/download-reference`,
    `genomes install`, `chains download`, `viral inventory download`) are thin
    compatibility aliases over `fetch_data`.
  - Unified `--source-path` accepts `ASSET=PATH` everywhere and a bare `PATH`
    whenever a resource declares a single asset.
  - Registered the published GDC viral inventory (`gdc-viruses-inventory`,
    kind `inventory`) as a standard `data list` / `data info` / `data fetch`
    resource (`inspect_viral_inventory`, `viral_inventory_path`).
  - Library error hints for missing or damaged genomes, chains, and catalogues
    now point to `orfdata data fetch NAME`.
- Add a content-addressed SHA-256 verified source store (`orfdata.source_store`:
  `SourceStore`, `source_store_dir`, `prune_source_store`) and resumable
  compressed single-file dataset downloads (#157, #156):
  - Catalogue builds, dataset builds, and `orfdata setup` reuse verified build
    inputs from `<orfdata-cache>/sources/<sha256>/` instead of discarding them
    or staging in a `TemporaryDirectory`, re-verifying SHA-256 before every hit
    (never trusting bytes by filename) and optionally seeding verified hits from
    local PyEnsembl caches.
  - `orfdata data prune --sources` (dry-run by default; `--yes` to delete)
    prunes cached build source files from `sources/`.
  - Compressed single-file datasets declared with `decompress: true` (all 11
    published SQLite `.gz` releases) now support resumable transfers when
    `--resume` / `resume=True` / `resume="auto"` is enabled: DataCache downloads
    the raw `.gz` with range resume, verifies the pinned compressed SHA-256 and
    size, and atomically decompresses and verifies `dataset.sqlite`.

# 0.60.0

- Move viral collections and derived viral selections off private
  `datacache.bundle_store` onto DataCache's public download/build split
  (`VersionedDatasetRegistry` for published artifacts, `datacache.materialize`
  and `datacache.inspect_materialization` for local builds and selections, and
  `datacache.cli.prune_root` for pruning) (#159, #173):
  - `orfdata` now has zero imports of `datacache.bundle_store`; viral stores
    participate in `orfdata data prune` automatically and share DataCache's
    locking, atomic publication, and takeover-refusal semantics across all
    bundle versions and selection schemas.
  - `ViralCollection` supports optional published `assets`, `download_size`,
    and `installed_size` metadata (`ViralCollection.published`,
    `viral_download_registry`, `inspect_viral_collection`, `viral_store_path`).
    `orfdata data fetch` downloads a pinned artifact when registered and builds
    locally otherwise; content-changing options (`--inventory-molecules`,
    `--no-annotation-fill`, `--alternate-annotations`) select the build route.
  - `orfdata.net.fetch` honours `Retry-After` headers (seconds or HTTP-date
    via `parse_retry_after`), respects `DATACACHE_OFFLINE` / `OPENVAX_OFFLINE`,
    and uses a generic `orfdata/<version>` `User-Agent`. `GenBankSource`
    supports `NCBI_API_KEY` (`ncbi_api_key`) with authenticated rate intervals.
- Show species, download/installed sizes, and default versions in `orfdata data
  list` and `orfdata data info` (#160):
  - `data list` now displays `SPECIES` and `SIZE` columns, lists default
    versions only unless `--all-versions` (`list_data(all_versions=True)`) is
    passed, abbreviates long viral hashes in human tables while preserving
    complete versions in `--json`, and keeps names intact without mid-token
    wrapping.
  - `data info` displays human-formatted `download size` and `installed size`
    for every kind where known (with exact integer bytes in `--json`), and the
    bundled catalogue title now identifies it as the human GENCODE catalogue.
- Unify local status and acquisition action vocabularies across `data`
  commands, catalogues, datasets, viral collections, and `setup` (#164):
  - Documented states (`RESOURCE_STATES`, `normalize_status`): `available`,
    `bundled`, `missing`, `damaged`, `inaccessible` (mapping DataCache's
    `invalid` and legacy `corrupt` to `damaged`, while preserving
    `datacache_status` in JSON).
  - Documented actions (`ACQUISITION_ACTIONS`, `acquisition_action`):
    `downloaded`, `built`, `repaired`, `replaced`, `already installed`,
    `skipped`, `failed`.
- Resolve deferred CLI and exit-status review findings (#173):
  - Raise `orfdata.TermsNotAccepted(ValueError)` from `download_chain` and
    `check_fetch`/`fetch_data`, mapped to exit status 2 by
    `ArgumentParser.fail`.
  - Validate paired `--reference` and `--asset` options in
    `validate_search_reference_options` so mismatched valid pairs exit 2.
  - Share registry JSON loading in `orfdata.registry.load_registry`.
  - Propagate `share_cache_root` and `share_option` (including hidden
    `--registry`) automatically to subcommands added before or after the call.
  - Consolidate `data list` truncation footers inside `cli_output.print_table`
    and enable automatic repair of damaged installs in focused `data catalog`
    and `data dataset` commands.

# 0.59.0

- Add shared subtle cyan terminal styling for CLI help, table headers, and
  status cells in `orfdata.cli_help` (`color_enabled`, `style_help`,
  `style_table_header`, `style_status`, `classify_status`, `HelpFormatter`,
  `HelpArgumentParser`) matching the OpenVax CLI theme (#195):
  - `orfdata.cli_parser.ArgumentParser` inherits from `HelpArgumentParser`,
    keeping `format_help()` plain text while styling printed help on color
    terminals (bold `usage:`, bold cyan section headings, cyan option flags)
    and passing `color=False` on Python 3.14+ for cross-version consistency.
  - `orfdata.cli_output.print_table` renders table headers in bold cyan and
    status cells in dim (absent/not-applicable) or yellow (warnings) on
    color-capable terminals while leaving normal values plain and preserving
    column alignment.
  - Styling activates only on TTYs when `NO_COLOR` is unset/empty and
    `TERM != "dumb"`.
- Add shell tab completion for `orfdata query --evidence` presets via
  `orfdata.command_parsers.evidence_completer` and expand completion and
  help-styling test coverage (#195).

# 0.58.0

- Consolidate shared version resolution, species/taxon filtering, published
  `VersionedDatasetRegistry` construction, and build-receipt inspection from
  `CatalogRegistry` and `DatasetRegistry` into `orfdata.registry`
  (`ReleaseRegistry`, `resolve_species_taxon`, `build_store_path`,
  `build_published_registry`, `inspect_build_receipt`) (#185).
- Add `FastaRecord` and `iter_fasta_records` in `orfdata.fasta` supporting
  paths, gzipped files, and text streams, and route all per-source FASTA
  readers (`refseq`, `ensembl`, `proteome.ProteinSet.from_fasta`, `build`,
  `search_reference`, and `sources/{copy,openprot,pfizer,riborf}`) through
  `orfdata.fasta` so strict header and ordering checks live in one place
  (#182).
- Emit a `DeprecationWarning` and standard-error notice (scheduled for removal
  in `1.0.0`) when invoking root-level options without the `query` subcommand,
  and hide the test-only `--registry` option from `catalogs --help`,
  `datasets --help`, and shell tab completion (#166).
- Clean up stale Biotite/dog-search dependency comments in `pyproject.toml` so
  packaging metadata accurately reflects the OpenVax stack baseline (#194).

# 0.56.0

- Harmonize `orfdata data` with `datacache>=1.34.0` (#217):
  - Add `orfdata data dirs [--json]` to show where ORFdata's cache lives, why
    it resolved there (`origin`/`detail`), offline status, and per-area disk
    usage without creating directories or touching the network.
  - Add `orfdata data prune [--keep N] [--yes] [--json]` to reclaim stale
    `datacache` bundle generations (dry-run by default; pass `--yes` to delete).
  - Add `--offline` to `orfdata data fetch` (and other install subcommands) to
    forbid remote downloads via `DATACACHE_OFFLINE=1` while still serving
    local caches.

# 0.54.0

- `proteome --json` and `lift --json` write the complete JSON summary to
  standard output, as `--json` does in every other command, instead of standard
  error (#165). `orfdata lift ... --json | jq` now receives it.
  - `proteome --json` requires `--output`, because the FASTA would otherwise
    share standard output; without it the command exits 2 and says what to add.
  - Both commands gain `--summary FILE`, which writes the same JSON document to
    a file and leaves the streams alone, so it works while FASTA is piped.
  - The human summary still goes to standard error.
  - Migration: scripts that read the JSON summary from standard error
    (`2> summary.json`) should pass `--summary summary.json` or read standard
    output. See "Migrating scripts from 0.52 or earlier" in the CLI guide.

# 0.52.0

- `t2t-chm13` annotates the rCRS mitochondrion (openvax/varcode#722). The
  T2T Consortium's `chm13v2.0_maskedY_rCRS` analysis set, which its README
  recommends for short-read variant calling, carries the rCRS (NC_012920.1) as
  chrM rather than CHM13's own mitochondrion, and Ensembl's rapid-release
  annotation has no mitochondrial genes. The rCRS is GRCh38's MT, so the
  genome now includes Ensembl GRCh38 release 115's 37 MT genes (13 protein
  coding) on a contig named `NC_012920.1`, so they can't be read as CHM13's own
  `MT`, which begins at what the rCRS numbers 577.
  - The three files (about 12 KB) are packaged in ORFdata, pinned by SHA-256 in
    `genomes.json` under the pin's new `mitochondria` entry, and rebuilt by
    `tools/build_rcrs_mitochondrion.py`. It checks Ensembl's MT DNA against
    NC_012920.1, every transcript's exons against its cDNA, and every CDS's
    table 2 translation against its protein. The tests repeat those checks
    against NCBI's NC_012920.1, offline.
  - `contig_aliases("chm13v2.0_maskedY_rCRS")` maps `chrM` to `NC_012920.1`.
    Files with CHM13's own mitochondrion keep `chrM` as `MT`, which stays
    unannotated.
  - PyEnsembl is told that `NC_012920.1` is mitochondrial, so its transcripts
    translate with table 2. `Proteome.build` of the genome gains the 13 MT
    proteins.
  - Installed files are reused, but the PyEnsembl index is rebuilt once, on
    the next load, from the downloaded GTF with the MT records appended (about
    1.1 GB). The previous index under `genomes/t2t-chm13/pyensembl/` can be
    deleted.

# 0.51.0

- Publish the names T2T-CHM13v2.0 goes by, so varcode and ORFdata accept the
  same ones (#204). `orfdata.reference_names()` (`orfdata genomes names`)
  lists each name with the pinned genome it opens and its file's
  mitochondrion: `hs1`, `GCA_009914755.4`, `GCF_009914755.1`, the T2T
  Consortium's `chm13v2.0`, `_maskedY`, `_noY` and `_maskedY_rCRS` (also
  spelled `_maskedY.rCRS`) analysis sets, and T2T-CHM13v1.1. The `_rCRS` set's
  chrM is the rCRS (`NC_012920.1`), not CHM13's own (`CP068254.1`), which
  begins at what the rCRS numbers 577; RefSeq's assembly has no
  mitochondrion. T2T-CHM13v1.0 and the v0.7 and v0.9 drafts are listed with
  no genome and say why: 23 of v1.0's 24 sequence lengths differ.
- `orfdata.contig_aliases(name)` (`orfdata genomes contigs NAME`) gives each
  of the assembly's 25 sequences under its annotation, UCSC, GenBank and
  RefSeq names, with its length, from NCBI's assembly report, leaving out the
  sequences that name's files lack or carry as another molecule.
- `load_genome`, `install_genome` and `orfdata genomes install` accept any of
  these names, so `load_genome("hs1")` opens `t2t-chm13`. Not being installed
  still raises `NotInstalledError`, which names `orfdata genomes install
  t2t-chm13` whichever name was given. A catalogue hint no longer reads bare
  `chm13`, which names every version, as T2T-CHM13v2.0.
- The pinned files and their cache path are unchanged, so an existing
  installation is reused.

# 0.50.0

- Under GRCh37, `chrM` (and `M`) is no longer compared as `MT` (#200). hg19's
  chrM is NC_001807 (16,571 bp), not the rCRS (16,569 bp) that Ensembl names
  MT, and its positions are offset from it (hg19 chrM:12995 is rCRS
  MT:12994). Catalogue queries and merges, ORF binding, the proteome and
  structure indexes, RNA feature overlap and chain files now keep the two
  apart, so a GRCh37 `chrM` record is no longer bound to Ensembl MT
  transcripts or merged with an MT record. Other builds' `chrM` is still `MT`.
  - Ensembl's GRCh37 chain files repeat the rCRS chain as `chrM` with its
    length, 16,569 bp; that copy is still read as `MT`.
  - No bundled catalogue is GRCh37, so released data is unchanged. A
    GRCh37 catalogue from GENCODE, which calls the rCRS `chrM`, should name it
    `MT`.
  - Matches varcode 11.8.0, which stopped renaming hg19's `chrM` to `MT`
    (openvax/varcode#707).

# 0.49.1

- Biotite is no longer installed with ORFdata: no module in the package imports
  it. Only the experimental dog ncORF search in `scripts/experimental` (which
  isn't installed) and its tests use it, so it moves to the `dev` extra, and
  that search's README says to install it (#194).
- Python 3.11–3.14 classifiers in the package metadata.
- `./develop.sh` installs a development checkout (`pip install -e '.[dev,docs]'`),
  as in the other OpenVax libraries. The `dev` extra's comment now names both
  of Biopython's uses: the test oracle for the dog search's alignments (#131)
  and translation in `tools/verify_riborf_native.py`.

# 0.49.0

- Tab completion for the `orfdata` command, through argcomplete, which is now a
  dependency: commands, subcommands, options and the values an option lists, for
  aliases too. Turn it on with `activate-global-python-argcomplete`, or
  `eval "$(register-python-argcomplete orfdata)"` (#195).
- A Tab press takes about 56 ms instead of about 490 ms, and `import orfdata`
  about 4 ms. `orfdata/__init__.py` imports each public name's submodule the
  first time the name is used (PEP 562), so importing the package no longer
  loads pandas, NumPy, PyArrow or DataCache. Every name in `__all__` still
  imports as before (`from orfdata import Proteome`, `orfdata.Proteome`), as do
  submodules (`orfdata.liftover`, `from orfdata import build`), and
  `orfdata.viral_subsets` is still the function. What differs: right after
  `import orfdata`, `sys.modules` and `dir(orfdata)` no longer list every
  submodule.
- Each command's parser is built in the new `orfdata.command_parsers`, which
  imports nothing heavy. The command modules, such as `orfdata.download_cli`,
  parse with it; they still import pandas and the data modules, but only when
  their command runs. Help, options, errors and exit statuses are unchanged.
  The private parser helpers of `orfdata.cli`, `download_cli` and `viral_cli`
  moved there as public, documented functions (`add_query_arguments`,
  `add_rule_arguments`, `evidence_name`, `catalog_names`, `add_discovery`,
  `add_force_timeout`, `add_viral_selection`).
- `orfdata.cli.Command` has a `parser` field, and `orfdata.cli.completion_parser`
  and `completion_words` build what argcomplete reads. `orfdata.cli.run` and
  `query` take `catalog_loader=None` for `load_catalog`, which they still use
  by default.
- `orfdata.cache` and `orfdata.viral_subsets` import DataCache, PyYAML and the
  GDC inventory where they are used.

# 0.48.7

- Ship `tests/data/viral_records/` in the source distribution. `MANIFEST.in`
  listed `tests/data/viral` but not the newer `viral_records` directory, so the
  sdist left out its seven `.gz` fixtures, and the CI step that tests the
  extracted sdist failed on `main` with 2 failures and 9 errors (#197). From the
  extracted sdist the suite now passes: 1350 passed, 18 skipped.

# 0.48.6

- Add the `records` data kind. `gdc-viruses-records` is the 227 GenBank and
  PaVE documents a `gdc-viruses` build requests, pinned by checksum in a GitHub
  data release, so `orfdata data list`, `info` and `fetch` show it beside the
  other data and `orfdata.source_records.read_records` reads it offline.
- `tests/test_full_collection.py` builds the whole collection from that archive
  and asserts its counts (201 references, 1,758 ORFs, eight source CDS left
  out). It runs with `pytest --real-data`, and `deploy.sh` runs it before every
  release, so a defect that only real records show cannot ship unseen.

# 0.48.5

- Test the viral binder on real source records: six GenBank records and the
  PaVE HPV16 document, run through the same download and install path as a
  collection. They pin the defects the synthetic suite missed (E6/E6*
  sanitizing to one token, the genus rule, HBV's origin wrap, HTLV-1 slippage,
  HPV63's mismatched start, ambiguous bases, EBV's splice across the terminal
  repeat). No library change.

# 0.48.4

- One table, `orfdata.cli.COMMAND_TABLE`, now lists each top-level command in
  the command guide and runs it. Before, `run` had a hand-written `if` chain
  that repeated the `COMMANDS` table (#166). `COMMAND_ALIASES` holds `download`
  and `downloads`. `COMMANDS` still maps each name to its guide line. The
  `setup` command and the guide's parser are public as `orfdata.cli.setup` and
  `orfdata.cli.command_guide`. Help, errors and exit statuses are unchanged.

# 0.48.3

- Add `orfdata.cache`, the one module for where ORFdata keeps what it downloads
  and builds: `get_data_dir`, `content_digest` (how stores are named),
  `pinned_registry` (a DataCache registry of one pinned release),
  `fetch_pinned_file`, `installed_path` and `DOWNLOAD_TIMEOUT`. Catalogues,
  datasets, search references, genomes, chains, proteome snapshots, viral
  collections and `setup`'s shared sources use it, instead of importing private
  helpers from `orfdata.datasets`. `orfdata.datasets.get_data_dir` and
  `orfdata.net.DOWNLOAD_TIMEOUT` still work.
- `orfdata.genomes.genome_registry` and `orfdata.liftover.chain_registry` are
  public and documented; they were private helpers that `data list`, `setup`
  and the genome and chain commands already shared.
- Every cache path is unchanged, so existing installations are reused. DataCache
  is imported directly rather than through a wrapper left from when it was an
  optional extra.

# 0.48.2

- Documentation only. The README follows the layout shared by the OpenVax
  libraries (Install, Quick start, Command line, Documentation, Development,
  License) and drops from 240 to 124 lines; its species table, viral notes and
  measurement-dataset table already had fuller versions in the docs, and the
  dataset table moves to the Measurements page, now with the canine
  mammary-stroma dataset. The docs navigation runs from the home page through
  the proteome and data guides to concepts, with the command-line guide last.
- Docs corrections: the downstream varcode example used a CMV contig that is
  not in the `cancer-causing` subset it selects, and now uses EBV; 69 of 1,758
  viral coding transcripts are partial, not 78 of 1,703; the viral collection
  holds 1,758 proteins, not 1,678; `viral_panel_coverage()` counts installed
  references as available, so after `orfdata setup` it reports 200 of 200;
  storage versions 1 to 6 are readable, not 1 to 4. The home page reports
  `summary()["protein_sources"]` like the README, and the viral, species and
  storage pages open by saying what they cover.

# 0.48.1

- Fix two HTLV-1 ORFs offered by 0.48.0 with coordinates that drifted. Their
  ribosomal slippage reads a base twice, but an ORF's genomic blocks merge it, so
  the blocks covered fewer bases than the coding sequence and no frameshift was
  recorded. A CDS whose blocks do not account for every coding base is now kept
  out of the ORF layer, with its `scope` saying so, until an ORF can record a
  reread base (#65). A frameshift that skips bases is unchanged and is recorded
  as a `subcodon_intron`. In the GDC collection 1,758 ORFs are offered.

# 0.48.0

- Installed viral collections offer far more of their CDSs as ORFs. The binder
  reads every source CDS one way instead of filtering first: a CDS that wraps the
  origin of a circular genome (HBV's polymerase), shares a base at a ribosomal
  frameshift, is partial at either end, or has a later first whole codon is
  offered when it translates exactly to its source protein, with the start and
  stop completeness the source establishes. In the GDC collection 1,760 ORFs are
  offered, up from 1,678, and six references have a CDS left out, not 64. Their
  `scope` says which.
- `SourceRNA` takes `contig_length` for a circular contig. A block must follow
  the strand's direction and may share one base with the previous one; only a
  circular contig lets a block continue from its last base to its first. This
  replaces the rule that exons ascend without touching. The bundled HPV16
  catalogue and installed collections now bind a CDS through one function,
  `source_cds.source_cds_orf`.

# 0.47.0

- Fix installed viral collections being ignored by 0.46.1 and misread by
  earlier releases. Seven HPV types name two proteins `E6` and `E6*`, and the
  files wrote both as `HPVnn-E6`, so the protein FASTA repeated an ID. Protein
  IDs are now counted as written and a colliding pair gets generated IDs. The
  reader refuses a repeated ID, so a collection installed by 0.46 and earlier
  (bundle schema 6) is not read again: reinstall it with `orfdata data fetch`.
- Installed viral references now carry a host and a group. `group` is the genus
  in the source GenBank record's lineage, and `host_taxon_ids` and `host_source`
  record the isolation host that record names, with the accession as the source.
  `viral_references(host="human")` and `group=...` select installed references.
  A record that names no host gives none; the collection's target species is
  never read as a host. The genome table gains `group` and `source_host`.

# 0.46.2

- GTF attribute values are made safe in one place. A `"` in a gene name or ORF
  source is written as `'` (GTF has no escape, and PyEnsembl's parser reads to
  the next quote), and a tab or newline as a space, so one value can no longer
  break its row. `gtf.parse_attributes` reads a column back the way
  `gtf.attributes` writes it.

# 0.46.1

- Read installed viral bundles through `fasta.read_fasta` and `gtf.read_exons`,
  the readers that pair with `write_fasta` and `transcript_lines`, in place of
  private parsers in `viral_installed`. They refuse a header without an
  identifier, a repeated identifier, sequence before the first header, and GTF
  exons that lack `exon_number`, repeat one, mix strands or have unreadable
  coordinates, with the file and line in the message.

# 0.46.0

- `viral_references()`, `viral_reference()`, `viral_reference_sequence()`,
  `viral_orfs()` and `viral_panel_coverage()` also answer for installed viral
  collections, so Isovar and anything else that asks for coding references by
  exact sequence sees every installed genome, not only HPV16. The lookup is local
  and read-only; `installed=False` restores the bundled catalogue alone, and
  `Proteome.build(viral=...)` and `orfdata viral coverage` keep ignoring what is
  installed. A collection offers a CDS as an ORF only when it translates exactly
  to its source protein: frameshifts and recoding (#65), a CDS wrapping a
  circular origin (#66) and NCBI tables ORFdata cannot yet translate stay in the
  transcriptome layer, and a reference's `scope` says how many were left out.
  Coverage reports `source_cds_installed` or `installed_without_cds` per row.
- `viral_reference_context(files)` declares the species, assembly and annotation
  of the genome `viral_genome(files)` opens, which has none of its own, so
  consumers that check a host reference against the analysis (vaxrank's
  `reference_context`) can accept it.

# 0.45.0

- Add `orfdata.cli.query(argv, prog, catalog_loader=...)`, the `query` command on
  its own, so another tool can offer ORF queries as one of its commands. Help,
  errors and examples name that tool's command. With a catalogue loader other
  than `load_catalog`, `--species` is not offered, and passing it is an
  unrecognized-argument error (exit 2) instead of a separate usage check.
  `run(..., catalog_loader=...)` still accepts every command; the query
  examples in `orfdata query --help` keep their wording.

# 0.44.0

- Show a command guide for bare `orfdata` and command groups; add `help COMMAND`
  and an explicit `query` subcommand with discoverable examples.
- Default to concise human summaries and bounded, wrapped tables across every
  command. Preserve native measurement units, reference scopes and pairing basis.
- Require explicit machine output: `--json` for complete JSON documents and
  dataset `--format jsonl` for the former streaming representation. Explicit
  FASTA/TSV/GTF formats and Python return values keep their shape. Human `--limit` settings
  never truncate exports. Proteome/lift summaries remain on stderr.
- Run every CLI leaf in human and JSON modes against tiny offline fixtures in CI,
  with exhaustive help, error and output-contract checks. See the
  [CLI migration guide](https://openvax.github.io/orfdata/cli/#migrating-scripts-from-042-or-043).
- `orfdata data fetch` repairs an installation whose files fail verification,
  reporting `acquired: repaired`, as `setup` already did; `--force` still
  replaces valid files. An unreadable installation is reported, not replaced,
  unless `--force` is given, in both `fetch` and `setup`, which now share one
  policy; a multi-name fetch checks this for every name before downloading (#152).
- `orfdata data status` lists damaged and unreadable installations, each with its
  exact `data fetch` command, instead of hiding them. Scripts that read
  `status --json` as "usable only" should filter on `installed` or use
  `data list --installed`. `list_data(local=True)` selects the same rows. An
  unreadable viral collection is `inaccessible`, not `corrupt`. Fetch commands
  in listings carry `--cache-root` when one is given (#151).
- `orfdata data list` and `status` share their 25-row preview among resource
  kinds, so datasets, genomes, search references and viral collections appear
  next to catalogues and chains, and report what each kind left out (#153).
- `orfdata data fetch` summaries name the resource, its version and what the
  command did (`downloaded`, `built`, `already installed`) for every kind,
  including viral collections (#154).
- Replace a viral collection or derived selection without ever removing its
  files first. A refresh is built beside the installed copy, switched in with
  one rename under DataCache's store lock, and concurrent installs take turns.
  Replaced copies stay for running programs, as DataCache keeps its own, until
  the new `prune_viral_references()` removes them; it skips, and reports, any
  store it can't validate. A selection is rebuilt after its collection is
  refreshed, so its recorded source is always the copy it was built from. A
  forced install repairs a store that lost its marker; an interrupted install's
  working files are swept by the next one. Collections installed by 0.43 or
  earlier, including ones linked into place, still open (#158).
- Exit with a status scripts can branch on: 1 when a command fails (network,
  checksums, damaged data or files, unknown names), 2 for a command line the
  parser or the command's own checks reject, and 3 when a resource the command
  needs isn't installed. Those checks run before anything is read; a few option
  values are checked only by library code and exit 1. Only command-line
  mistakes point to `--help`. Up to 0.43 nearly every failure exited 2; a partial
  `setup` exited 1 (#155).
- Raise `orfdata.NotInstalledError`, also a `FileNotFoundError` and a
  `ValueError`, for catalogues, datasets, search references, genomes, chains,
  viral collections and PyEnsembl annotations that aren't installed; opening one
  now names the command that installs it, with its kind, version and cache root,
  instead of only its cache path.
- Report unexpected internal errors with their traceback instead of as a
  one-line user error. A malformed catalogue file is reported by name. An
  unknown dataset `--reference` or `--asset` lists the choices, and a restricted
  chain without `--accept-terms` is a usage error in every command.
- `--cache-root` works before or after the subcommand in every command group;
  previously each group accepted only one placement and rejected the other.
  `viral coverage`, `contexts` and `subsets` read packaged data only and say so
  if given one.
- Every command that downloads takes `--timeout` with the same 60-second
  default and meaning; `--timeout none` waits indefinitely. `genomes install`,
  `chains download`, `data genome` and `data chains` had no timeout, and
  `datasets download`/`build` had none by default, so a stalled connection
  waited forever. One default, `orfdata.net.DOWNLOAD_TIMEOUT`, serves the CLI,
  `fetch_data`, `install_species`, the viral inventory and the viral collection
  functions, which move from 120 to 60 seconds; registry, genome and chain
  calls in Python still take their timeout in `download_options`. Timeouts must
  be positive and finite, or none (#163).
- `orfdata data fetch --resume` and `orfdata setup --resume` (`resume=True` in
  `fetch_data` and `install_species`) continue interrupted downloads of
  published catalogues, genome and chain files, search references, archive
  parts and build sources from the bytes already received. It is off by
  default because resumable transfers keep their partial downloads and
  staging after a failure, and archive installs keep every part until the
  dataset is published. The eleven compressed single-file datasets can't
  resume; see "Interrupted downloads" in the download guide (part of #156).

# 0.43.1

- Use matching Ensembl chromosome DNA in the CHM13 installation example and
  explain the consortium FASTA's different contig names (#149).

# 0.43.0

- Resolve pinned annotations' taxonomy and genetic codes from their declared species,
  including T2T-CHM13. Preserve explicitly saved reference metadata on replay.
- Add explicit chromosome FASTA installation/loading through PyEnsembl to the
  pinned-genome Python API and `orfdata genomes install --genome-fasta`. Loading
  remains offline, and annotation-only installations remain supported (#146).
- Require PyEnsembl 2.32.3 for native DNA and saved genetic-code metadata.

# 0.42.4

- Reconstruct mouse RibORF source ORFs from pinned GENCODE M25 RNA and exon
  paths before placing them on Ensembl 107. Require exact full RNA, CDS and
  protein preservation; retain changed or ambiguous native records explicitly.
- Publish the verified 24.9 MB generation-3 catalogue through the common data
  commands; rebuilding from 198 MB of source references remains available.
- Keep native reference/evidence identity through typed `ReferenceMapping`
  provenance on placed ORF records, including JSON and TSV replay. Generation 3
  replaces unvalidated mouse generations 1/2 for new builds.

# 0.42.3

- Import canine mammary-stroma RNA, protein-group and peptide measurements from
  GSE135183/PXD023023 through the common data commands and dataset API. Preserve
  14 shared specimens, 28 paired compartments and two missing protein mates,
  native units, controls, group ambiguity and source-bound incomplete references.
- Add explicit `same_specimen` pairing for separate preparations without asserting
  identical aliquots or adjacent sections. Preserve MS zero/NaN missingness and
  measured RNA zeros; do not infer gene/protein equivalence or ncORF translation.

# 0.42.2

- Publish the existing 16,484-record mouse ncORF catalogue of Chang et al.
  as a checksum-pinned download. `orfdata data fetch ncorf-mammals-mouse`
  downloads the 2.22 MB artifact; explicit source builds remain available.
  Source/reference provenance, aggregate Ribo-seq evidence and the unresolved
  source row are unchanged.

# 0.42.1

- Include the actual carrier RNA's contig and strand in every `TranscriptORF`
  export, including annotated CDSs and `at` placements without a catalogue
  model. Preserve unknown source-RNA locus values as `null` (#135).
- Keep older v1 snapshots readable while requiring any supplied carrier locus
  fields to match during replay. Preserve the original source model separately
  when its ORF is placed on another transcript.

# 0.42.0

- Add `orfdata data info/fetch/path` for resources named in `data list`;
  `downloads` and `download` address the same command group. Fetch automatically
  chooses a published artifact or a build from pinned sources, supports multiple
  explicit names, and checks all names and restricted terms before acquiring.
- Add matching `data_info()`, `fetch_data()` and `data_path()` Python functions.
  Preserve version selection, cache roots, checksums, existing generations and
  explicit downloads. Bundled catalogues now expose their installed file path.
- Document verified processed canine paired-study sources and the outstanding
  dog Ribo-seq/ncORF evidence gap. No new experimental dataset or inferred
  sample pairing is silently added to the registry.

# 0.41.0

- Include PyEnsembl, spreadsheet readers, Parquet exports and sequence matching
  in normal installations. Remove the redundant `pyensembl`, `build-data`,
  `columnar`, `data` and `viral` extras and their obsolete runtime install
  branches. Reference and measurement downloads remain explicit and pinned.
- Use Biotite for the experimental dog search's BLOSUM62 local alignments,
  preserving scores, affine gaps, free local overhangs and optimal-alignment
  tie order. Refuse incomplete tie enumeration. Biopython remains a development
  dependency for independent comparisons; evidence states are unchanged.
- Retain `canine-extraction` only for APSW's vendor-database VFS. Published
  dataset queries and normalized-source rebuilds work with a normal install.
  Python 3.11 uses compatible Biotite 1.6; Python 3.12+ supports Biotite 2.

# 0.40.0

- Add bounded, resumable FTPS extraction and lossless normalization of Pfizer
  canine peptide, PSM, protein-group and acquisition evidence. Preserve source
  identity checks, cumulative transfer accounting and explicit resource limits
  across interrupted runs (#23).
- Add native evidence queries, reported memberships, separate searched-FASTA
  candidates and links to the existing same-study protein summary. Preserve
  confidence/modification definitions, decoys, missingness, ambiguity and
  tissue-pool/run/channel provenance. A compact quantitative driver retains
  native numeric vectors and exposes their cells through the measurement API.
- Expose reported assignments and sequence-compatible candidates through the
  common `mappings()` API and protein-group memberships through `relations()`.
  Preserve all candidates when filtering by a destination; incomplete source
  assignments remain explicitly `unresolved`. Source-specific details stay in
  the lower-level adapter.
- Support pinned split tar.gz source components and dataset artifacts through
  DataCache >=1.29.3, with verified logical-file installation, offline inspection
  and reuse, and preservation of existing cached generations on failed refresh.
- Publish the complete canine consumer dataset: 70,280,798 selected source rows
  across 42 tables, 953,980 target peptide sequences and 1,171,840 compatible
  placements. Full-source acceptance verifies the native facts, common queries
  and frozen independent candidate digest. Download 6.90 GB; installed size
  24.71 GB. The bounded build reserves 34.4 GB rather than 103.1 GB of free space.

# 0.39.1

- Allow `ScopedTarget.from_orf` to identify annotated and source-defined
  transcript ORFs without requiring a catalogue record (#61).
- Link measured source regions to candidate or partial ORFs with an explicit
  `region_orf_context` relation. Retain region measurements, mapping evidence
  and candidate ambiguity; the relation does not establish ORF translation,
  transfer abundance or authorize ORF-specific ratios (#64).

# 0.39.0

- Keep bounded source ORFs on their full parent RNA with explicit frame, separate
  unknown/incomplete start and stop boundaries, and leading/trailing partial
  codons retained in coding coordinates. Protein sequences contain translated
  complete codons only; no missing sequence is padded (#64).
- Expose coding origin/phase, coding genomic positions and reference identity
  directly on TranscriptORF. Coordinate queries retain unavailable residues for
  partial codons and unknown frames. Catalogue provenance remains optional for
  annotated CDSs and source-defined placements (#61).
- Add checked TranscriptORF reconstruction against a supplied or archived RNA,
  preserving source evidence, reference context and exact sequences. Replay
  source-defined translation to reject inconsistent phases or proteins.
- Pin native RPL18 and KAZN partial-CDS source rows and verify both strands,
  non-AUG starts, exact boundaries and annotation/source snapshot round trips.

# 0.38.2

- Accept explicit source-transcript genetic-code declarations in OpenProt
  import manifests. Mitochondrial rows without a declaration still fail;
  unsupported codes and declarations naming absent transcripts are rejected.
  Verify the pinned human IP_306399 row under table 2 while preserving its
  coordinates and aggregate evidence counts (#57). Whole human/yeast catalogue
  publication remains separate from this qualified import path (#18).

# 0.38.1

- Accept native ORF IDs reused by distinct sources in directly constructed
  catalogues. Qualify colliding catalogue IDs automatically while preserving
  each original record and its evidence in `members`. Reject duplicate IDs
  within one source and raise on ambiguous bare or combined-string lookups.
- Add explicit `source=` selection to `ORFCatalog.get()` and
  `ExtraORFs.for_orf()`. Preserve colliding occurrences through binding,
  proteome construction and offline round trips (#71).

# 0.38.0

- Add an experimental, resumable Sage pipeline for re-searching the 132
  available Canine PeptideAtlas mzML runs against Ensembl 110 dog proteins and
  candidate ncORFs. It verifies remote Deflate64 members, preserves per-run
  receipts, applies class-specific target-decoy FDR and conservative sequence
  filters, and exports candidate peptide and ORF tables without treating them
  as released ORFdata evidence. One real PXD052932 run now covers the complete
  fetch, Sage, parquet, aggregation and restart path.
- Score ties receive one q-value for the complete tie; Ensembl selenocysteine
  and other non-BLOSUM62 residues are normalized explicitly for homology; and
  an incomplete batch exits nonzero. Regression tests cover all three cases.

# 0.37.0

- RibORF catalogue release 2 preserves every short source ORF that passes the
  same transcript, sequence, start and stop checks as longer records. It adds
  11,902 mouse, 11,679 human, 5,732 zebrafish, 1,186 C. elegans and 241 yeast
  ORFs shorter than five residues; failed rows remain individually traceable.
  Release 1 remains reproducible and addressable by version.
- ORF length is now an explicit consumer policy. `ORFCatalog.query()`,
  `extra_orfs()`, `with_extra_orfs()`, `with_nc_orfs()`, `Proteome.build()` and
  `ReferenceTranscriptome.proteome()` accept `min_protein_length`; both query
  and proteome CLIs expose `--min-protein-length`. Proteome layers and cache
  identities record the threshold and the number filtered, while source
  catalogues stay lossless.

# 0.36.0

- Public names now say what their values are. `ProteinSequence` is one protein
  sequence with provenance, `ProteinSet` is a named set of protein sequences
  from any source, and `list_data()` returns `DataStatus` values for bundled,
  downloadable and buildable data. Fetcher and viral-cache implementation
  classes are no longer exported from the package root. A `Proteome` exposes
  `.proteins`, `from_proteins()` and `with_proteins()`; producer links target a
  `protein` or `record`, so the public API no longer calls proteins “entries.”
  Downloaded and selected viral files share the `ViralReferenceFiles` return
  type and the literal verbs `open_viral_references()` and
  `select_viral_references()` replace “bundle” and “index” in the public API.
- `ProteinSet` is not virus-specific. `with_protein_set()` adds an explicitly
  selected donor, transgene or other component while retaining its source
  taxon, exact reference, checksum, role and sourced target assertion.
  `with_viral()` accepts the same type plus a sourced host association; curated
  `ViralReference` objects continue to provide that association themselves.
- Producer identity no longer includes the wrapper that exported it. Direct
  and wrapped imports of the same source protein or evidence record merge once
  and retain every path in `exporters`; distinct samples and conflicting
  biological content remain distinct or fail. Supplied proteins may keep an
  unknown source taxon, which remains `None` in snapshots and `unknown` in
  FASTA and requires `compatibility="allow_unknown"` before admission to a
  known host. FASTA headers now include producer version, provider, export
  paths, exact reference, source checksum and explicit true/false/unknown
  boundary states with injection-safe escaping. Exact-sequence deduplication
  writes a neutral group header and keeps every contributing protein in the
  FASTA index instead of borrowing one producer's metadata.
- Viral collection selection is one API everywhere. `viral_collection()` now
  accepts a collection object, name, alias, panel name, or a species with one
  registered collection; the download/open functions derive the target species
  from it instead of defaulting independently to human. `viral_collections()`
  can filter by species or source without reading or downloading data. A
  collection's `source()` and `source_summary()` both default to its declared primary
  source, and an undeclared source is an error rather than an empty answer.
- The checked-TSV descriptor, expected-sequence check and fetched-genome value
  are internal implementation types rather than package-root API. Users work
  with collections, ORF catalogues, quantitative datasets and proteomes; file
  layout and verification do not add another public vocabulary.
- Reference tables are pandas data frames. `viral_panel_coverage()` and
  `viral_contexts()` return a `DataFrame` instead of a tuple of dataclasses,
  and `collection.source_summary(source)` returns one keyed by entry abbreviation, so
  an inventory or a source summary can be filtered, joined and aggregated with pandas
  rather than through bespoke selectors. The packaged table's own header lines
  travel on `frame.attrs`. `ViralPanelEntry`, `LedgerEntry` and `ViralContext`
  are gone: a row of a frame is a row of a frame. A source summary's required
  sequence is checked internally, and the per-row helpers are plain functions —
  `published(row)`, `same_molecule(row, sequence)` and
  `verify_record(row, record)`. Source-summary construction also returns a frame. pandas 3 is a new
  runtime dependency. On-disk formats and checksums are unchanged: the
  packaged tables round-trip byte for byte through the new reader and writer.
- One way to carry checked metadata, whatever its source or species.
  Every TSV ORFdata ships — a collection's inventory and one source summary
  per source — is read through the same internal `CheckedTSV`: a tab-separated file with a named
  schema and pinned SHA-256, read and written in one place
  (`orfdata.reference_table`) instead of once per file. A collection declares
  the tables it reads rather than naming resources and checksums in module
  constants, so a second panel, species or source is a registry entry and not
  another loader.
- One source-summary format for every source. The existing on-disk
  `orfdata.reference_ledger.v2` schema records,
  per entry and per source, the identifier that source resolved it to, the
  molecule's length, MD5 and SHA-256, how many coding features it annotates,
  its NCBI taxon and its own description. The GenBank side of the GDC
  collection, which used to be a separate summary table in its own format, is
  now `gdc-grch38-d1-vd1-genbank.tsv`, and the alternate source summary is
  `gdc-grch38-d1-vd1-pave.tsv`; `collection.source_summary(source)` reads either.
  `tools/build_reference_ledger.py --source NAME` builds any of them from one
  pass over the inventory, replacing the alternate-only builder.
- Check every downloaded record against the pinned summary for its source, not only
  the alternate ones. A primary record whose length, checksums or coding
  feature count no longer match what the packaged summary pins now fails the
  download loudly instead of being written. The record's source and identifier
  must match the summary too, and an expected sequence must occur in the summary for the
  source it names; identical bytes from the wrong source cannot satisfy either
  check. The GenBank summary's checksum is also the collection's cache identity,
  so a re-checked source invalidates caches by itself.
- Tell a source that does not publish a record from one that cannot be read.
  `SourceUnavailable` is raised for a refusal the server states, so a source summary
  records `unavailable` and `inconsistent` from what happened rather than from
  matching an error message.
- Read a GenBank record's `DEFINITION` and its `source` feature's taxon, so a
  fetched genome carries its own title and NCBI taxon and no second lookup is
  needed to describe it. The parsed document remains a `GenBankRecord`; the
  fetchers share the same internal genome value.
- Read an IUPAC ambiguity codon as the residue it determines. A codon carrying
  an ambiguity code translates to a residue whenever every base it stands for
  gives the same one — `ATY` is isoleucine either way — and only to `X` when
  they genuinely differ, which is how sequence databases publish them. This
  corrects the two source-summary rows previously recorded as `inconsistent`:
  HPV171 and HPV172 each carry exactly one `Y` in their published genome, in
  an `ATY` and a `TGY` codon that cannot change the protein, so PaVE's
  coordinates do reproduce its published proteins after all. The alternate
  source is now `published` for 187 of the 189 papillomavirus rows, the other
  two being types it does not publish at all.
- Record how each coding sequence begins. `transcripts.tsv` carries
  `start_codon`, the three bases read first, and `initiation`, one of `atg`,
  `alternative` (another initiation codon of the same genetic code),
  `declared` (the source names the initiator with `transl_except`),
  `non_canonical`, `partial` or `unknown`; `viral_reference_summary()` counts
  them and names the non-canonical ones. Across the GDC collection that is
  `atg` 1,686, `partial` 66, `alternative` 3, `non_canonical` 2 and
  `declared` 1 — the last CMV's `UL30A`, an `ACG` start with
  `/transl_except=(pos:complement(38131..38133),aa:Met)` and ribosome-profiling
  evidence, which ORFdata previously dropped. The two non-canonical ones are
  HPV63 and HPV65, whose submitters note that the protein conflicts with the
  conceptual translation. The residue a start yields stays in the proteome,
  where the source publishes it.
- Record translational recoding the source claims. A valueless GenBank
  qualifier is no longer discarded, so `ribosomal_slippage` reaches a new
  `recoding` column and the summary's `recoded_transcripts`. Two transcripts
  carry it: HTLV-1's `gag-pro` and `gag-pro-pol`, written as joins that read
  the slippage base twice. Their sequences and proteins are correct and
  varcode reads them per product, but a variant at the reused base is reported
  as an exon loss, because a GTF exon is a genomic interval and effect
  predictors assume exons do not overlap.
- Survey how completely a collection is annotated. `viral_annotation_survey()`
  and `orfdata viral completeness` report, per genome, its coding transcripts,
  how many are complete, how many carry no gene name, how many are spliced,
  and — where a collection names an alternate source publishing the identical
  molecule — how many more coding features that source publishes, read from
  the packaged source summary without a network request. No gene list is built in, so
  the survey is true of any collection, species and source.
- `--alternate-annotations` (`prefer_alternate_annotation=True`) takes the
  alternate source's coding features wherever it publishes the identical
  molecule and annotates at least as much of it, in place of each submission's
  own. The genome FASTA is byte-identical either way: this changes only how
  the same bases are read. Over the GDC collection it is the difference
  between 1,758 and 1,993 coding transcripts, between 40 and 194 genomes with
  a spliced model, between 49 and 3 with a transcript whose reading frame does
  not close, and between 216 and 14 papillomavirus coding features with no
  gene name at all — at the cost of replacing each submission's naming with
  one source's. The remaining gaps are the two papillomavirus types PaVE does
  not publish, and the herpes, hepatitis, retrovirus and polyomavirus rows,
  which have no alternate source. The default still changes nothing it does
  not have to.

- Add the cached GDC `GRCh38.d1.vd1` source-reference collection, named
  `gdc-viruses`, as three layers that are named the same way everywhere:
  `genome` (200 viral genomic DNA records, the molecules a DNA reference such
  as GRCh38.d1.vd1 carries as extra contigs), `transcriptome` (one spliced
  coding transcript per source CDS feature, with `annotation.gtf` placing it on
  the genome) and `proteome` (the source translation of each transcript).
  `open_viral_references(download_if_missing=True, species="human")` acquires
  it; `bundle.layers`, `bundle.layer("transcriptome")` and
  `viral_reference_summary()` describe it, and `orfdata viral summary`
  prints that summary. Each cached GenBank record is stored exactly as NCBI
  sent it, so `SHA256SUMS` attests to the source record itself.
- The GTF, transcript FASTA and protein FASTA of a collection share
  identifiers, so `viral_genome(bundle_or_index)` opens it as a PyEnsembl
  genome and varcode, isovar, topiary and vaxrank can give a variant on a viral
  contig a coding consequence, including under a non-standard genetic code the
  source record declares (`transl_table`). A frameshifted CDS, or one the
  source marks as running past the record, carries no start or stop codon rows;
  `transcripts.tsv` records that as `annotation_complete` and `partial`
  (`5_prime`, `3_prime` or `both`), which covers 69 of the 1,758 transcripts:
  EBV's repeat-region genes, HIV-1's `pol`, which is translated as a Gag-Pol
  frameshift fusion, and the E4 and E5 ORFs of papillomavirus rows still on
  their inventory accession, which carry no start codon of their own because
  they are expressed from spliced transcripts.
- Carry the molecule the reference a collection follows was actually built
  from. A reference inventory can name an entry at two sources whose sequences
  differ, and GDC's decoy FASTA carries the PaVE reference rather than the
  GenBank accession beside it: PaVE's `HPV16REF` reproduces the GDC HPV16 DNA
  MD5 this repository already pinned (`f2463721818c29998ef5ab917e6df74a`)
  exactly, while `K02718.1` is a different sequence two bases shorter with the
  sparser 1985 annotation. 24 of the 189 papillomavirus rows differ this way,
  among them HPV16, HPV18, HPV56 and HPV59 — four IARC Group 1 agents — and
  the inventory's own `PaVE Notes` column marks 18 of them `Revised`.
  HPV16 now carries 7,906 bases and ten complete coding transcripts, including
  the spliced E1^E4, E8^E2 and E6\* and an 83-residue E5, where the GenBank
  accession gave eight with E4 and E5 5'-partial and no spliced models.
- Sources are a named, published thing rather than a special case. The internal
  source registry knows `genbank` and `pave` today, and each fetch returns the
  molecule, its coding features and the source's own document. A collection stores every document
  under `records/`, named for the entry, the source and the identifier, so
  `SHA256SUMS` attests to whichever source served it, and `genome_source` and
  `annotation_source` say where each genome and transcript came from.
- Collections are a registry rather than constants. `viral_collections()` and
  `viral_collection(name)` describe what a collection is for — its target
  species and taxon, inventory, contexts, primary source and alternate — and
  every entry point takes a collection name, so a second species or source set
  is a registry entry rather than a code path. `install_species` reads the
  collections a species has from the same registry.
- Source summaries are general: the internal reader handles a packaged,
  checksummed record of what each entry looks like at any collection source
  source, with states `published`, `unavailable` and `inconsistent` — the last
  for an alternate whose own annotation does not reproduce its published
  proteins, which no longer applies to any of the 189 rows. A fetched alternate is verified
  against the pinned length and both checksums before anything is written.
  `--inventory-molecules` keeps each row on the accession its inventory names
  first, and `--no-annotation-fill` keeps strictly to each entry's own record;
  either way the choice, and any source that could not be had, is recorded and
  reported by `orfdata viral summary`.
- Fill the annotation gap in three GDC rows whose GenBank submissions carry no
  CDS feature at all — HPV2, HPV8 and HPV51, the last an IARC Group 1 agent in
  the `cancer-causing` subset — from the Papillomavirus Episteme reference the
  GDC inventory already names for every papillomavirus row. PaVE publishes the
  identical sequence for all three, so the 26 transcripts and proteins it adds
  (including spliced E1^E4 and E8^E2 models) need no coordinate transfer. The
  fill applies only where the source record annotates nothing, only on an exact
  sequence match, and only when a feature's coordinates reproduce the protein
  PaVE publishes for it; `annotation_source` records it on every transcript and
  genome, and `--no-annotation-fill` (`fill_annotation_gaps=False`) keeps
  strictly to the source records. The fill adds to those records rather than
  standing in for them, so a PaVE that is unreachable or no longer publishing
  the same sequence leaves one genome without transcripts, with its reason
  reported, instead of discarding a download of 200 source records.
- Read GenBank flat files with `orfdata.genbank` instead of Biopython, adding
  no dependency in its place: the subset NCBI EFetch emits is small, and the
  parsers available either lose what the file says — biotite keeps a feature's
  locations in a `frozenset`, so the order of a spliced CDS is gone — or are
  too little used to put under a published package. The reader keeps a
  location's structure and its `<`/`>` partial markers, and is checked against
  an independent parser (`gb-io`, a development dependency) on all 200 records
  and 1,678 CDS features with no difference. Where the two disagree, ORFdata
  keeps the more faithful reading: `gb-io` reads `order(...)` as a join and
  cannot parse the `complement(order(>104408,...))` on an EBV gene at all. Translation uses ORFdata's own genetic codes, so nothing
  silently falls back to the standard code. Viral support now needs nothing
  beyond the base install; only the data is downloaded.
- Join a CDS that a circular genome's origin splits into two partial halves.
  HBV's polymerase is written as `2307..>3215` and `<1..1623` in `X04615.1`,
  and reads as one 2,532-base gene of 843 amino acids. The halves are joined
  only when the result proves it — whole codons, a start codon, a terminal
  stop, no stop in between, and the two published translations meeting end to
  end — and the joined transcript records `genbank:origin_join` as its
  `annotation_source` and keeps both halves' own descriptions, which name the
  ranges `(AA 1-303)` and `(AA 304-843)` of the one protein. A CDS whose record
  describes its product only in a note, as HBV's does, now keeps that note as
  its product rather than nothing.
- `Proteome.write_annotation(directory)` and `orfdata proteome --annotation
  DIRECTORY` write the same three files for noncanonical ORFs, and
  `orfdata --format gtf` writes the ORF models alone. The ncORF GTF writes no
  `gene` rows, so it can be concatenated with the assembly's own annotation.
  See the new [Downstream tools](https://openvax.github.io/orfdata/downstream/)
  page.
- `orfdata download` provides one discovery, status and acquisition hierarchy
  for viral collections, catalogues, datasets, native search references, pinned
  genomes and chain files; the existing resource-specific commands remain
  available. An unknown kind, species or context is an error rather than an
  empty listing.
- `select_viral_references()` creates reusable union or intersection selections
  for nonexclusive contexts and named subsets without giving an
  accession/version a context-specific identity. It rebuilds a damaged index
  from the local bundle instead of failing, and excluding a context without
  naming one now starts from every context.
- The package YAML registry exposes three named selectors:
  `cancer-integrated-driver` (15 references), `cancer-causing` (20 IARC Group 1
  references) and `cancer-associated` (37 IARC Group 1, 2A and 2B references).
  Every abbreviation is checked against the GDC inventory when the registry
  loads, so a misspelled one is an error instead of a silently smaller subset,
  and the listed count is what the subset resolves to. Being outside one tier
  does not classify a reference as non-carcinogenic.
- `orfdata setup --species human` installs the default viral collection;
  `--collections none` (or `collections="none"`) sets up catalogues and chains
  alone, and a collection whose optional dependency is missing is reported as
  skipped rather than failing the setup. DataCache, PyYAML and gb-io are base
  dependencies, so a regular install can download viral references.
- `human` is an analysis target; source-host taxon IDs remain empty when the
  supplied source inventory does not establish them. The published context is
  the 200-reference GDC cancer-transcriptome screen (also selectable as
  `cancer`), and contexts are nonexclusive metadata that never determine cache
  identity.

- Resolve PyEnsembl 2.31 reference strains using `species_taxon_id`, while
  preserving registered organism identities (including domestic dog), explicit
  strain checks and compatibility with earlier PyEnsembl releases.

- Replace the proteome constructor's separate ncORF and catalogue arguments with
  `nc_orf_sources`: a string or list of dataset names/evidence presets, a composed
  evidence rule, or loaded `ORFCatalog` objects. Empty selections add no ncORFs;
  lists take the union. `"all"` and evidence presets search every compatible
  registered dataset, including optional ones. Missing resources fail with
  installation instructions instead of silently omitting datasets.
- `ReferenceTranscriptome.proteome`, `Proteome.build`, and `with_nc_orfs` share
  this selection. `nc_orfs`, `catalog`, `catalogs` and legacy constructor
  selectors are removed. Use `nc_orf_sources=catalog` for loaded data. The
  lower-level `with_extra_orfs(evidence, catalog=...)` API remains available.
- The proteome CLI uses `--nc-orf-sources` for presets, dataset names and local
  files; repeat it or use comma-separated strings. Separate catalogue and
  evidence flags are removed from this command.

# 0.35.0

Proteomes can now select reference CDS proteins, transcript-bound ncORFs and
host-associated viral proteins in one build. `ReferenceTranscriptome` separates
the transcript models from the protein sources. `proteome()` defaults to
reference CDS proteins, with `isoforms="all"` or `"longest"` to select every
isoform or one protein per gene. ncORFs are opt-in: `nc_orfs="ms"`, `"ribosome"`,
`"all"` or an evidence rule selects them; `nc_orfs=True` means `"ms"`.
`proteome(reference_cds=False, nc_orfs="all")` builds an ncORF-only proteome
through the same API. FASTA headers and summaries expose `protein_source`,
while the existing `kind` labels remain compatible with saved snapshots.
`Proteome.build` and the CLI use the same reference-only default; the CLI adds
`--isoforms longest` and `--nc-orfs NAME`. The older selectors remain supported
on `Proteome.build`, and `with_extra_orfs` is an alias for `with_nc_orfs`.
Supplied sample-derived
host sequences can be added with `DerivedProtein`, preserving parent accessions,
sample and change IDs without treating them as reference translations. Snapshot
schema v2 also reads earlier v1 snapshots.

DLA ligand release 2026-10-16.2 marks iRT spike-in spectra that the first
release missed.

- **iRT reads.** `kaabinejadian-dog-dla-ligands` now defaults to release
  2026-10-16.2 (importer `kaabinejadian-dla-v2`), which marks 10,629 rows as
  `irt_standard`, up from 2,242, and names the rule in `irt_rule`:
  - `irt_sequence`: a kit peptide or fragment, with I and L equal;
  - `kit_only`: PEAKS attributes the row only to the kit;
  - `irt_precursor`: a de novo, homology or kit-less database-search read at
    an iRT precursor;
  - `de_novo_irt`: a de novo sequence matched to the kit, or sharing 6
    residues with a kit peptide.
- **Who's affected.** Half of all de novo rows were iRT reads. The
  database-search ligand lists barely change: 12,948 dog ligands across all
  databases (was 12,949); the UniProt and cell-line counts are unchanged.
  Marked rows' mappings are `unmapped`.
- **First release.** Release 2026-10-16.1 stays available and rebuilds
  byte-identically.
- **Missing runs.** The dataset docs now explain which runs behind 1,695
  rows' best spectra are missing from the PRIDE deposit, and why.

# 0.34.1

- Require Python 3.11 or later and test through Python 3.14.

# 0.34.0

- Viral reference queries now return immutable `ViralReference` objects with
  `.dna` and `.orfs` properties. Use `viral_reference(id)` to select an exact
  sequence by stable ID; browsing by host, group and type still returns every
  matching reference. The properties load on access, so discovery does not
  construct ORFs or copy DNA into every result.
- This replaces the dictionary rows returned by `viral_references()` in
  0.33.0. The existing `viral_reference_sequence(id)` and
  `viral_orfs(reference_dna, ...)` functions remain available; alignment
  annotation still checks actual reference DNA. `ref.to_dict()` preserves
  the old JSON metadata shape for persisted coverage reports.

# 0.33.0

- Discover the bundled viral coding references by documented host, convenience
  group and virus type, while keeping viral taxonomy and host taxa separate.
  HPV16's human association comes from PaVE; the type's ICTV species and
  source URLs remain in each reference record. An unlisted host is not an
  exhaustive host-range conclusion.
- Include both checksum-verified HPV16 reference sequences offline. Call
  `viral_reference_sequence(id)` or `viral_orfs(reference_id=id)` without
  obtaining genome DNA first. The existing `viral_orfs(reference_dna, ...)`
  continues to verify actual alignment-reference sequence identity.

# 0.32.0

Dog peptide data: MHC class I ligands and the Canine PeptideAtlas.

- **`kaabinejadian-dog-dla-ligands`.** Every peptide row of PRIDE PXD074485's
  PEAKS tables (Kaabinejadian et al., iScience 2026; CC0): DLA class I ligands
  from four dog tumours (osteosarcoma, two anal sac adenocarcinomas, oral
  melanoma), each searched against four dog protein databases, and from three
  human HCT 116 lines expressing one DLA-88 allele each. Samples keep breed and
  DLA typing; rows keep PEAKS area, intensity, spectrum count, modified form and
  identification type (database search, de novo or homology). iRT standards
  are flagged in every search, and de novo sequences aren't mapped to the
  proteins PEAKS lists. Published as a data release;
  `orfdata datasets download kaabinejadian-dog-dla-ligands`.
- **`peptideatlas-dog-peptides`.** The Canine PeptideAtlas 2024-01 build
  (Kusebauch et al., Sci Data 2026): PSM counts for 149,546 peptides in 18
  samples, each peptide's protein locations with ROS_Cfam_1.0 coordinates, and
  17,795 protein calls, 17,110 of them mapped to Ensembl 110 proteins by
  identical sequence.
  PeptideAtlas states no licence, so this release is built locally from the
  original download (`orfdata datasets build peptideatlas-dog-peptides`) and
  never redistributed.
- **Build-only datasets.** A dataset release with no published artifact
  (`"assets": {}`) is built from its pinned sources. `DatasetRegistry.download`
  explains how to build it, `open` and `inspect` use the local build, and
  `DatasetRegistry.published(name)` tells the two apart.
- **Storage version 5.** Target mappings no longer repeat their reference for
  every candidate; the DLA dataset is a third smaller. Older files remain
  readable.
- Neither dataset searched for noncanonical ORFs, so dog still has no ncORF
  catalogue; the catalogue guide lists what was checked.

# 0.31.0

- Experimental pinned RefSeq proteome inputs (#102).

# 0.30.0

Ribo-seq ORF catalogues for zebrafish, C. elegans and yeast, and two optional
human ones.

- **Zebrafish, C. elegans and yeast.** Yang et al.'s RibORF 2.0 ORFs
  (Nat Commun 2024) for each species: `riborf-zebrafish` (9,759 ORFs on
  GRCz11, Ensembl 115), `riborf-worm` (2,849 on WBcel235, Ensembl 105) and
  `riborf-yeast` (1,128 on R64-1-1). `orfdata setup --species zebrafish` (or
  `worm`, `yeast`) builds them from their sources' files. `zebrafish`, `worm`
  and `c_elegans` are known species names.
  - Yeast ORFs are placed from their genomic spans, because the source's yeast
    transcripts carry UTRs that Ensembl's lack. A record names an Ensembl
    transcript only when it carries the ORF; only those 171 place on a
    PyEnsembl genome, and the rest stay queryable in the catalogue.
- **Human, optional.** `ncorf-mammals-human` (Chang et al., 11,621 ORFs) and
  `riborf-human` (Yang et al., 51,174) are used only when asked for:
  `load_catalog(species="human", catalogs="all")`, `extra_orfs(genome, evidence,
  catalogs="all")`, `Proteome.build(..., catalogs="all")` or `--catalogs all`.
  Human's default stays the bundled GENCODE catalogue, so loading it stays
  offline and fast, and its selections are unchanged. Install them with
  `orfdata setup --species human --catalogs all`.
- **Choosing catalogues.** `catalogs=` takes `None` (the species' default set),
  `"all"` or catalogue names (`"bundled"` for the bundled one), in
  `load_catalog`, `extra_orfs`, `Proteome.build`, `Proteome.with_extra_orfs`
  and `install_species`. A registry entry marked `"optional": true` is used
  only when named or with `"all"`; `catalog_status()` reports `optional`.
- **Dog.** No dog catalogue: no public dog Ribo-seq exists, and every dog MS
  dataset searched canonical proteins only. The catalogue guide lists what
  was checked.
- The RibORF importer keeps C. elegans transcript names with dots whole, and
  lists ORFs over ambiguous bases as unresolved. The mouse catalogue it builds
  is byte-identical to 0.28.0's.
- "No ORF catalogue covers" errors list the catalogues by species.

# 0.29.0

`viral_references()` lists the bundled, sequence-qualified viral coding
references. `viral_orfs(reference_dna, contig=...)` returns existing
`SourceRNA`/`TranscriptORF` models offline for the nine RefSeq NC_001526.4
HPV16 CDSs, including the two joined coding paths. Native and exact GDC
circular-rotation placements retain separate sequence identities and source
pins. These are CDS fragments, not complete transcript models or direct
translation evidence. Other viruses and strains remain explicit coverage gaps.

Biopython is needed only in the build-data/dev extras to rebuild and verify
the pinned source annotation, not to load the released catalogue.

# 0.28.0

Mouse gets two Ribo-seq ORF catalogues, merged with OpenProt's, and human gets
T2T-CHM13.

**Upgrading:** mouse ORFs now come from three catalogues, merged, and all three
must be installed. Run `orfdata setup --species mouse --accept-terms` (with
`orfdata[data,build-data]`; about 130 MB of sources). With only
`openprot-mouse` installed, as 0.27.1 left it, mouse proteomes raise and name
what is missing. The default `"ms"` evidence still selects OpenProt's 2,976
MS-supported ORFs.

## Evidence names

- The MS evidence kinds have species-neutral names: `"proteomics"` (peptides
  from digested cellular proteins; was `"shotgun"`) and `"immunopeptidomics"`
  (peptides eluted from MHC molecules; was `"mhc"`, and `"hla"` for human).
  - `MS(mhc=True)` counts only immunopeptidomics peptides and `MS(mhc=False)`
    only proteomics peptides; `MS()` counts every MS peptide, including those
    whose source doesn't say which. `methods=` still names kinds directly.
  - The old names still work as evidence names and in `MS(methods=...)`, with
    a `DeprecationWarning`. Catalogues, evidence summaries and saved rules that
    use them load with the new names, so the bundled human catalogue is
    unchanged. Catalogues saved by 0.28.0 use the new names, which 0.27.1
    can't read.
  - Proteome FASTA headers say `evidence=ribosome,immunopeptidomics`, not
    `ribosome,mhc`. Saved proteome snapshots keep the labels they were written
    with.
- `evidence="all"` selects every catalogue ORF, like `None`.
- `"riboseq"` is another name for `"ribosome"`.
- A list, tuple or set of names selects ORFs with any of them:
  `["proteomics", "immunopeptidomics"]` is
  `MS(mhc=False) | MS(mhc=True)`.

## Mouse

- Ribo-seq ORFs of Chang et al. (eLife 2025): `ncorf-mammals-mouse`, 16,484
  ncORFs called by at least two of PRICE, RiboCode and Ribo-TISH in at least
  two libraries, on Ensembl 107 GRCm39, built from the authors' pinned files,
  Table S3 and Ensembl 107's GTF.
  - Coding paths come from each ORF's transcript coordinates, because the
    source BED garbles multi-exon blocks.
  - All 16,484 bind exactly on Ensembl 107, and 16,470 place on Ensembl 115.
  - Near-cognate starts read as methionine and are declared on each record.
  - Library and caller counts are aggregate Ribo-seq summaries.
- RibORF ORFs of Yang et al. (Nat Commun 2024): `riborf-mouse`, 40,089 ORFs of
  at least 5 residues that RibORF 2.0 found translated in 224 mouse Ribo-seq
  samples.
  - The source gives mm10 transcript coordinates and no proteins, so each ORF
    is placed on the same Ensembl 107 GRCm39 transcript and translated there,
    without a restricted mm10 chain.
  - 12,222 shorter ORFs (a bare start-stop, for one) are left out. 1,817 rows
    on transcripts that changed, have no sequence or are gone are listed as
    unresolved.
  - 39,983 place on Ensembl 115.
  - IDs start `riborf_`. The source's ouORF, odORF and noncoding types take
    Chang et al.'s names: uoORF, doORF and lncORF.
- `load_catalog` merges every registered catalogue for a species and assembly,
  rather than refusing to choose between two.
  - The merge follows the registry's integer `priority`, so a new catalogue
    never renames existing ORFs.
  - Mouse merges into 48,805 ORFs. `RiboSeq()` adds 46,094 to the Ensembl 115
    proteome, and `RiboSeq() & MS()` adds 371.
  - A catalogue from a source already used on the same assembly raises, naming
    both catalogues. An ORF that two merged catalogues failed to lift is
    reported once.
- In merged catalogues, a biotype query matches any source's label, as gene
  and transcript queries do. TSV export has a `start_codon` column.
- `orfdata setup --species S` (`install_species`) installs everything a
  species needs in one step: every catalogue release any reachable assembly
  uses, and the chain files.
  - It repairs damaged installs.
  - It downloads a source several catalogues share once.
  - A download that stalls for `--timeout` seconds is retried, then fails.
  - It reports each item. If any failed, it exits 1, and `install_species`
    raises `InstallError`, after installing the rest.

## T2T-CHM13

- `orfdata genomes install t2t-chm13` installs Ensembl's rapid-release CHM13
  annotation (2022_07), which needs `orfdata[pyensembl]`. It is pinned by URL,
  size and SHA-256, and `load_genome("t2t-chm13")` opens it offline as a
  PyEnsembl genome.
- The T2T Consortium's public-domain GRCh38↔CHM13 chains are pinned, so the
  bundled catalogue lifts to CHM13 automatically: 7,208 ORFs lift and 6,767
  place.
- `Proteome.build(load_genome("t2t-chm13"))` gives 104,957 annotated proteins
  plus 2,039 MS-supported ORFs, and `orfdata proteome --genome t2t-chm13` does
  the same.
- `pinned_genomes`, `install_genome`, `load_genome` and `orfdata genomes
  list|install` handle annotations that `EnsemblRelease` doesn't cover.
  - The index belongs to the pinned files, and `--force` rebuilds a damaged
    one.
  - The genome keeps its species and assembly accession when pickled. Its
    paths are absolute, so it works from any directory.

## Other changes

- Varcode no longer fails on extra ORFs for a lifted genome.
  `ExtraORFs.excluded` holds only records of its catalogue, and ORFs a lift
  left out move to `ExtraORFs.unlifted`. Proteomes still list them, counted as
  `unlifted`.
- An ORF whose coding path is on a transcript that encodes another protein is
  excluded with that reason and transcript, not "Transcript absent". When its
  start codon reads differently there, the reason says so.
- `merge_catalogs` reads each catalogue's metadata once rather than per
  record, so merging the mouse catalogues takes seconds, not minutes.
- `load_catalog` reuses a lifted or merged result within a process, handing
  each caller its own copy.
- Install hints name the `--cache-root` they were given.

# 0.27.1

- `orfdata.reference.species_name_for_taxon(taxon_id)` resolves a known NCBI
  species taxonomy ID to its canonical name offline, without an annotation
  (#83, #84).

# 0.27.0

- Catalogues on other assemblies are lifted automatically. `load_catalog`,
  `extra_orfs(genome)` and `Proteome.build(genome)` now work on every human
  and mouse assembly PyEnsembl knows, once the chains are downloaded:
  - Human GRCh37 places 6,857 ORFs and NCBI36 4,195.
  - Mouse GRCm38 places 2,856 and NCBIM37 1,620, the latter in two hops
    through GRCm38.
  - Each catalogue contributes one release; one per assembly is used, and
    catalogues from several assemblies are merged.
  - Missing catalogues or chains raise an error with the command that
    installs them. Nothing is downloaded while loading.
- `orfdata chains download` with no assemblies downloads every pinned chain
  (`download_chains()` returns what it downloaded and skipped). UCSC's
  restricted ones are skipped without `--accept-terms`; `chains list` shows
  what is downloaded.
- Explicit catalogues on another assembly are lifted too, in `extra_orfs` and
  `Proteome.build`. Missing catalogues and chains are reported together,
  under the registry's or `--cache-root`'s root. Catalogues on assemblies no
  chain reaches are ignored, a source already used from a nearer assembly
  counts once, and `hg38`/`mm39`/`GRCh38.p14` and other species' assemblies
  get errors that say what to use. `catalog_status` follows exactly what
  `load_catalog` uses.
- Ensembl's GRCh38↔NCBI36 and GRCm38↔NCBIM37 chains are pinned.
- `chain_routes`, `lift_to` and multi-hop `orfdata lift`.
- `catalog_status()` reports the assemblies each catalogue reaches, and
  whether their chains are downloaded.

# 0.26.0

- Mouse noncanonical ORFs from OpenProt 2.2 (#18, #55):
  `orfdata catalogs build openprot-mouse` builds 2,976 GRCm39 records from
  OpenProt's pinned TSV, BED and FASTA downloads. That's every protein with at
  least two unique MS peptides on an Ensembl 106 transcript. orfdata does not
  redistribute OpenProt's files.
  - `load_catalog(species="mouse")`, `extra_orfs` and `Proteome.build` then use
    it. Mouse Ensembl 115 gains 2,854 ORFs; 2,864 bind exactly on Ensembl 106.
  - RefSeq rows are listed as unresolved.
  - MS and translation-event scores are aggregate summaries.
  - Every row is checked against the verified coordinate offset.
- A registry release with no published artifact is built locally from its
  pinned sources. `load_catalog`, `CatalogRegistry.open`/`inspect` and
  `orfdata catalogs query` open such a build. A missing or damaged
  installation gives the build or download command, `--force` included.
  Without `orfdata[data]` the error says to install it, instead of raising
  ImportError.
- A source accession split across several coding paths (`IP_1@ENSMUST…`)
  answers to its bare ID, which names all of its records; an ID that names
  several records always raises rather than picking one.
- A placement on the source transcript is never repeated, and a lifted ORF is
  on its source transcript under the version its new assembly gives it.
- `catalog_status()` and `orfdata catalogs status` list every catalogue,
  bundled included, with species, assembly, record count, installation and
  which is selected (#70).
- `extra_orfs` places a record pinned to another release of the assembly by
  path and protein on its own transcript too, so exclusions give the real
  reason (for example "sequence unavailable") instead of the release
  mismatch. On another version of that transcript, `source_binding` says
  "ORF transcript version mismatch".
- Tests run with a private `ORFDATA_CACHE`.

# 0.25.0

- `orfdata lift --to BUILD` lifts the bundled catalogue, a species'
  catalogue or a local `--catalog FILE`, writing the result and a summary of
  what did not lift (#72). `orfdata chains list` and `orfdata chains download
  FROM TO` manage four pinned chain files: Ensembl's GRCh37/GRCh38 pair and
  UCSC's GRCm38/GRCm39 pair, which need `--accept-terms` for UCSC's
  non-commercial licence. In Python, `pinned_chains()`, `download_chain()` and
  `load_chain()`. A chain is checked against its pinned size and SHA-256 and
  never downloaded implicitly; `--source-path` installs a local copy the same
  way.
- `ChainFile` checks a pinned file's direction and species, so the wrong
  file can't silently relabel a catalogue; `orfdata lift` also refuses a lift
  to the catalogue's own assembly.
- `ORFCatalog.save(path)` writes JSON or gzipped JSON deterministically. TSV
  exports of merged or lifted catalogues include `members_json`,
  `liftover_json` and `lifted_from_json` instead of failing.
- The `orfdata` query command takes `--min-ribo-seq-studies`,
  `--min-ms-peptides`, `--ms-methods` and `--either`, like `orfdata proteome`
  (#73). `orfdata catalogs query` takes them too. `--genome-build` alone picks
  the catalogue for that assembly.

# 0.24.0

- `Proteome.build(genome, evidence, catalog=, viral=, cache=True)` builds the
  usual proteome in one call and keeps it in the OpenVax DataCache root, keyed
  by reference, evidence rule, catalogue and viral identities, snapshot schema
  and orfdata version; an identical later build loads the verified snapshot
  (#74). The key also covers the pyensembl version and, for a custom genome,
  its local annotation files' sizes and SHA-256. `orfdata proteome --cache
  [--cache-root DIR]` does the same. `cache_root` is also where registered
  catalogues are looked for, and builds killed partway leave no files behind
  for more than a day. A species without a catalogue says to pass
  `extra_orfs=False` for annotated proteins only.
- Snapshots save deterministically, with no gzip timestamp, and faster: about
  8 s instead of 15 s for human Ensembl 115 with MS-supported ORFs. A cache
  hit loads in about 7 s; a first cached build takes about 30 s.

# 0.23.0

- Lift catalogues between assemblies of one species with `ChainFile` and
  `lift_catalog` (#72). Records lift only when every coding block lies in one
  ungapped alignment block on one contig and strand, preferring the
  same-named chromosome over fix patches; the rest are listed with the
  reason. Lifted records keep their original in `lifted_from`, the chain's
  identity in `liftover`, and any strain pin. 7,247 of the 7,264 bundled ORFs
  lift to GRCh37 and 6,857 place on Ensembl 75; all that lift back return to
  their GRCh38 coordinates. `contig_names=` renames RefSeq-named targets, and
  UCSC scaffold names read as Ensembl's. ORFs that don't lift are reported
  among `extra_orfs` and proteome exclusions under the rule that selects them.
  A lifted record can lead a merge. When only another assembly has a
  catalogue, `load_catalog`'s error says which to lift.
- `extra_orfs` places records pinned to another annotation release of the
  same species, strain and assembly, by their exact coding path and protein.
  It also tries the transcript the source names when strict binding fails,
  for example on another version of it; strict `record.bind` still requires
  the pinned reference.

# 0.22.0

- `merge_catalogs` and `catalog=[...]` combine ORF catalogues for one species
  and assembly (#71, #72). Records from different catalogues with the same
  spliced coding path, protein, genetic code and declared start are one ORF:
  it keeps the first catalogue's ID, every source's record in `members`, and
  the union of their evidence. The others' IDs appear as `source:id` in
  `equivalent_ids` on placements and proteome entries and in FASTA headers.
  `ORFCatalog.get` and `ExtraORFs.for_orf` accept any source's ID; an ID two
  sources use for different ORFs is qualified, and the bare ID raises. Merges
  require one strain, record ORFs that share a path but differ in protein or
  code as conflicts, and can be repeated. Merged catalogues round-trip through
  JSON. `orfdata proteome` and `orfdata` queries take repeated `--catalog`
  files, and queries find records by any source's ID. A study two
  catalogues label differently counts once when their PMIDs agree. Queries
  and placements match any source's transcript and gene. A redundant
  declared ATG start doesn't split an ORF, and records join an ORF on their
  own transcript first.
- `ORFCatalog.source` gives the release label that proteome layers record.

# 0.21.0

- Set Ribo-seq and MS stringency separately with evidence rules (#73):
  `RiboSeq(min_studies=2)` and `MS(min_peptides=2, unique=True, methods=...)`,
  combined with `&` (both) or `|` (either). `with_extra_orfs`, `extra_orfs`,
  `ORFCatalog.query` and `has_evidence` accept them. Method names such as
  `"ms"` and `"hla"` are the simplest rules and select exactly as before.
  Peptides count once, including I/L variants, and nested peptides count as
  one: the count is the largest set of supporting peptides none of which lies
  inside another, so stricter rules always select subsets. A source's
  aggregate count stands for one observation. Rules have one canonical form
  (`RiboSeq() & MS() == MS() & RiboSeq()`), and `EvidenceRule.from_dict` reads
  stored ones back. Aggregate-only MS support is labelled `ms` in proteome
  entries. Proteome
  layers store the rule as data, replacing the separate `filters` field, so
  snapshot identities change from 0.20.0; `ExtraORFs.evidence` holds the rule.
- `orfdata proteome` takes `--min-ribo-seq-studies`, `--min-ms-peptides`,
  `--ms-methods` and `--either`.

# 0.20.0

- Describe ORFs by RNA coordinates with `TranscriptORF.at`: declared non-AUG
  starts, fragments without a known start, recoded stop codons such as
  readthrough and selenocysteine, and ORFs across circular-RNA junctions on a
  `SourceRNA` (#64, #65, #66). Catalogue models can declare `start_codon`.
- Annotated CDSs report `start_codon`, `stop_codon`, decoded internal stop
  codons and sub-codon introns, such as programmed frameshifts. Ensembl omits
  start-codon rows for GUG, ACG and AUU starts, so a CDS that begins after its
  RNA's first base now counts as started whatever its codon. One at the first
  base without a row is still reported incomplete, because PyEnsembl does not
  keep the `cds_start_NF` tag that would tell the two apart (20 human Ensembl
  115 transcripts, such as GNAS `ENST00000306120`).
- `cds_relation` relates any ORF to its transcript's annotated CDS (upstream,
  internal, N-terminal extension and so on), alongside the source's category.
  For a CDS that begins with a partial codon, the frame is read back from its
  stop codon; protein residues count from Ensembl's leading `X`.
- `ProteinProduct` and `products_from_uniprot` map precursor products such as
  POMC's hormones to codons and genomic positions (#67).
- `RNAFeature` and `rfam_ires` locate reported IRES elements from the bundled
  Rfam 15.1 human cellular seeds (CC0) on transcripts (#63).
- An examples page covers bicistronic RNAs, ORF categories, non-AUG starts,
  recoding, frameshifts, ERV proteins, circular RNAs, precursors and IRESs.
- `load_catalog(species=..., genome_build=...)` picks a species' ORF catalogue:
  the bundled one, or else one downloaded through `CatalogRegistry`. It defaults
  to human, as PyEnsembl does, never downloads, and opens each registered
  catalogue's default release unless the assembly needs another. `extra_orfs`
  and `with_extra_orfs` use it, so a mouse or dog catalogue added to the packaged
  registry and downloaded needs no `catalog=`. A species without a catalogue
  gets an error naming those that exist. The ORF query CLI takes `--species`.

# 0.19.0

- Build layered reference proteomes from a PyEnsembl genome: annotated proteins,
  evidence-selected noncanonical ORFs and host-restricted viral proteins. Every
  entry lists each transcript encoding it; layers record role, source,
  selection and catalogue identity; source-binding history and exclusions are
  kept. Checksummed snapshots reload offline (#68). Adds `orfdata proteome`.
- `TranscriptORF` (formerly `ReferenceORF`, still available) represents annotated
  CDSs and catalogue ORFs on a transcript, with Python-slice `start`/`end`
  coordinates and source transcript/gene identity. `extra_orfs(genome)` places
  each ORF on every transcript carrying its exact coding path, with
  reference-checked transcript and gene lookups and a genomic `overlapping()`
  query; `annotated_orfs()` finds annotated CDSs carried by a transcript, such as
  a bicistronic RNA's upstream protein (#61, #62). A CDS without a marked
  start or stop is placed on another transcript only where that RNA continues
  identically beyond it. `orf.initiation_context` reads start flanks from the
  transcript each placement is on. Transcript IDs that contain dots, such as
  C. elegans `Y74C9A.3.1`, are compared whole.
- Bind ORFs under declared NCBI tables 2 and 3 (vertebrate and yeast
  mitochondrial codes), and normalize contig names as PyEnsembl does.
- Include aggregate evidence in generic TSV exports (#58).
- Publish documentation with MkDocs on GitHub Pages.

# 0.18.0

- Manage optional ORF catalogues through explicit, checksum-verified discovery,
  download, source-build and offline query APIs backed by OpenVax DataCache.
- Retain the existing ORFCatalog/PyEnsembl model with declared source/reference
  contexts and independent accepted/unresolved coverage.

# 0.17.0

- Preserve source-scoped aggregate ORF evidence counts alongside resolved peptide
  and ribosome observations, with explicit resolution filters and shared identity.
- Keep counts distinct from abundance, peptide uniqueness, spectrum review and
  evidence for modified variant/RNA products.

# 0.16.0

- Import native yeast rich/starvation RNA and ribosome-footprint region counts,
  with source-reported read densities, normalization inputs and sample metadata.
- Preserve historical source-window identity and unknown genomic coordinates;
  do not infer complete ORFs or unqualified cross-assay aliquot matches.

# 0.15.0

- Select paired observations by scoped left/right targets and native per-side
  quantity, status, unit and scale filters in Python and the CLI.
- Filter relationships and assay observations in SQLite before reconstructing
  unrelated records, retaining pairing strength, missing mates and attribution.

# 0.14.0

- Support source-defined region targets for RNA/Ribo measurements over UTRs,
  introns and quantification windows, through the existing scoped query API.
- Preserve the distinction between a measured region and a complete translated
  ORF; retain explicit mapping, reference and comparison requirements.

# 0.13.0

- Import the six native Wang healthy-human-tissue abundance series with historical
  Ensembl 83 references, adjacent-specimen pairing and source calibration.
- Preserve censored copy estimates, native numeric text and protein-group
  ambiguity; keep gene-level comparisons distinct from individual ORF abundance.
- Read complete pinned Ensembl peptide FASTAs, including gzip sources, exact
  versioned identifiers, alternate-reference entries and native stop characters.
  Header taxonomy remains unknown when absent; explicit source species is retained.

# 0.12.0

- Reopen and inspect local source builds offline through `open_build` and
  `inspect_build`, preserving source provenance and validating build identity.
- Add explicit `--built` selection to CLI queries, pairing views and inspection;
  published artifacts remain the default, with no download or fallback on reads.

# 0.11.0

- Import native Pfizer/Oziolor dog and mouse RNA gene counts, with measured zeros,
  sample/run metadata and exact Ensembl 110 gene/reference validation.
- Keep mouse biological strains separate from the reference genome, retain
  differing source tissue labels, and leave unresolved RNA/protein pairing explicit.
- Deduplicate three equivalent GEO count deposits; do not relabel nonhuman
  ortholog matrices as human measurements. Missing human counts remain tracked in #37.

# 0.10.0

- Expose complete pinned Pfizer human/mouse/dog search FASTAs through explicit
  reference downloads and offline Python/CLI queries, independently of abundance.
- Preserve all native sequences and headers, source terms and scoped identities,
  including search entries without reported protein-group representatives.
- Distinguish search membership from detection and unresolved group assignment;
  keep quantitative artifact hashes and historical cache identities unchanged.

# 0.9.0

- Select exact native `unit`, `scale` and `log_base` in measurement queries,
  mapped views, CLI queries and Parquet exports, including storage v1-v4.
- Preserve unfiltered behavior, values, zeros, missingness and source-row lineage.
  An unavailable series returns no observations; no conversion or fallback occurs.

# 0.8.0

- Compact new quantitative datasets with integer reference/target/assay keys
  and lossless reconstruction of repeated measurement fields (storage v4).
  Python/CLI records and scoped identities remain unchanged.
- Keep published storage v1/v2/v3 readable; validate against databases created
  by the corresponding released versions, including censoring and input lineage.
- Populate index statistics so narrow target queries use the target index.
- On a real 100,000-row RNA slice, reduce installed size from 121.6 to 38.6 MB
  and preserve every observation field. Existing data artifacts are unchanged.

# 0.7.0

- Import CoPY yeast SRM protein/peptide quantities, distinct label-free estimates,
  aggregate RNA and four RNA libraries through the same species-scoped dataset API.
- Preserve upper bounds, missingness, quality status, standards, uncertainty and
  calibration. RNA copies/cell retain their 60,000-mRNA assumption and input lineage.
- Add explicit cohort RNA/protein comparisons; individual replicate pairing,
  grouped-protein attribution and unspecified historical references stay unresolved.
- Register a checksum-verified 69,125-observation data release and source rebuild,
  using stable versioned PMC objects instead of a regenerated ZIP (#33).
- Retain four standard-sequence mismatches and duplicate label-free rows with
  visible provenance; further source reconciliation is tracked in #34.

# 0.6.0

- Import the complete public Pfizer/Oziolor human, mouse and dog protein-group
  summary tables through one species-scoped API, retaining native iBAQ/rIBAQ,
  measured zeros, source missingness and unresolved group representatives.
- Preserve source sample identities, TMT channels, pools, normalization and
  pinned search FASTAs. No inferred RNA pairing or protein copies-per-cell.
- Add explicit source rebuilds with `DatasetRegistry.build` and
  `orfdata datasets build`, using DataCache checksums and local source overrides.
- Register versioned compressed data artifacts, including the complete canine
  summary in an 84.4 MB download, with source counts and redistribution terms.

# 0.5.0

- Represent sequence-only and incomplete source references with pinned inputs
  and explicit null metadata, without inventing a genomic assembly (#28).
  Existing complete-reference keys remain unchanged.
- Add source-to-annotation mapping records and views that retain original
  measurements, all candidate targets, validation limits and unmapped reasons.
  Shared groups stay groups; gene RNA cannot map directly to ORF abundance.
- Support mapped Python/CLI queries with explicit ambiguity and sequence
  validation filters. SQLite storage version 3 adds mapping tables while older
  datasets remain readable without inferred mappings.
- Pair RNA and protein assays with different native references within a species
  (#30). Derived values retain explicitly scoped input observations, including
  colliding local IDs. Gene-to-protein-group links remain ambiguous context.

# 0.4.0

- Add explicit assay pairings and within-reference target relationships,
  including missing mates, temporal metadata and source-backed attribution.
- Query paired RNA, ribosome and protein measurements with caller-selected
  pairing bases, preserving native values and technical/quantity multiplicity.
  Parent RNA and shared groups cannot become ORF-specific ratios.
- Add named native-unit ratios with input lineage and explicit unresolved zero
  or censored denominators, plus opt-in pinned orthology comparisons that retain
  both species' original observations.
- Extend SQLite storage to version 2 for relationships while reading original
  version 1 datasets without inferring pairings. Add `orfdata datasets pairs`.

# 0.3.0

- Add immutable quantitative manifests, samples, assays, measurements and target
  mappings, with native units, missingness, provenance and explicit derivations.
- Store streaming datasets in reference-partitioned SQLite tables with validated
  sample/assay/target relationships; species and dataset releases never share IDs.
- Add optional DataCache downloads and source-pinned import materialization,
  offline discovery/inspection/query APIs and `orfdata datasets` commands.
- Add exact target construction from bound reference ORFs and PyEnsembl features,
  and an optional Parquet export. The initial quantitative registry is empty;
  source-specific data releases follow separately in the roadmap.

# 0.2.0

- Add explicit taxonomy, strain, assembly and annotation contexts and scoped
  targets, using the same API for arbitrary species. Preserve source names and
  resolve known dog aliases without conflating assemblies or breeds.
- Pin optional ORF source contexts and retain resolved contexts and sequence
  fingerprints in bound-reference exports. Custom genomes missing species or
  taxonomy now require an explicit `ReferenceContext` when binding.
- Validate real human, mouse, dog and budding yeast reference slices offline.
  These fixtures do not add nonhuman experimental protein evidence.
- Include reference fixtures, docs and check scripts in source distributions,
  and validate the extracted source package in CI (#26).

# 0.1.0

- Move the versioned Isovar reference catalogue into a disease-independent package.
- Separate ORF models, source evidence, PyEnsembl bindings and variant modifications.
- Add a short introduction to the PyEnsembl evidence layer, including noncoding
  RNA and alternative ORF coverage, evidence interpretation and current limits.
