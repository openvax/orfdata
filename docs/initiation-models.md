# Translation initiation sites

ORFdata 0.89.0, 29 December 2026

Use `orfdata.translation_initiation` to predict where translation starts
on a mature transcript or assembled RNA fragment. `predict_start_sites`
evaluates competing translation initiation sites (TIS) and the open reading
frames (ORFs) they would produce. `compare_start_sites` compares reference
and alternate transcripts. A predicted start can differ from the annotated
coding start. The transcription start site (TSS) marks the 5′ end of the RNA.

To examine one proposed AUG or non-AUG codon, use
[`score_start_codon_context`](reference.md#score-a-start-codon).
To predict relative translation efficiency given a coding region, see
[`orfdata.translation_efficiency`](technical-report.md).

A DNA-predicted mature transcript from [Varcode](https://github.com/openvax/varcode)
and a sequence-identical RNA assembly from [Isovar](https://github.com/openvax/isovar)
receive identical candidate starts, ORF boundaries, route assessments, and
sequence-based rankings. Everything runs offline without PyEnsembl, BAM
alignments, TITER weights, or a fitted joint model.

## Single-transcript assessment

```python
from orfdata.translation_initiation import TranscriptInput, predict_start_sites, format_initiation_summary

transcript = TranscriptInput(
    "GCCACCATGGGCTGAACCATGCCCAAATAA",
    gene_name="EXAMPLE",
    cds_start=18,
    cds_end=30,
    five_prime_complete=True,
    three_prime_complete=True,
)
assessment = predict_start_sites(transcript)
print(format_initiation_summary(assessment))
print()
print(assessment.format_table())
```

```text
Annotated coding start:      offset 18 (reference annotation anchor)
Predicted translation start: provisional_sequence_lead (predicted=6, alternatives=[18]; model prediction)
Best frame-preserving start: canonical_retained (best=18, dN=0)

OFFSET  CODON  CLASS          AA  STOP  KOZAK  NODERER     ROUTE                           TIER
------  -----  -------------  --  ----  -----  ----------  ------------------------------  ---------------------
6       ATG    upstream       2   12    2/2    83 (77-90)  direct_scanning                 provisional_lead
18      ATG    annotated_cds  3   27    1/2    77 (71-83)  reinitiation_or_leaky_scanning  competing_alternative
```

Here, offset 18 remains the reference annotation anchor (`assessment.annotation_anchor == 18`)
even when its sequence-model ranking tier is `competing_alternative`.

`predict_start_sites` accepts a `TranscriptInput`, a raw DNA or RNA string, an
`orfdata.SourceRNA`, or a PyEnsembl `Transcript`. All offsets are zero-based in
5′-to-3′ transcript orientation. DNA `T` and RNA `U` normalize identically.
Protein sequences are materialized lazily via `assessment.translate(candidate)`
rather than eagerly during enumeration.

The CLI exposes the same offline model when `START_OFFSET` is omitted:

```sh
orfdata initiation GCCACCATGGGCTGAACCATGCCCAAATAA --cds-start 18 --five-prime-complete
orfdata initiation GCCACCATGGGCTGAACCATGCCCAAATAA --cds-start 18 --json
```

Passing an explicit `START_OFFSET` scores a single mammalian AUG with the
Noderer 2014 reporter model (`orfdata initiation AACAUCAUGUG 6`).

## Separating annotations, candidate codons, experimental evidence, and model predictions

A start codon occurring in a sequence, the annotated coding start, an ORF
supported by an experimental study, and the start favored by a sequence model
answer different questions. Both Python objects and `--json` exports keep these
layers separate:

| Layer | Fields in `InitiationAssessment` / JSON | What it means |
| --- | --- | --- |
| **Reference annotation** | `annotation_anchor`, `transcript.cds_start`, `transcript.cds_end`, `candidate.is_annotated_start` | Coordinates declared by the reference annotation; unchanged regardless of model rank or tier. |
| **Candidate codons in sequence** | `candidates[*]` (`start_offset`, `codon`, `stop_offset`, `aa_length`, `route`, `kozak`) | Every eligible start triplet enumerated directly from the supplied transcript or assembled RNA sequence (zero-based 5′-to-3′ offsets). |
| **Experimental evidence** | `candidates[*].support` (`StartEvidence`), `has_start_specific_evidence` | Supplied experimental assays attached to exact start offsets. Start-specific assays (`initiation_footprint`, `n_terminal_peptide`, `riboseq_orf`, `reporter_preferred`, `internal_initiation_element`) identify the start site; ordinary ribosome occupancy, shared internal MS peptides, and RNA junction reads may support a reference ORF without identifying its exact start codon and do not select a TIS. **Never carry reference-ORF experimental evidence over to mutant start usage.** |
| **Model predictions** | `candidates[*].scores` (`noderer2014`, optional `titer_context` / `titer_combined` or `translationai`), `leading_initiation`, `canonical_output`, `ranked_candidates` | Sequence-context model outputs (Noderer relative reporter units with 95% bounds, optional TITER context scores, qualitative canonical protein output direction). Predictions retain units, competing alternatives, disagreement reasons (`model_conflicts`), and explicit missingness (`value=None` with `unavailable_reason`); unresolved choices stay `unresolved_alternatives`. |

## Connecting to Varcode

ORFdata operates on explicit transcript sequences with zero-based 5′-to-3′
offsets; [Varcode's per-effect rows and paired products](https://openvax.github.io/varcode/created_orfs/#compare-competing-starts)
(`translation_start_sites(effect)` and `compare_translation_start_sites(baseline, mutant)`)
wrap the same single-transcript and paired TIS comparison over genomic
variants and transcripts:

```python
from orfdata.translation_initiation import CoordinateMap, TranscriptInput, predict_start_sites, compare_start_sites

# Zero-based offsets in the supplied 5'-to-3' transcript sequence:
ref_tx = TranscriptInput(
    "GCCACCATGGGCTGAACCATGCCCAAATAA",
    cds_start=18,
    cds_end=30,
    five_prime_complete=True,
    three_prime_complete=True,
)
# Disrupt the upstream AUG at offset 6 (ATG -> GTG):
alt_tx = TranscriptInput(
    "GCCACCGTGGGCTGAACCATGCCCAAATAA",
    five_prime_complete=True,
    three_prime_complete=True,
)
single = predict_start_sites(ref_tx)
paired = compare_start_sites(ref_tx, alt_tx, CoordinateMap.identity(len(ref_tx.sequence)))
assert single.annotation_anchor == 18
assert paired.leading_initiation.primary_offset == 18
assert paired.frame_preserving.best_offset == 18
```

## Paired reference-versus-alternate comparison

`compare_start_sites(reference, alternate, coordinate_map)` reuses
`predict_start_sites` on both alleles and matches candidates by base origin
through `CoordinateMap` (supporting substitutions, indels, exon skipping,
splice junctions, and gene fusions):

```python
from orfdata.translation_initiation import CoordinateMap, TranscriptInput, compare_start_sites

changes = compare_start_sites(
    reference_transcript,
    alternate_transcript,
    CoordinateMap.from_edits(len(reference_transcript.sequence), [(e2_start, e2_end, 0)]),
)
print(changes.leading_initiation)
print(changes.frame_preserving)
print(changes.canonical_output)
print(changes.format_table())
```

### Three independent outputs

Both `InitiationAssessment` and `InitiationComparison` keep three questions
strictly separate:

1. **Initiation site selection (`leading_initiation`)**: best-supported
   initiation site or `unresolved_alternatives`, plus any `model_conflicts` and
   `uncertain_access` when the 5′ end is unverified or clipped.
2. **Reading-frame preservation (`frame_preserving`)**: best reachable
   candidate retaining the reference reading frame, exact N-terminal and
   C-terminal residue deltas (`residue_delta_n_term`, `residue_delta_c_term`),
   other reachable in-frame alternatives, and proximal in-frame near-cognate
   starts (`proximal_non_aug_offsets`).
3. **Canonical protein output direction (`canonical_output`)**: qualitative
   direction (`increased`, `decreased`, `unchanged`,
   `likely_abolished_or_severely_reduced`, `unknown`, or `not_applicable`),
   mechanisms, and confidence. `fold_change` remains `None` without validated
   calibration.

For example, in *BRCA2* `c.67+3A>G` (exon 2 skipped, Ensembl 87
`ENST00000380152.7`), `leading_initiation` selects the out-of-frame `c.323` AUG
(12 aa, Noderer 100), while `frame_preserving` independently selects `c.370`
(3,295 aa, Δ123, Noderer 78). Both downstream sites keep identical local
Noderer scores while `route_changed` records the loss of the upstream canonical
start.

## Model assumptions and limits

- **Enumeration and codon eligibility**: Enumerates `ATG`, `CTG`, `GTG`, and
  `TTG`, plus all `start_codons` of the declared NCBI genetic code (tables 1,
  2, and 3; unsupported tables raise `ValueError`) and any offset carrying
  annotation or caller evidence (such as `ACG`). Codon identity, genetic-code
  eligibility, evidence support, and per-model applicability are tracked
  separately. Near-cognate triplets alone are weak evidence and never outrank
  reachable AUGs in sequence-only mode.
- **Linear boundary discovery**: One reverse pass per reading frame (`O(L)`)
  maps every offset to its first in-frame stop codon or partial 3′ boundary and
  tracks ambiguous bases and potential ambiguous stops (such as `TAN` or
  `TGN`). Very short competing ORFs (including 1-aa and 2-aa uORFs) are
  preserved before export filters.
- **Ribosome scanning routes**: One 5′-to-3′ min-heap sweep (`O(K log K)`)
  separates upstream AUGs whose ORFs span past a candidate (blocking
  conventional reinitiation, requiring leaky scanning or independent internal
  initiation such as an IRES) from upstream AUGs that terminate at or before
  the candidate (`end_offset <= start_offset`). Crossing the downstream start
  codon counts as overlap. Short upstream ORFs (`<= 40` aa) followed by
  `>= 50` nt intercistronic spacing are marked permissive for reinitiation.
  Missing or unverified 5′ ends (`five_prime_complete is not True`) flag
  upstream competition as uncertain.
- **Context scoring**: Uses the bundled offline Noderer et al. (2014) Table S2
  reporter units and 95% confidence bounds for table-1 AUGs with complete
  `-6..+5` flanks, plus Kozak `-3`/`+4` flank summaries for all codons.
  Nonstandard translation tables, non-AUG codons, ambiguous window bases,
  clipped flanks, and lost starts remain unscored (`value=None` with an
  explicit `unavailable_reason`), never zero. Optional external site scorers
  (such as TITER context scores) plug in via `extra_scorers` without raw score
  averaging or uncalibrated cross-codon numeric comparisons.
- **Conservative sequence-only ranking**: Matching start-specific experimental
  evidence (`initiation_footprint`, `n_terminal_peptide`, `riboseq_orf`,
  `reporter_preferred`, `internal_initiation_element`) takes priority over
  sequence heuristics while ordinary occupancy, shared internal peptides, and
  RNA junction reads do not select a start site. In sequence-only mode, an
  earlier candidate takes a provisional lead only when it is not a short
  reinitiation-permissive uORF before the next candidate and is at least as
  strong across all comparable models; a downstream frontier candidate takes a
  provisional lead via leaky scanning only when every earlier frontier
  candidate is weak (Noderer < 70) and the downstream candidate is strictly
  stronger across all comparable models. Model disagreements (for example
  Noderer versus TITER on *MLH1* `c.1A>G`) abstain explicitly as
  `unresolved_alternatives`.
- **Coding-flank changes**: Edits altering coding bases `+4..+9` (such as
  *NCF1* Var 2 and Var 4) are flagged with `coding_sequence_altered_near_start`
  and abstain on protein direction rather than inferring protein change from an
  initiation-only window.

## Held-out ORFdata evidence summary

Before freezing the sequence-only defaults, we evaluated `predict_start_sites`
and simple baselines on held-out human Ensembl 115 transcripts grouped strictly
by gene (50% gene-level holdout of bundled GENCODE Phase 1 Ribo-seq transcripts,
masking CDS starts and catalogue evidence in sequence-only mode) and on 647
single-isoform-per-gene coding transcripts on chromosomes 21 and 22, plus
paired SNV perturbations from Sample et al. (GSE114002, 1,941 SNV pairs):

| Benchmark slice | Method | Coverage (resolved) | Abstention | Top-1 accuracy (resolved) | Frontier / top-k recall |
| --- | --- | ---: | ---: | ---: | ---: |
| Held-out coding with catalog ncORF (n = 1,990; any known start) | First AUG | 100.0% | 0.0% | 64.4% (14.6% CDS) | 64.4% |
| Same | Longest AUG | 100.0% | 0.0% | 96.4% (96.1% CDS) | 96.4% |
| Same | Max Noderer AUG | 100.0% | 0.0% | 9.8% (5.5% CDS) | 9.8% |
| Same | `orfdata.translation_initiation` (sequence-only) | 42.6% (847/1,990) | 57.4% | 66.6% (29.8% CDS) | 90.6% |
| Same | `orfdata.translation_initiation` (annotation frame) | 100.0% | 0.0% | 100.0% CDS | 100.0% |
| Same | `orfdata.translation_initiation` (catalogue evidence) | 94.6% (1,882/1,990) | 5.4% | 100.0% | 100.0% |
| Held-out noncoding / lncRNA catalog (n = 966) | First AUG | 100.0% | 0.0% | 39.0% | 39.0% |
| Same | Longest AUG | 100.0% | 0.0% | 33.0% | 33.0% |
| Same | Max Noderer AUG | 100.0% | 0.0% | 9.9% | 9.9% |
| Same | `orfdata.translation_initiation` (sequence-only) | 46.2% (446/966) | 53.8% | 42.8% | 70.5% |
| Same | `orfdata.translation_initiation` (catalogue evidence) | 91.8% (887/966) | 8.2% | 100.0% | 100.0% |
| Chr21 + chr22 coding genes (n = 647; CDS start) | First AUG | 100.0% | 0.0% | 57.7% | 57.7% |
| Same | Longest AUG | 100.0% | 0.0% | 94.1% | 94.1% |
| Same | `orfdata.translation_initiation` (sequence-only) | 56.0% (362/647) | 44.0% | 67.7% | 77.0% |
| Sample et al. GSE114002 SNVs (n = 1,941; MRL direction) | `compare_start_sites` | 5.7% (111/1,941) | 94.3% | 87.4% (97/111) | — |

The noncoding/lncRNA slice demonstrates why length alone is insufficient (33.0%
top-1 for Longest AUG vs 42.8% resolved accuracy and 70.5% scanning-frontier
recall for `orfdata.translation_initiation`) and why local Noderer scoring without scanning
routes fails on full transcripts (9.8–9.9%). For the full reproducible
benchmarks across ORFdata evidence, Sample et al., Ambrosini et al., Plassmeyer
et al., Diaz de Arce et al., and all 18 curated clinical controls, see
[Initiation model benchmarks](initiation-benchmarks.md).

## Compare optional start-site scores

`get_tis_scorer` accepts `"titer"` and `"translationai"`. Both add scores
to the same candidate report and leave the default start selection unchanged.
The baseline already reports Noderer and Kozak context.

```python
from orfdata.translation_initiation import TranscriptInput, enumerate_candidates, get_tis_scorer

scorer = get_tis_scorer("translationai")
candidates = enumerate_candidates(
    TranscriptInput(transcript_sequence), extra_scorers=(scorer,)
)
for site in candidates:
    score = site.score_by_model("translationai")
    print(site.start_offset, score.value, score.unavailable_reason)
```

Supply the mature human transcript in the 5′ to 3′ direction. Coordinates
are zero-based offsets of the first codon base. TranslationAI processes the
whole sequence once per ensemble member and uses the initiation channel,
with up to 1,000 flanking bases on each side of a position. Use
`scorer.score_batch(sequence, offsets, 1)` to request specific sites.
Ambiguous transcripts and nonstandard translation tables yield missing scores.

Install `orfdata[translationai]` in an environment that supports TensorFlow.
Obtain the [five published models](https://github.com/rnasys/TranslationAI/tree/920ff069ec8e33bfdb6b5ab1d7d496077b00d769/translationai/models)
under the [authors' terms](https://github.com/rnasys/TranslationAI/blob/920ff069ec8e33bfdb6b5ab1d7d496077b00d769/README.md).
Set `ORFDATA_TRANSLATIONAI_WEIGHTS_DIR` to their directory. ORFdata checks
all five digests before loading any model. TranslationAI never downloads weights.
For TITER, downloading missing weights requires an explicit `download=True`.

The [human pilot](https://github.com/openvax/orfdata/tree/main/experiments/2026-12-29_codex_translationai)
separates genes on the [published test chromosomes](https://pmc.ncbi.nlm.nih.gov/articles/PMC11244891/)
from potential training overlap. Only five of the pilot's transcripts with a
catalogued upstream AUG were on test chromosomes. Treat the results as
exploratory. Model scores cannot establish translation in a particular tissue.

## Optional TITER context scores (`#257`)

ORFdata supports optional local inference for TITER (Zhang et al.,
*Bioinformatics* 2017; PMC5870772, upstream revision
`505e01a5b0cf27f7ebfafc16b4c510a63cfc0978`) alongside the bundled Noderer 2014
lookup without altering Noderer's API or units.

### Optional installation, provenance, and loading policy

- **No mandatory dependency or import-time load**: TITER inference runs in pure
  NumPy directly over the numeric weight datasets in the upstream Keras HDF5
  files via `h5py` (`pip install 'orfdata[titer]'`), without TensorFlow, Keras,
  PyTorch, model code execution, or unpickling external files. Normal Noderer
  usage (`score_start_codon_context`, `predict_start_sites`, and
  `compare_start_sites` without TITER) loads zero TITER assets and does not
  import `h5py`.
- **No weight redistribution**: upstream `zhangsaithu/titer@505e01a` has no
  explicit license, so weights and Gao test archives are never bundled in
  `orfdata`. Supply a local directory (`weights_dir=...` or environment variable
  `ORFDATA_TITER_WEIGHTS_DIR`), or pass `download=True` explicitly to fetch the
  32 checksum-pinned HDF5 files (`TITER_WEIGHT_ASSETS`) into `SourceStore`
  (`datacache`). Every file's byte size and SHA-256 digest are verified before
  use.
- **Strict 203-base context and explicit units**: `predict_titer_context`
  requires exactly 100 observed unambiguous bases on each side of the start
  triplet (`start_offset >= 100` and `start_offset + 103 <= len(sequence)`),
  accepting DNA `T` or RNA `U`. Missing flanks, ambiguous bases in the window,
  nonstandard translation tables, and unsupported codons return `None` (or an
  inapplicable `SiteScore` with `unavailable_reason`), never `0.0`.
- **Separate units**: `TiterPrediction.sequence_score` is the unweighted mean
  across the 32 ensemble models (`units="titer_context_score"`). For AUG-vs-AUG
  comparisons the Gao codon prior cancels. When near-cognate codons
  (`CTG`, `ACG`, `GTG`, `TTG`) are scored with `include_prior=True`, the codon
  prior and `combined_score` (`units="titer_prior_weighted_score"`) are stored
  separately and never mixed with Noderer reporter units or in vivo translation
  probabilities. The 32 models form a training ensemble, not 32 independent
  biological experiments.

### Using TITER alongside Noderer on transcripts and variants

```python
from orfdata.translation_initiation import (
    CoordinateMap,
    TranscriptInput,
    compare_start_sites,
    load_titer_ensemble,
    predict_titer_context,
    titer_site_scorer,
)

# Single-site context score (returns None if <100 bases on either side or non-AUG).
pred = predict_titer_context(sequence, start_offset, weights_dir="/path/to/titer")

# Reusable batch ensemble plugged into transcript-wide assessment and variant comparison.
ensemble = load_titer_ensemble(weights_dir="/path/to/titer")
# Default (affects_selection=False): experimental reporting-only evidence.
# Preserves baseline leading_initiation while recording raw scores and disagreements.
titer_scorer = titer_site_scorer(ensemble)
comparison = compare_start_sites(
    ref_tx,
    alt_tx,
    coord_map,
    extra_scorers=(titer_scorer,),
)

# Opt-in selection mode (affects_selection=True): disagreements turn a provisional
# lead into unresolved_alternatives.
strict_titer_scorer = titer_site_scorer(ensemble, affects_selection=True)
strict_comparison = compare_start_sites(
    ref_tx,
    alt_tx,
    coord_map,
    extra_scorers=(strict_titer_scorer,),
)
```

Use `orfdata initiation SEQUENCE [START_OFFSET] --titer` to add local scores
in either mode. The resolver checks `ORFDATA_TITER_WEIGHTS_DIR` and then the
cache. Setting the variable alone leaves scoring disabled. Passing
`--titer-weights-dir DIR` enables scoring and replaces the environment directory
for this run. Only `--titer-download` authorizes fetching missing weights and it
also enables scoring. By default, TITER runs as
experimental reporting-only evidence (preserving the baseline TIS call while
recording scores and disagreement flags); add `--titer-affects-selection` in
transcript-wide mode to allow TITER disagreements to abstain as
`unresolved_alternatives`.

### Reporting-only experimental evidence vs selection mode (`#270`)

Until held-out gene-grouped evaluations establish that letting TITER withdraw
baseline calls improves net accuracy, `titer_site_scorer()` defaults to
`affects_selection=False`:

- **Reporting-only default (`affects_selection=False`)**: Every scored site
  keeps its raw `titer_context` / `titer_combined` score, explicit missingness
  (`unavailable_reason`, for example `insufficient_upstream_flank` when fewer
  than 100 nt precede the start), and `PairedCandidate.score_deltas`. Baseline
  `leading_initiation` and `frame_preserving` selections are preserved, and any
  ordering disagreement against selection-active models is still recorded in
  `leading_initiation.model_conflicts` (`experimental_model_conflict:...`) with
  `experimental_model_disagreement_recorded` in `reasons`. On *MLH1* `c.1A>G`,
  this preserves the baseline `c.103` lead (matching the GFP reporter
  experiment, Parsons et al. Fig. 3A) while keeping TITER's preference for
  `c.89` visible.
- **Opt-in selection mode (`affects_selection=True` / `--titer-affects-selection`)**:
  TITER joins `pairwise_model_consensus` alongside Noderer, so ordering
  disagreements (such as *MLH1* `c.1A>G` and *BRCA2* exon 2 skip) abstain
  explicitly as `unresolved_alternatives` with `model_conflict:...`.

### Comparing alternatives after start loss, uORF changes, or altered splicing

Use `compare_start_sites(..., extra_scorers=(titer_site_scorer(ensemble),))` to
keep local sequence context scores and transcript-wide ribosome access
explicitly separated:

1. **Start loss (*MLH1* `c.1A>G`, *BRCA2* exon 2 skip)**: losing the annotated
   start changes scanning access to downstream sites even when each downstream
   203-base window is completely unchanged (as in *MLH1* `c.103`, where `c.1`
   lies outside the 203-nt window, and in *BRCA2* `c.323` / `c.370`, which score
   identically before and after removing exon 2). `compare_start_sites` reports
   the route change, keeps `frame_preserving` independent of site choice,
   records ordering disagreements in `model_conflicts`, and abstains as
   `unresolved_alternatives` when `affects_selection=True`.
2. **uORF gain/loss and overlapping starts**: an upstream AUG whose ORF crosses
   a downstream candidate (`end_offset > start_offset`) blocks conventional
   reinitiation regardless of how strongly the downstream 203-base window scores
   locally. Local context models cannot see upstream capture or overlap; rely on
   each candidate's `route` (`direct_scanning`, `leaky_scanning`,
   `reinitiation_or_leaky_scanning`, `attenuated_by_upstream_overlap`) and
   `canonical_output.mechanisms`.
3. **Partial transcripts and altered splicing**: on partial RNA assemblies or
   clipped leaders (`five_prime_complete is not True`), sites within 100 bases
   of either end remain unscored by TITER while Noderer may still score if 6
   upstream and 5 downstream bases are present, and upstream competition is
   marked uncertain (`uncertain_access=True`). Model agreement between Noderer
   and TITER is exploratory only and never establishes an endogenous protein
   product without experimental evidence.

### Verified TITER regression and Gao test replay (`505e01a`)

Pure-NumPy inference over the 32 checksum-verified upstream HDF5 weights
reproduces every `#257` reference example within numerical tolerance `1e-5`
(context means) and `5e-4` (Gao test AUROC/AP):

| Example | Site / Split | Noderer 2014 | TITER context mean (`505e01a`) | Notes |
| --- | --- | ---: | ---: | --- |
| COLO829 SV3 (`SMAFI23EHXSO.sv3.bam`) | `chr1:224595020` (37 aa) vs `224595033` (162 aa) | `101` vs `82` | `0.405070` vs `0.041677` | All 32/32 ensemble models order first > second; exploratory candidates on shared 502 bases |
| *MLH1* `c.1A>G` (`ENST00000231790.6`) | `c.89` (5 aa, out of frame) vs `c.103` (722 aa, in frame) | `51` vs `92` | `0.595583` vs `0.271155` | Models disagree (GFP reporter favored `c.103`); `compare_start_sites` abstains with `model_conflicts` |
| *BRCA2* `c.67+3A>G` exon 2 skip (`ENST00000380152.7`) | `c.323` (12 aa, out of frame) vs `c.370` (3,295 aa, in frame) | `100` vs `78` | `0.222911` vs `0.325485` | Models disagree (GFP reporter favored `c.323`); local scores unchanged before/after skip while routes change |
| Expanded Gao test set (`data.zip`, `prior >= 1.0`) | 767 positives, 9,914 negatives (`ATG/CTG/ACG/GTG/TTG`) | — | Sequence only: AUROC `0.8474`, AP `0.5220`; Combined (`x prior`): AUROC `0.8918`, AP `0.6186` | Loaded via `evaluate_titer_gao_validation` without unpickling (`allow_pickle=False` + static prior parser) |

## Exploratory sequential/competing-ORF scanning flux (`#263`)

For callers exploring quantitative integration across chains of competing or
sequential uAUGs/uORFs, `orfdata.translation_initiation` provides a simple, explicitly
exploratory two-scalar Markov prototype (`simulate_scanning_flux`,
`compare_scanning_flux`) without altering the conservative abstention and
ranking rules of `predict_start_sites` and `compare_start_sites`:

```python
from orfdata.translation_initiation import compare_scanning_flux, simulate_scanning_flux

flux = simulate_scanning_flux(
    transcript_seq,
    cds_start=271,
    cds_end=742,
    five_prime_complete=True,
)
print(flux.canonical_cds_flux, flux.canonical_frame_flux, flux.top_sites(3))
```

### Model structure and caveats

- **Two conserved scalars**: walks AUG candidates 5′ → 3′ tracking `f_ready`
  (competent 43S complexes starting at `1.0`) and `f_reload` (post-termination
  40S subunits from short uORFs `<= 40` aa recharging at rate
  `1 / 40 nt` per nucleotide scanned via `1 - exp(-dx / 40)`).
- **Capture & reinitiation defaults (zero fitted parameters)**: local Noderer
  efficiency maps linearly to single-pass capture `min(0.95, E / 130)` (with
  Kozak-median fallback flagged via `used_fallback_capture=True` when flanks
  are missing); short terminating uORFs return
  `init_flux * 0.55 * exp(-aa_length / 20)` to `f_reload` at their stop codon,
  while overlapping uORFs (`end_offset > start_offset`) and long ORFs
  (`> 40` aa) contribute zero reinitiation before downstream starts.
- **In-frame extensions vs main start**: `canonical_frame_flux` sums initiation
  flux at `cds_start` plus upstream in-frame N-terminal extensions sharing the
  canonical stop codon; `canonical_cds_flux` tracks `cds_start` alone.
- **Explicit non-probability caveat**: outputs carry
  `model="exploratory_scanning_flux"` and `units="relative_scanning_flux"`.
  They are uncalibrated mechanistic relative flux scores, not calibrated in vivo
  translation probabilities or protein fold changes.

### Held-out Sample et al. (GSE114002) multi-uAUG benchmark

Evaluated via `evaluate_sample_multi_uaug_flux` on the strictly gene-grouped
50% held-out split of Sample et al. `human_utrs` (`total >= 100`, `n = 20,736`)
with zero fitted parameters:

| Held-out human 5′ UTR slice | `-uAUG count` ($\rho$) | `main Noderer` ($\rho$) | `flux` main-only ($\rho$) | `flux` no-reinit ($\rho$) | **Exploratory scanning flux** ($\rho$ / Pearson $r$) |
| --- | ---: | ---: | ---: | ---: | ---: |
| `all` (`n = 20,736`) | `0.543` | `0.122` | `0.514` | `0.548` | **`0.549` / `0.667`** |
| `uAUG >= 1` (`n = 6,247`) | `0.194` | `0.094` | `0.431` | `0.644` | **`0.658` / `0.681`** |
| `uAUG == 1` (`n = 4,720`) | — | `0.093` | `0.439` | `0.623` | **`0.639` / `0.647`** |
| `uAUG >= 2` (`n = 1,527`) | `0.089` | `0.098` | `0.257` | `0.628` | **`0.626` / `0.732`** |
| `uAUG >= 3` (`n = 311`) | `-0.048` | `0.182` | `0.047` | `0.594` | **`0.594` / `0.799`** |

On the Sample et al. multi-uAUG SNV pairs (`max(ref_uAUG, alt_uAUG) >= 2`,
`n = 52`), `|delta_flux| >= 0.05` yields 15/15 (100.0%) direction accuracy. On
curated clinical controls, it correctly ranks *MLH1* `c.1A>G` `c.103` (`0.280`)
above `c.89` (`0.255`), *BRCA2* exon 2 skip `c.323` (`0.769`) above `c.370`
(`0.164`), *CDKN2A* `c.-34G>T` repressive (`0.608 -> 0.140`), and *HR* U2HR
`2T>C` derepressive (`0.017 -> 0.045`).

## Updating Python imports

Use the following imports from ORFdata 0.89.0 onward. The old explicit
imports issue a `DeprecationWarning` and remain available until 1.0.0.
The CLI commands and prediction defaults are unchanged.

| Previous Python name | Current Python name |
| --- | --- |
| `orfdata.models.assess_initiation` | `orfdata.translation_initiation.predict_start_sites` |
| `orfdata.models.compare_initiation` | `orfdata.translation_initiation.compare_start_sites` |
| `orfdata.predict_initiation_efficiency` | `orfdata.translation_initiation.score_start_codon_context` |
| `orfdata.models.TranscriptInput` | `orfdata.translation_initiation.TranscriptInput` |
| `orfdata.translation.predict_translation_efficiency` | `orfdata.translation_efficiency.predict_translation_efficiency` |
| `orfdata.translation.load_translation_table` | `orfdata.translation_efficiency.load_translation_table` |

The old local scoring function returned an `InitiationEfficiency` with an
`.efficiency` field or returned `None`. With the default scorer, check
`score.is_scored` and read `score.value` or `score.unavailable_reason`.
Explicit imports of the transcript-level `predict_translation_efficiency`
from `orfdata` continue to work.

For benchmark functions, import from `orfdata.translation_initiation.benchmarks`.
Dataset definitions live in `orfdata.translation_initiation.benchmark_sources`.
[Earlier benchmarks](initiation-benchmarks.md) retain their original method
labels, including `orfdata.models` and `compare_initiation`.
