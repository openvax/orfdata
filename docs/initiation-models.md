# Transcript-wide initiation models

ORFdata 0.73.0, 21 December 2026

`orfdata.models` compares competing translation initiation sites and selects
candidate open reading frames (ORFs) across a mature transcript or assembled
RNA fragment. It is distinct from `orfdata.model`, which holds bound reference
ORF data types (`ORFModel`, `TranscriptORF`).

A DNA-predicted mature transcript from [Varcode](https://github.com/openvax/varcode)
and a sequence-identical RNA assembly from [Isovar](https://github.com/openvax/isovar)
receive identical candidate starts, ORF boundaries, route assessments, and
sequence-based rankings. Everything runs offline without PyEnsembl, BAM
alignments, TITER weights, or a fitted joint model.

## Single-transcript assessment

```python
from orfdata.models import TranscriptInput, assess_initiation

transcript = TranscriptInput(
    "GCCACCATGGGCTGAACCATGCCCAAATAA",
    gene_name="EXAMPLE",
    cds_start=18,
    cds_end=30,
    five_prime_complete=True,
    three_prime_complete=True,
)
assessment = assess_initiation(transcript)
print(assessment.format_table())
```

```text
OFFSET  CODON  CLASS          AA  STOP  KOZAK  NODERER       ROUTE                           TIER
------  -----  -------------  --  ----  -----  ------------  ------------------------------  ------------------
6       ATG    upstream       2   12    2/2    101 (93-110)  direct_scanning                 provisional_lead
18      ATG    annotated_cds  3   27    1/2    93 (86-101)   reinitiation_or_leaky_scanning  annotation_anchor
```

`assess_initiation` accepts a `TranscriptInput`, a raw DNA or RNA string, an
`orfdata.SourceRNA`, or a PyEnsembl `Transcript`. All offsets are zero-based in
5′-to-3′ transcript orientation. DNA `T` and RNA `U` normalize identically.
Protein sequences are materialized lazily via `assessment.translate(candidate)`
rather than eagerly during enumeration.

The CLI exposes the same offline model when `START_OFFSET` is omitted:

```sh
orfdata initiation GCCACCATGGGCTGAACCATGCCCAAATAA --cds-start 18 --five-prime-complete
orfdata initiation GCCACCATGGGCTGAACCATGCCCAAATAA --cds-start 18 --json
```

Passing an explicit `START_OFFSET` preserves the existing single-site Noderer
command (`orfdata initiation AACAUCAUGUG 6`).

## Paired reference-versus-alternate comparison

`compare_initiation(reference, alternate, coordinate_map)` reuses
`assess_initiation` on both alleles and matches candidates by base origin
through `CoordinateMap` (supporting substitutions, indels, exon skipping,
splice junctions, and gene fusions):

```python
from orfdata.models import CoordinateMap, TranscriptInput, compare_initiation

changes = compare_initiation(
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

Before freezing the sequence-only defaults, we evaluated `assess_initiation`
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
| Same | `orfdata.models` (sequence-only) | 42.6% (847/1,990) | 57.4% | 66.6% (29.8% CDS) | 90.6% |
| Same | `orfdata.models` (annotation frame) | 100.0% | 0.0% | 100.0% CDS | 100.0% |
| Same | `orfdata.models` (catalogue evidence) | 94.6% (1,882/1,990) | 5.4% | 100.0% | 100.0% |
| Held-out noncoding / lncRNA catalog (n = 966) | First AUG | 100.0% | 0.0% | 39.0% | 39.0% |
| Same | Longest AUG | 100.0% | 0.0% | 33.0% | 33.0% |
| Same | Max Noderer AUG | 100.0% | 0.0% | 9.9% | 9.9% |
| Same | `orfdata.models` (sequence-only) | 46.2% (446/966) | 53.8% | 42.8% | 70.5% |
| Same | `orfdata.models` (catalogue evidence) | 91.8% (887/966) | 8.2% | 100.0% | 100.0% |
| Chr21 + chr22 coding genes (n = 647; CDS start) | First AUG | 100.0% | 0.0% | 57.7% | 57.7% |
| Same | Longest AUG | 100.0% | 0.0% | 94.1% | 94.1% |
| Same | `orfdata.models` (sequence-only) | 56.0% (362/647) | 44.0% | 67.7% | 77.0% |
| Sample et al. GSE114002 SNVs (n = 1,941; MRL direction) | `compare_initiation` | 5.7% (111/1,941) | 94.3% | 87.4% (97/111) | — |

The noncoding/lncRNA slice demonstrates why length alone is insufficient (33.0%
top-1 for Longest AUG vs 42.8% resolved accuracy and 70.5% scanning-frontier
recall for `orfdata.models`) and why local Noderer scoring without scanning
routes fails on full transcripts (9.8–9.9%). For the full reproducible
benchmarks across ORFdata evidence, Sample et al., Ambrosini et al., Plassmeyer
et al., Diaz de Arce et al., and all 18 curated clinical controls, see
[Initiation model benchmarks](initiation-benchmarks.md).
