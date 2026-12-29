# Predicted translation efficiency of spliced mRNA

Technical report for orfdata 0.89.0, 2026-12-29. [Prediction release 2026.12.27](https://github.com/openvax/orfdata/releases/tag/data-translation-ensembl115-1).

Use `orfdata.translation_efficiency` when you know the coding region.
If you need to identify the start codon first, see
[translation initiation sites](initiation-models.md).

Translation efficiency describes how much ribosome occupancy a transcript
has relative to its RNA abundance. [Zheng et al.](https://doi.org/10.1038/s41587-025-02712-x)
trained RiboNN on residuals from a compositional regression of matched
ribosome profiling and RNA sequencing counts. The output is a relative score.
It has no direct conversion to proteins produced per RNA molecule, an absolute
translation rate or a raw log2 count ratio.

Each row carries `modality="predicted"`. The [measurements](measurements.md)
and [paired assay ratios](pairing.md) remain separate. A translation efficiency prediction adds no
evidence for translation of an ORF. [Initiation models](initiation-models.md)
address a different question, which start site a ribosome might use.

## Look up reference transcripts

The small default tables contain transcript summaries and sequence features.
The larger human and mouse tables also include each native cell or tissue
output. Both work without PyTorch or a local genome index.

| Ensembl 115 reference | Protein-coding transcripts | Scored | Prediction |
|---|---:|---:|---|
| Human GRCh38 | 211,475 | 180,736 | Mean over 78 human outputs |
| Mouse GRCm39 | 58,697 | 41,308 | Mean over 68 mouse outputs |
| Dog ROS_Cfam_1.0 | 43,458 | 27,994 | Equal mean of the human and mouse means |

```python
from orfdata.translation_efficiency import load_translation_table

table = load_translation_table(
    species="mouse", assembly="GRCm39", ensembl_release=115, download=True
)
canonical = table.canonical("ENSMUSG00000095041")
other = table.lookup("ENSMUST00000179505.8")
print(canonical["mean_ln_translation_efficiency_residual"], other["mean_ln_translation_efficiency_residual"])
# Approximately 0.318 and 0.708. Both coding sequences are 441 nt long.
```

`download=True` permits [DataCache](https://github.com/openvax/datacache) to
fetch the selected file. Omitting it requires a verified local installation.
`orfdata translation-efficiency list --json` lists file sizes, SHA-256 hashes and source
pins. Use `path=` for a local Parquet with an independently trusted origin.
The loader checks the requested reference against every row.

```sh
orfdata translation-efficiency query --species human --assembly GRCh38 --release 115 \
    --transcript-id ENST00000290219.11 --tissues --download --json
orfdata translation-efficiency query --species dog --assembly ROS_Cfam_1.0 --release 115 \
    --transcript-id ENSCAFT00845001724 --download --json
```

The key is **species, assembly, Ensembl release and transcript ID**. Within
a reference, `table.frame` is a pandas DataFrame indexed by unversioned transcript ID.
A version supplied to `lookup` must match `transcript_version`. Unknown IDs
raise `KeyError`. An existing row can have a null `mean_ln_translation_efficiency_residual` and an
`unavailable_reason`. A canonical lookup uses only the GTF's
`Ensembl_canonical` tag, even when that transcript lacks a score.

## Score scales and table versions

The [original regression](https://github.com/CenikLab/TE_model/blob/main/src/TE.R)
uses [natural-log ratios](https://github.com/cran/propr/blob/master/R/1-propr.R).
Both RiboNN and the simple model report `ln_compositional_regression_residual`.
Use `exp(mean_ln_translation_efficiency_residual)` for a dimensionless
`relative_translation_weight`. Zero residual gives weight one. Missing scores
stay missing. Count each distinct encoding transcript once and report how much
RNA lacks a matching prediction.

| Declared units | Native score | Interpretation |
| --- | --- | --- |
| `ln_compositional_regression_residual` | `mean_ln_translation_efficiency_residual` | Multiplying TPM by the relative weight gives a contribution to `relative_protein_synthesis_rate`. |
| `ln_translation_efficiency` | `ln_translation_efficiency` | Natural-log ratio. The inverse with calibration coefficient α is exp(α × score). |
| `log2_translation_efficiency` | `log2_translation_efficiency` | Base-two ratio. The inverse with coefficient α is 2 raised to α × score. |
| `linear_translation_rate` | `translation_rate` | Linear rate per mRNA. Multiplying by TPM contributes to `protein_synthesis_rate`. |
| `linear_mean_ribosome_load` | `linear_mean_ribosome_load` | Ribosomes per mRNA. Keep this quantity linear and separate from synthesis rates. |

The adapters return native scores without calibration. Both synthesis measures
exclude protein turnover. Reserve `protein_abundance` for steady-state proteomics.

The Ensembl 115 files released on 2026-12-27 keep their original checksums.
`translation_path` resolves those physical files. `load_translation_table` and
the CLI expose their expanded columns and units without changing the scores.
The next checksummed table release will store this expanded schema directly.
A file that mixes both naming schemes fails validation. A local table written
with `table.frame.to_parquet(path, index=False)` round-trips through the
same reader.

## Reference construction and checks

The inputs are [Ensembl release 115](https://ftp.ensembl.org/pub/release-115/)
standard assembly GTF annotations and spliced cDNA FASTAs. Select the
`protein_coding` transcript biotype, match versioned transcripts and genes,
and project annotated start and stop codons through exons in strand order.
The coding sequence (CDS) includes the stop. For a PyEnsembl transcript the
same interval runs from `first_start_codon_spliced_offset` to
`last_stop_codon_spliced_offset + 1`, exclusive. A missing start or stop stays
unknown. The human table excludes alternate patch annotations and other
biotypes such as nonsense-mediated decay.

The model input is the 5′ untranslated region (UTR), CDS and 3′ UTR in
transcript order. Retain lengths in nucleotides. Mark a missing or empty 5′
UTR with `missing_5utr`. For dog the release also flags leaders shorter than
15 nt, a conservative annotation rule from [issue 282](https://github.com/openvax/orfdata/issues/282).
Other exclusions include incomplete or noncanonical CDSs, internal stops,
mitochondrial transcripts, ambiguous sequence, and lengths outside the
published model's input bounds. The upstream code limits the 5′ UTR to 1,381 nt,
CDS plus 3′ UTR to 11,937 nt and total length to 12,288 nt. No clipping is used.

The [RiboNN implementation](https://github.com/Sanofi-Public/RiboNN/tree/dc896e1d1f78bf6b4e9bb7525c7852fcf25532e8)
and [weights](https://zenodo.org/records/17258709) define two native ensembles.
Each averages the five highest validation scores per outer fold across ten
folds. The outputs are per-cell-type means across these 50 models.
`std_ln_translation_efficiency_residual` describes population spread across native cell types.
It is unrelated to uncertainty across model fits. Use `include_tissues=True`
to retrieve the individual `ln_translation_efficiency_residual_*` columns. The dog table records both source
means and `transfer=True`. There is no canine training set or matched tissue
axis, so the tissue spread stays null.

The independent PyTorch forward pass matched upstream on three human and
three mouse transcripts. The largest absolute difference among 438 output
values was below 0.0000003. This checks implementation agreement only.
The released human scores and the exploratory run in issue 282 shared
51,622 scored IDs (Pearson correlation 0.99947, median absolute difference
0.0112). The earlier table lacked full sequence inputs, so the source of
the differences is unresolved. Its other IDs included 11,177 transcripts
outside the selected biotype and 13,892 transcripts the release left unscored.

## Score a supplied transcript with RiboNN

The simple model is the default for live predictions. To use RiboNN, select
`model="ribonn"` in Python or `--model ribonn` on the CLI. Install `orfdata[ribonn]` and check the separate
[Sanofi model weight terms](https://github.com/Sanofi-Public/RiboNN/blob/main/MODEL%20WEIGHTS%20LICENSE.txt).
Authorized users can supply the original `weights.zip` via `weights=`,
`ORFDATA_RIBONN_WEIGHTS` or the CLI's `--weights`. The explicit
`download_ribonn_weights()` function and `--download-weights` option fetch and
verify the archive. ORFdata does not redistribute the RiboNN weights.

```python
from orfdata.translation_efficiency import predict_translation_efficiency

def score_transcript(tx, weights):
    return predict_translation_efficiency(
        tx.five_prime_utr_sequence, tx.coding_sequence, tx.three_prime_utr_sequence,
        species=tx.genome.species, model="ribonn", weights=weights
    )
```

For batches, `orfdata.translation_efficiency.RiboNN` accepts an archive, native model name
and device. Its `predict` method consumes bounded batches of normalized DNA,
CDS start and exclusive end tuples. Check `ribonn_exclusion` before batching.
Reassemble results by versioned transcript ID and verify input and output sets
before joining.

The optional `OrthrusTranslationEfficiency` adapter takes a loaded six-track
[Orthrus encoder](https://github.com/bowang-lab/Orthrus) and a fitted translation efficiency
regressor. Supply explicit zero-based junction offsets, with each offset
pointing to the first base of the next exon. An empty tuple means one exon.
The `UTRLMTranslationEfficiency` adapter uses a caller-loaded [UTR-LM](https://github.com/a96123155/UTR-LM)
cell-line translation efficiency head on the 5′ UTR alone. Both require checkpoint identification
and target units. Pass the adapter as `model=`. Neither a pretrained embedding
nor a mean ribosome load head alone provides a translation efficiency prediction. These adapters
have input-contract tests only. No fitted heads ship with orfdata.

## Sequence features

```sh
orfdata translation-efficiency features AUGUAACCA AUGGCUUAG CCA --json
```

`translation_features` accepts a `TranscriptInput`, including one obtained from
`orfdata.translation_initiation.normalize_transcript_input` or `orfdata.translation_efficiency.spliced_transcript`.
`n_uaug` counts upstream AUGs and `n_uorf` counts those with an in-frame stop
fully inside the 5′ UTR. An absent or ambiguous leader gives null counts.
`kozak_matches` counts the two [Kozak preferences](https://doi.org/10.1016/0092-8674(86)90762-2)
at −3 and +4 only when both positions and AUG are observed.
`orfdata[viennarna]` and `fold=True` (CLI `--fold`) enable
[ViennaRNA](https://www.tbi.univie.ac.at/RNA/) minimum free energies in kcal/mol.
The release uses ViennaRNA 2.8.0 defaults on the first 60 bases of the leader
and on −30 through +30 around AUG, with A at +1. Partial windows stay null.

## Train and use the simple model

A standard installation includes the CPU trainer and predictor. `SimpleTranslationEfficiency`
takes a spliced nucleotide sequence and its coding boundaries. It requires
neither RiboNN weights nor experimental measurements for the transcript at
prediction time. Single-species training is the default for each species.

The [v3 weight release](https://github.com/openvax/orfdata/releases/tag/data-simple-te-v3-c765f17b584a-1)
provides checksummed weight archives for human (222 kB), mouse (196 kB) and
the joint fit (397 kB). Each file contains the model version, the full
training data revision and the ordered cell panels. These models estimate
relative translation efficiency. They have no calibration to protein copies per hour.

```python
from orfdata.translation_efficiency import load_simple_translation_efficiency

human = load_simple_translation_efficiency("human", download=True)
print(human.model_version, human.training_revision)
joint = load_simple_translation_efficiency(("human", "mouse"), download=True)
```

Use `download=True` to select the published fit. The default offline lookup
prefers a locally trained fit, then checks the cached published weights.
A damaged fit fails verification. Training and downloading use separate
stores. Fitting arbitrary rows in memory leaves `training_revision` unset.

```sh
python -m pip install orfdata
orfdata data fetch simple-translation-efficiency-weights-human
orfdata translation-efficiency predict --species human CCA ATGGCTTAG CCA --json
```

The `predict` command can also fetch the selected model with
`--download-weights`. To reproduce the fit locally, use

```sh
orfdata translation-efficiency download-training --species human
orfdata translation-efficiency train --species human
```

The short sequence demonstrates the interface. Use the complete spliced
5′ UTR, CDS including its stop, and 3′ UTR for analysis. Replace `human`
with `mouse` for the mouse fit. The optional `download-training` step
prefetches the inputs for offline training. The Python equivalents are
`download_translation_efficiency_training_data`, `train_simple_translation_efficiency` and
`predict_translation_efficiency(..., model="simple")`. Pass the fitted
model directly to the predictor for repeated calls.

```python
from orfdata.translation_efficiency import load_simple_translation_efficiency, load_translation_efficiency_training_data, simple_translation_efficiency_path

model = load_simple_translation_efficiency("human")
print(simple_translation_efficiency_path("human"))
rows = load_translation_efficiency_training_data("human")
print(model.predict(rows.head())[["mean_ln_translation_efficiency_residual", "K562", "HepG2"]])
```

The batch interface requires `transcript_id`, `tx_sequence`, `utr5_size`
and `cds_size`. Lengths are in nucleotides. The returned table preserves
input order and uses the transcript ID as index. These examples score training
rows. For validation, fit on a subset with `SimpleTranslationEfficiency.fit("human", rows[rows.fold != 0])`
and predict only the withheld rows. An in-memory fit leaves the standard
DataCache model untouched.

### Joint human and mouse training

```sh
orfdata translation-efficiency train --species human mouse
orfdata translation-efficiency predict --model joint --species mouse CCA ATGGCTTAG CCA --json
```

In Python, pass `("human", "mouse")` to `train_simple_translation_efficiency`, `load_simple_translation_efficiency`
or `simple_translation_efficiency_path`. Use `model.predict(rows, species="mouse")` for a batch.
`SimpleTranslationEfficiency.fit_tables({"human": human_rows, "mouse": mouse_rows})` fits in memory.

The joint model pools genes, adds a binary species indicator to the mean
regression and residual trees, and fits the cell corrections on each species'
own measurements. It returns only the requested species' panel. The species
indicator cannot separate experimental protocol from biological differences.
This model covers human and mouse. Transfer to a third species is unvalidated.

In an exploratory ten-fold comparison of the earlier v2 models we grouped genes linked by
[HCOP](https://www.genenames.org/download/hcop/tsv/) human–mouse orthology
or identical mRNA or protein sequences. On these grouped folds, mean squared
Pearson correlation for the direct mean prediction was 0.618 in human and
0.563 in mouse for separate fits and 0.614 and 0.563 for the joint fit.
This comparison uses different folds from the RiboNN benchmark below.

### Data and storage

The authors' [companion tables and gene folds](https://github.com/CenikLab/TE_classic_ML/tree/c765f17b584af88b9c2d0b09b31be573d1d0bca5/data)
contain one representative sequence per gene, versioned identifiers, region
lengths and measurements for 78 human and 68 mouse contexts. These matrices
differ in size from the cohorts in the paper. We check the independent fold
map, tissue order and measured row means, then apply the live RiboNN sequence
and length criteria. Of 11,153 human and 11,440 mouse rows, 10,712 and 11,142
respectively qualify. No imputed labels or RiboNN predictions enter training.

DataCache verifies file sizes and SHA-256 digests. The source files live under
`orfdata/translation/training` and the fitted models under
`orfdata/translation/simple` in the OpenVax cache. Set `cache_root` in Python
or `--cache-root` on the CLI to override the root. Each model store depends
on the species, source revision and pins, ordered cell names and training
recipe version. Recipe 3 stores the linear coefficients, split indices,
thresholds and leaf values in a pickle-free NumPy archive. Training checks
the exported trees against scikit-learn before publishing. Upgrading from
v2 reuses training data. Download the v3 weights or train once to create a new
fit. The new version keeps older archives out of the v3 feature layout.

The shared inventory lists both measured inputs, three published fits,
three local training targets and five precomputed prediction tables.
Inspecting it never triggers a fit or a download. Published entries show
weight sizes and local training entries show the total input size.
Use `data info` to see the installed model size and source checksums.

```sh
orfdata data list --kind translation-efficiency
orfdata data fetch translation-efficiency-training-human
orfdata data fetch simple-translation-efficiency-weights-human-mouse
orfdata data info simple-translation-efficiency-weights-human-mouse --json
orfdata data fetch simple-translation-efficiency-human-mouse
orfdata data info simple-translation-efficiency-human-mouse --json
orfdata data path simple-translation-efficiency-human-mouse
orfdata data status --kind translation-efficiency --verify
```

Training reuses a verified fit before accessing any inputs. Use `--force` or
`force=True` to refit. DataCache publishes a new generation only after the
model reloads successfully. Prediction reads a verified local fit offline,
even after the training inputs have been removed.

### Model and comparison with RiboNN

The 331 inputs describe region lengths and composition, upstream starts,
Kozak context, boundary sequences, codons and the encoded protein. Version 3
removes a duplicate log-transformed upstream AUG count that reduced the
effective ridge penalty for this column in v2. The joint model adds one
species indicator.
We regress each gene's mean over observed contexts on standardized features
with ridge penalty 10, then fit 125 depth-three trees to the residuals using
[scikit-learn histogram gradient boosting](https://scikit-learn.org/stable/modules/generated/sklearn.ensemble.HistGradientBoostingRegressor.html).
The learning rate is 0.07, the L2 penalty is 5, and leaves require 50 genes.
Early stopping is disabled.
For each cell, a ridge regression with penalty 100 learns the deviation from
the measured gene mean on rows with that cell's measurement. The predicted
cell score adds this correction to the predicted gene mean. The direct
`mean_ln_translation_efficiency_residual` estimate can differ from the average of the predicted cell scores.

The table reports the average of ten held-out squared Pearson correlations
on the companion folds. We reran the v3 single-species fits with scikit-learn
1.10.0 and retained the same held-out RiboNN predictions. For each test fold, the comparison uses only the
five [RiboNN checkpoints](https://zenodo.org/records/17258709) with that test
fold and the highest validation scores. For both models the mean rows average
predicted cell scores over the contexts observed for each test gene. The mask
is used only for evaluation.

| Target | Genes | Simple model r² | RiboNN r² |
| --- | ---: | ---: | ---: |
| Human mean over observed contexts | 10,712 | 0.643 | 0.622 |
| Mouse mean over observed contexts | 11,142 | 0.603 | 0.638 |
| K562 | 9,436 | 0.456 | 0.417 |
| HepG2 | 10,095 | 0.314 | 0.236 |
| K562 minus HepG2 | 9,151 | 0.398 | 0.345 |

The direct `mean_ln_translation_efficiency_residual` prediction available without an observation mask scored
0.620 in human and 0.567 in mouse. See the [fold-level results](https://github.com/openvax/orfdata/releases/download/data-simple-te-v3-c765f17b584a-1/benchmark.tsv).
Using the original 83-feature ridge baseline, pooled predictive R² (1 − SSE/SST)
was 0.564 and 0.502. These two metrics answer different questions.
In the earlier XGBoost experiment, adding microRNA site counts weighted
by ENCODE K562 and HepG2 profiles changed the fold-wise r² for the difference from 0.3978 to 0.3975, so
The simple model omits that extension.

Feature development reused the companion data, and the original checkpoint
training cohorts may differ. The results describe held-out genes in familiar
contexts. Independent studies and isoform-resolved targets are needed to
establish broader accuracy.

### What a sequence model would need

Compare a compact one-dimensional convolutional network on full spliced
inputs with this baseline on the same folds. Split by gene before training,
group orthologs for cross-species evaluation,
and reserve independent studies for validation. Report absolute error,
correlation and calibration by species and cell type. Gene-level supervision
alone cannot establish isoform-level accuracy. For that, evaluate within-gene
differences against [isoform-resolved polysome measurements](https://doi.org/10.7554/eLife.10921).
A native canine model needs matched canine RNA and ribosome profiles with
sample metadata, coverage and transcript assignments. Keep transferred scores
out of the experimental target set.
