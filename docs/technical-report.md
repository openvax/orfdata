# Predicted translation efficiency of spliced mRNA

Technical report for orfdata 0.82.0, 2026-12-27. [Prediction release 2026.12.27](https://github.com/openvax/orfdata/releases/tag/data-translation-ensembl115-1).

Translation efficiency (TE) describes how much ribosome occupancy a transcript
has relative to its RNA abundance. [Zheng et al.](https://doi.org/10.1038/s41587-025-02712-x)
trained RiboNN on residuals from a compositional regression of matched
ribosome profiling and RNA sequencing counts. The output is a relative score.
It has no direct conversion to proteins produced per RNA molecule, an absolute
translation rate or a raw log2 count ratio.

Each row carries `modality="predicted"`. The [measurements](measurements.md)
and [paired assay ratios](pairing.md) remain separate. A TE prediction adds no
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
from orfdata import load_translation_table

te = load_translation_table(
    species="mouse", assembly="GRCm39", ensembl_release=115, download=True
)
canonical = te.canonical("ENSMUSG00000095041")
other = te.lookup("ENSMUST00000179505.8")
print(canonical["mean_predicted_te"], other["mean_predicted_te"])
# Approximately 0.318 and 0.708. Both coding sequences are 441 nt long.
```

`download=True` permits [DataCache](https://github.com/openvax/datacache) to
fetch the selected file. Omitting it requires a verified local installation.
`orfdata translation list --json` lists file sizes, SHA-256 hashes and source
pins. Use `path=` for a local Parquet with an independently trusted origin.
The loader checks the requested reference against every row.

```sh
orfdata translation query --species human --assembly GRCh38 --release 115 \
    --transcript-id ENST00000290219.11 --tissues --download --json
orfdata translation query --species dog --assembly ROS_Cfam_1.0 --release 115 \
    --transcript-id ENSCAFT00845001724 --download --json
```

The key is **species, assembly, Ensembl release and transcript ID**. Within
one table `te.frame` is a pandas DataFrame indexed by unversioned transcript ID.
A version supplied to `lookup` must match `transcript_version`. Unknown IDs
raise `KeyError`. An existing row can have a null `mean_predicted_te` and an
`unavailable_reason`. A canonical lookup uses only the GTF's
`Ensembl_canonical` tag, even when that transcript lacks a score.

For downstream expression analyses, retain the distinct isoforms encoding
each peptide, count each transcript once, and report the expression that has
no matching score. Multiplying transcripts per million by
`2 ** (alpha * mean_predicted_te)` is a weighting hypothesis. Estimate and
validate the coefficient on independent data before interpreting the result.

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
`std_predicted_te` describes population spread across native cell types.
It is unrelated to uncertainty across model fits. Use `include_tissues=True`
to retrieve the individual `te_*` columns. The dog table records both source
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

## Score a supplied transcript

For live inference install `orfdata[ribonn]` and check the separate
[Sanofi model weight terms](https://github.com/Sanofi-Public/RiboNN/blob/main/MODEL%20WEIGHTS%20LICENSE.txt).
Authorized users can supply the original `weights.zip` via `weights=`,
`ORFDATA_RIBONN_WEIGHTS` or the CLI's `--weights`. The explicit
`download_ribonn_weights()` function and `--download-weights` option fetch and
verify the archive. The package and data release contain no model weights.

```python
from orfdata import predict_translation_efficiency

def score_transcript(tx, weights):
    return predict_translation_efficiency(
        tx.five_prime_utr_sequence, tx.coding_sequence, tx.three_prime_utr_sequence,
        species=tx.genome.species, weights=weights
    )
```

For batches, `orfdata.translation.RiboNN` accepts an archive, native model name
and device. Its `predict` method consumes bounded batches of normalized DNA,
CDS start and exclusive end tuples. Check `ribonn_exclusion` before batching.
Reassemble results by versioned transcript ID and verify input and output sets
before joining.

The optional `OrthrusTE` adapter takes a loaded six-track
[Orthrus encoder](https://github.com/bowang-lab/Orthrus) and a fitted TE
regressor. Supply explicit zero-based junction offsets, with each offset
pointing to the first base of the next exon. An empty tuple means one exon.
The `UTRLMTE` adapter uses a caller-loaded [UTR-LM](https://github.com/a96123155/UTR-LM)
cell-line TE head on the 5′ UTR alone. Both require checkpoint identification
and target units. Pass the adapter as `model=`. Neither a pretrained embedding
nor a mean ribosome load head alone provides a TE prediction. These adapters
have input-contract tests only. No fitted heads ship with orfdata.

## Sequence features

```sh
orfdata translation features AUGUAACCA AUGGCUUAG CCA --json
```

`translation_features` accepts a `TranscriptInput`, including one obtained from
`orfdata.models.normalize_transcript_input` or `orfdata.translation.spliced_transcript`.
`n_uaug` counts upstream AUGs and `n_uorf` counts those with an in-frame stop
fully inside the 5′ UTR. An absent or ambiguous leader gives null counts.
`kozak_matches` counts the two [Kozak preferences](https://doi.org/10.1016/0092-8674(86)90762-2)
at −3 and +4 only when both positions and AUG are observed.
`orfdata[viennarna]` and `fold=True` (CLI `--fold`) enable
[ViennaRNA](https://www.tbi.univie.ac.at/RNA/) minimum free energies in kcal/mol.
The release uses ViennaRNA 2.8.0 defaults on the first 60 bases of the leader
and on −30 through +30 around AUG, with A at +1. Partial windows stay null.

## Training a separate model from measured TE

We can train a baseline without processing raw reads or using pretrained
weights. Supplementary Tables 1 and 2 of the [published study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12323635/)
summarize 1,076 human and 835 mouse matched datasets as 10,348 human genes
across 78 cell types and 10,870 mouse genes across 68. For a replication,
retain the authors' representative transcript for each gene, its version,
sequence and CDS boundaries. Mask missing cell-type targets.

### Measured performance of a small baseline

The authors' [companion data](https://github.com/CenikLab/TE_classic_ML/tree/c765f17b584af88b9c2d0b09b31be573d1d0bca5/data)
include spliced sequences, region lengths, versioned IDs, measured TE by
cell type, the mean over observed cell types and ten fold assignments. The
two files with missing values retained are tab-separated despite their
`.csv` extension. Their cohorts are larger than the published RiboNN cohorts,
so the following exploratory results cannot establish parity with RiboNN.

| Species | Input genes | Eligible genes | Lengths only R² | All features R² | All features MAE |
|---|---:|---:|---:|---:|---:|
| Human | 11,153 | 10,712 | 0.349 | 0.564 | 0.349 |
| Mouse | 11,440 | 11,142 | 0.256 | 0.502 | 0.340 |

We applied the live RiboNN input exclusions to the original sequences and
fit separate ridge regressions per species. Each gene contributes one row.
The first three inputs are log-transformed region lengths. The remaining
80 describe upstream starts, Kozak context, base composition by region
and in-frame codon frequencies including the stop. Standardization uses
only the training folds. R² and mean absolute error (MAE) use the pooled
held-out predictions for `mean_te`. The released reference tables continue
to use RiboNN.

### Reproduce the baseline on CPU

```python
from collections import Counter
from itertools import product

import numpy as np
import pandas as pd
from datacache import fetch_file
from orfdata.translation import ribonn_exclusion, spliced_transcript, translation_features

source = "https://raw.githubusercontent.com/CenikLab/TE_classic_ML/c765f17b584af88b9c2d0b09b31be573d1d0bca5/data/"
datasets = {
    "human": ("data_with_human_TE_cellline_all_NA_plain.csv",
              "7cc44feaad8889db66690857b00b30ce3249afe5530085011d2896493e95c490"),
    "mouse": ("data_with_mouse_TE_cellline_all_plain_NA.csv",
              "5610329c86532cbe9e948c5a397213dbb322a8329a2d604df49c263328bfd346"),
}
codons = ["".join(bases) for bases in product("ACGT", repeat=3)]

for species, (name, digest) in datasets.items():
    path = fetch_file(source + name, subdir="orfdata/translation/CenikLab-c765f17b",
                      expected_sha256=digest, timeout=60)
    data = pd.read_csv(path, sep="\t")
    assert data.gene_id.str.split(".").str[0].is_unique
    assert data.groupby("tx_sequence").fold.nunique().max() == 1
    assert np.allclose(data.mean_te, data.filter(like="bio_source_").mean(axis=1))
    rows, targets, folds = [], [], []
    for row in data.itertuples():
        seq = row.tx_sequence
        start, end = row.utr5_size, row.utr5_size + row.cds_size
        if ribonn_exclusion(seq, start, end, species):
            continue
        regions = seq[:start], seq[start:end], seq[end:]
        f = translation_features(spliced_transcript(*regions))
        counts = Counter(seq[i:i+3] for i in range(start, end, 3))
        x = [np.log1p(len(region)) for region in regions]
        x.extend([np.log1p(f.n_uaug), np.log1p(f.n_uorf),
                  int(f.kozak_matches is None), f.kozak_matches or 0])
        x.extend(r.count(b) / max(1, len(r)) for r in regions for b in "ACGT")
        x.extend(counts[c] / (row.cds_size // 3) for c in codons)
        rows.append(x)
        targets.append(row.mean_te)
        folds.append(row.fold)
    X, y, fold_ids = map(np.asarray, (rows, targets, folds))
    for k in (3, X.shape[1]):
        pred = np.full(len(y), np.nan)
        for fold in range(10):
            test = fold_ids == fold
            train = X[~test, :k]
            scale = train.std(axis=0)
            scale[scale == 0] = 1
            z = (X[:, :k] - train.mean(axis=0)) / scale
            mean = y[~test].mean()
            weights = np.linalg.solve(z[~test].T @ z[~test] + 10 * np.eye(k),
                                      z[~test].T @ (y[~test] - mean))
            pred[test] = mean + z[test] @ weights
        assert np.isfinite(pred).all()
        r2 = 1 - np.sum((pred - y) ** 2) / np.sum((y - y.mean()) ** 2)
        print(species, len(y), k, r2, np.mean(abs(pred - y)))
```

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
