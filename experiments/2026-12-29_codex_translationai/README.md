# Can TranslationAI recover known human translation starts?

29 December 2026 · ORFdata 0.88.0 · [#299](https://github.com/openvax/orfdata/issues/299)

**Decision** — Keep TranslationAI as an optional report. The pilot warrants a larger independent comparison before changing which start ORFdata selects. A model trained to recover an annotated coding start has a different objective from a reporter-based model of AUG context.

## Results

Each method ranked the same AUGs in the complete transcript. A second comparison ranked only AUGs upstream of the annotated coding start on transcripts with an upstream AUG in the catalogue. We counted a hit when the highest-scoring position matched the annotated coding start or, for the second comparison, any recorded upstream start. Exact ties went to the earliest position. A missing score could never win. A transcript with no scored candidates remained in the denominator.

| Method | Coding start, all 48 | Upstream start, all 24 | Coding start, test chromosomes | Upstream start, test chromosomes |
| --- | ---: | ---: | ---: | ---: |
| TranslationAI, five models | 48/48 | 22/24 | 15/15 | 5/5 |
| Scanning flux | 20/48 | 15/24 | 9/15 | 2/5 |
| TITER context | 18/48 | 8/24 | 6/15 | 1/5 |
| Kozak matching positions | 16/48 | 15/24 | 3/15 | 2/5 |
| Noderer reporter score | 2/48 | 14/24 | 0/15 | 2/5 |

[TranslationAI's evaluation split](https://pmc.ncbi.nlm.nih.gov/articles/PMC11244891/) used chromosomes 1, 3, 5, 7 and 9. I checked this split after the first run. Interpret the last two columns as a small exploratory subset. The other 33 genes lie on training chromosomes and may overlap with training. TITER had a scorable upstream AUG on 17/24 transcripts overall and 3/5 in the subset. Different context requirements matter here. Ten of the 15 test-chromosome transcripts had no catalogued upstream AUG.

The two comparisons answer different questions. Restricting the second to the 5′ leader uses the known coding start. It measures ranking within that region, not de novo detection of an upstream ORF. Score scales differ. These counts do not measure translation efficiency or the functional effect of a variant.

## Reporter and non-AUG controls

For the [MLH1 c.1A>G reporter](https://pmc.ncbi.nlm.nih.gov/articles/PMC4041856/), TranslationAI ranked c.103 (0.97979) above c.89 (0.00000023). Noderer, Kozak and scanning flux agreed on the ordering. TITER preferred c.89. The experiment used the curated transcript sequence and compared the two reported alternatives. A reporter result does not establish endogenous protein function.

For IFNGR2 c.1A>G, the existing control leaves the exact non-AUG start unresolved. TranslationAI assigned low scores to the GTG at c.1 and ACG at c.10. No exact-site accuracy was assigned. The comparison methods were evaluated on AUGs only. Neither control is in the 48-gene denominator.

## Inputs and reproduction

- The bundled human GENCODE Phase 1 catalogue bound to 5,804 Ensembl 115 transcripts using ORFdata's benchmark builder. Keep complete coding transcripts in the gene-grouped held-out split with an AUG coding start and unambiguous sequence. Sort by SHA-256 of transcript ID and take one transcript per gene, 24 with at least one recorded upstream AUG and 24 without. The additional controls come from [curated_controls.json](../../tests/data/initiation/curated_controls.json).
- [results.csv](results.csv) records gene and transcript IDs, sequence length and SHA-256, zero-based nucleotide offsets, candidate counts, panel, highest scoring sites and per-transcript elapsed seconds. Timing excludes weight loading, varies with laptop load and should not be used as a speed benchmark. [controls.txt](controls.txt) records the example checks and one-based control positions.
- The run used Python 3.12, PyEnsembl 2.48.7, NumPy 2.5.5, h5py 3.16.0, TensorFlow and tf-keras 2.21.0. Install this checkout with `python -m pip install -e '.[titer,translationai]'` and use the existing Ensembl 115 human cache. Set `ORFDATA_TITER_WEIGHTS_DIR` or use the pinned TITER cache.
- Read the [authors' terms](https://github.com/rnasys/TranslationAI/blob/920ff069ec8e33bfdb6b5ab1d7d496077b00d769/README.md) before obtaining their five [model files](https://github.com/rnasys/TranslationAI/tree/920ff069ec8e33bfdb6b5ab1d7d496077b00d769/translationai/models). The authors specify non-commercial use. The adapter checks each file against the [pinned digests](https://github.com/openvax/orfdata/blob/v0.88.0/orfdata/models/translationai.py). Also copy `query_seq.fa` and `query_seq_predTIS_0.1.txt` from the same revision's `translationai/examples` into the working directory alongside the weights. No weights are included in this repository.

From this experiment directory, use a scratch directory holding the seven files.

```sh
experiment="$PWD"
cd "$WORKING_DIRECTORY"
export TF_NUM_INTRAOP_THREADS=2 TF_NUM_INTEROP_THREADS=1 OMP_NUM_THREADS=1
python "$experiment/cases.py" > cases.json
python "$experiment/compare_models.py" > controls.txt
python "$experiment/summarize.py"
```

The comparison first checks the highest-scoring position and absolute score error below 0.000001 for the first five author examples. An independent preliminary pass and the final adapter produced the same top positions on all 48 transcripts. Before making a default change, repeat on a larger panel restricted to held-out chromosomes and use an independent set with experimentally resolved non-AUG starts.
