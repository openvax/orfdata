# Noderer 2014 model parameters

Adapted from William L. Noderer et al. (2014), [Quantitative analysis of mammalian translation initiation sites by FACS-seq](https://doi.org/10.15252/msb.20145136), Molecular Systems Biology 10, [Supplementary Table S2](https://static-content.springer.com/esm/art%3A10.15252%2Fmsb.20145136/MediaObjects/44320_2014_BFMSB145136_MOESM3_ESM.txt). The table and this lossless reordering are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Run `python tools/pack_noderer.py Table-S2.txt orfdata/data/initiation/noderer2014.bin`
on the original download. The command verifies SHA-256
`8454e92fab485327af1d53a7bbbe6d088ae00197f001987e58cfea58114e2d9a`.
It removes the text headings and invariant AUG, sorts the eight flanking
bases in A,C,G,U order, and encodes the published estimate, lower and upper
95% bounds as three unsigned bytes per context. No values are rescaled.
These predictions are for a mammalian reporter system. They cannot establish
endogenous initiation or protein expression.
