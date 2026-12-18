# ccAFv2: Cell cycle classifier for Python and scanpy

![U5 hNSC cell cycle and unit circle mapping](https://plaisier-lab.github.io/ccafv2_R/images/logo.png?raw=True)

**ccAFv2** is a high-resolution classifier that identifies cell cycle states in single-cell RNA-seq (scRNA-seq) data. It was trained on human neural stem cells and classifies six cell cycle states (G1, Late G1, S, S/G2, G2/M, and M/Early G1) plus a quiescent-like Neural G0 state. A tunable threshold lets you filter out less certain classifications. ccAFv2 outperforms existing methods while resolving more cell cycle states.

Key applications of ccAFv2:
- Identify cell cycle states in diverse cell types and germ layers.
- Classify single-cell, single-nucleus, and spatial transcriptomics data across species.
- Regress out cell cycle expression patterns to reveal other biological signals.
- Use it as an [R package](https://github.com/plaisier-lab/ccAFv2_R) (Seurat integration) or a [Python package](https://pypi.org/project/ccAFv2/) (scanpy integration).

This is the documentation for the Python package, which runs ccAFv2 within [scanpy](https://scanpy.readthedocs.io/en/stable/) analysis workflows. The input is single-cell, single-nucleus, or spatial RNA-seq data. The pages below show how to install ccAFv2, run it on scanpy AnnData objects, and plot and use the results.

```{toctree}
:maxdepth: 2
:caption: Contents:

About.md
Install.md
Tutorials.md

apidocs/index
```

## Maintainers

For issues or comments, please contact [Christopher Plaisier, PhD](mailto:plaisier@asu.edu).

For other scRNA-seq packages from the Plaisier Lab, see [@plaisier-lab](https://github.com/plaisier-lab).

## Contributing

Feel free to dive in! [Open an issue](https://github.com/plaisier-lab/ccAFv2_py/issues/new) or submit a pull request.

## Citation

1. **Citation for ccAFv2 (version 2)**:

[Classifying cell cycle states and a quiescent-like G0 state using single-cell transcriptomics.](https://doi.org/10.1101/2024.04.16.589816) Samantha A. O'Connor, Leonor Garcia, Anoop P. Patel, Benjamin B. Bartelle, Jean-Philippe Hugnot, Patrick J. Paddison, Christopher L. Plaisier. bioRxiv [Preprint]. 2024 Apr 20:2024.04.16.589816. doi: [10.1101/2024.04.16.589816](https://doi.org/10.1101/2024.04.16.589816). PMID: [38659838](https://pubmed.ncbi.nlm.nih.gov/38659838/)

2. **Citation for ccAF (version 1)**:

[Neural G0: a quiescent-like state found in neuroepithelial-derived cells and glioma.](https://www.embopress.org/doi/full/10.15252/msb.20209522) Samantha A. O'Connor, Heather M. Feldman, Chad M. Toledo, Sonali Arora, Pia Hoellerbauer, Philip Corrin, Lucas Carter, Megan Kufeld, Hamid Bolouri, Ryan Basom, Jeffrey Delrow, Jose L. McFaline-Figueroa, Cole Trapnell, Steven M. Pollard, Anoop Patel, Patrick J. Paddison, Christopher L. Plaisier. Mol Syst Biol. 2021 Jun;17(6):e9522. doi: [10.15252/msb.20209522](https://doi.org/10.15252/msb.20209522). PMID: [34101353](https://pubmed.ncbi.nlm.nih.gov/34101353/)
