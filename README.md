# ccAFv2: Cell cycle classifier for Python and scanpy

![U5 hNSC cell cycle and unit circle mapping](https://plaisier-lab.github.io/ccafv2_R/images/logo.png?raw=True)

This repository is for the Python package for the cell cycle classifier ccAFv2. The input for the ccAFv2 classifier is single cell, nuclei, or spatial RNA-seq data.  The features of this classifier are that it classifies six cell cycle states (G1, Late G1, S, S/G2, G2/M, and M/Early G1) and a quiescent-like G0 state, and it incorporates a tunable parameter to filter out less certain classifications. This package is implemented in Python so that it can be used in [scanpy](https://scanpy.readthedocs.io/en/stable/) analysis workflows. We provide examples of how to install, run ccAFv2 on scanpy objects (sc/snRNA-seq), and plot and use results.

Installation descriptions are given below, for the API, tutorials, and more details please take a look at our documenation:  [https://plaisier-lab.github.io/ccafv2_py/](https://plaisier-lab.github.io/ccAFv2_py/)

## Install

### Dependencies

The **ccAFv2** underlying weights and neural network model has been compiled into C code to remove the dependency on installing PyTorch deep learning tool to run the classifier. However, this means that installation requires a C compiler. You can install a C compiler for your operating system using:
- **Linux** - `sudo apt install build-essential python3-dev` (Debian/Ubuntu) or `sudo dnf install gcc python3-devel`
- **macOS** - `xcode-select --install`
- **Windows** - [Microsoft C++ Build Tools] ("Desktop development with C++")

#### Python dependencies
Additionally, using ccAFv2 requires Python greater than or equal to version 3.9, and six Python pacakge dependencies that must be met to classify cell cycle states:
1. [numpy](https://numpy.org/) - ([install](https://numpy.org/install/))
2. [pandas](https://pandas.pydata.org/) - ([install](https://pandas.pydata.org/docs/getting_started/install.html))
3. [scipy](https://www.scipy.org/index.html) - ([install](https://www.scipy.org/install.html))
4. [scanpy](https://scanpy.readthedocs.io/en/latest/) - ([install](https://scanpy.readthedocs.io/en/latest/installation.html))
5. [anndata](https://anndata.scverse.org/en/stable/) - ([intsall](https://anndata.scverse.org/en/stable/installation.html))
6. [matplotlib](https://matplotlib.org/stable/) - ([install](https://matplotlib.org/stable/#install))

### Installation of ccAF classifier
The ccAFv2 classifier can be installed from PyPI using:

```sh
pip install ccAFv2
```

Or from github using:

```sh
pip install git+https://github.com/plaisier-lab/ccAFv2_py.git
```

## Maintainers

For issues or comments please contact:  [Chris Plaisier, PhD](mailto:plaisier@asu.edu)

And for other great packages from the Plaisier Lab please check here:  [@plaisier-lab](https://github.com/plaisier-lab).

## Contributing

Feel free to dive in! [Open an issue](https://github.com/plaisier-lab/ccAFv2_R/issues/new) or submit PRs.

## Citation

1. **Citation for ccAFv2 (version 2)**:

[Classifying cell cycle states and a quiescent-like G0 state using single-cell transcriptomics](https://doi.org/10.1101/2024.04.16.589816) Samantha A. O’Connor, Leonor Garcia, Anoop P. Patel, Benjamin B. Bartelle, Jean-Philippe Hugnot, Patrick J. Paddison, Christopher L. Plaisier. bioRxiv [Preprint]. 2024 Apr 20:2024.04.16.589816. doi: [10.1101/2024.04.16.589816](https://doi.org/10.1101/2024.04.16.589816). PMID: [38659838](https://pubmed.ncbi.nlm.nih.gov/38659838/) 

2. **Citation for ccAF (version 1)**:

[Neural G0: a quiescent-like state found in neuroepithelial-derived cells and glioma.](https://www.embopress.org/doi/full/10.15252/msb.20209522) Samantha A. O'Connor, Heather M. Feldman, Chad M. Toledo, Sonali Arora, Pia Hoellerbauer, Philip Corrin, Lucas Carter, Megan Kufeld, Hamid Bolouri, Ryan Basom, Jeffrey Delrow, Jose L. McFaline-Figueroa, Cole Trapnell, Steven M. Pollard, Anoop Patel, Patrick J. Paddison, Christopher L. Plaisier.  Mol Syst Biol. 2021 Jun;17(6):e9522. doi: [10.15252/msb.20209522](https://doi.org/10.15252/msb.20209522). PMID: [34101353](https://pubmed.ncbi.nlm.nih.gov/34101353/)

