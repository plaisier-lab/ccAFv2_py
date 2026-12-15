# ccAFv2: Cell cycle classifier for Python and scanpy

![U5 hNSC cell cycle and unit circle mapping](https://plaisier-lab.github.io/ccafv2_R/images/logo.png?raw=True)

This repository contains the Python package for the cell cycle classifier ccAFv2. The input is single-cell, single-nucleus, or spatial RNA-seq data. ccAFv2 classifies six cell cycle states (G1, Late G1, S, S/G2, G2/M, and M/Early G1) plus a quiescent-like Neural G0 state, and a tunable threshold lets you filter out less certain classifications. The package runs ccAFv2 within [scanpy](https://scanpy.readthedocs.io/en/stable/) analysis workflows. We provide examples of how to install ccAFv2, run it on scanpy AnnData objects, and plot and use the results.

Installation instructions are below. For the API reference, tutorials, and more details, see our documentation: [https://plaisier-lab.github.io/ccAFv2_py/](https://plaisier-lab.github.io/ccAFv2_py/)

## Install

### Dependencies

#### C compiler

The **ccAFv2** neural network and its weights have been compiled into C code, so you don't need to install the PyTorch deep learning framework to run the classifier. As a result, installing from source requires a C compiler. You can install one for your operating system as follows:
- **Linux**: `sudo apt install build-essential python3-dev` (Debian/Ubuntu) or `sudo dnf install gcc python3-devel` (Fedora/RHEL)
- **macOS**: `xcode-select --install`
- **Windows**: [Microsoft C++ Build Tools](https://visualstudio.microsoft.com/visual-cpp-build-tools/) (select the "Desktop development with C++" workload)

#### Python dependencies

ccAFv2 requires Python 3.9 or later and the following six Python packages:
1. [numpy](https://numpy.org/) ([install](https://numpy.org/install/))
2. [pandas](https://pandas.pydata.org/) ([install](https://pandas.pydata.org/docs/getting_started/install.html))
3. [scipy](https://scipy.org/) ([install](https://scipy.org/install/))
4. [scanpy](https://scanpy.readthedocs.io/en/stable/) ([install](https://scanpy.readthedocs.io/en/stable/installation.html))
5. [anndata](https://anndata.scverse.org/en/stable/) ([install](https://anndata.scverse.org/en/stable/installation.html))
6. [matplotlib](https://matplotlib.org/stable/) ([install](https://matplotlib.org/stable/install/index.html))

pip installs these automatically when you install ccAFv2.

### Installing ccAFv2

Install ccAFv2 from PyPI:

```sh
pip install ccAFv2
```

Or install the latest version directly from GitHub:

```sh
pip install git+https://github.com/plaisier-lab/ccAFv2_py.git
```

## Maintainers

For issues or comments, please contact [Chris Plaisier, PhD](mailto:plaisier@asu.edu).

For other packages from the Plaisier Lab, see [@plaisier-lab](https://github.com/plaisier-lab).

## Contributing

Feel free to dive in! [Open an issue](https://github.com/plaisier-lab/ccAFv2_py/issues/new) or submit a pull request.

## Citation

1. **Citation for ccAFv2 (version 2)**:

[Classifying cell cycle states and a quiescent-like G0 state using single-cell transcriptomics.](https://doi.org/10.1101/2024.04.16.589816) Samantha A. O'Connor, Leonor Garcia, Anoop P. Patel, Benjamin B. Bartelle, Jean-Philippe Hugnot, Patrick J. Paddison, Christopher L. Plaisier. bioRxiv [Preprint]. 2024 Apr 20:2024.04.16.589816. doi: [10.1101/2024.04.16.589816](https://doi.org/10.1101/2024.04.16.589816). PMID: [38659838](https://pubmed.ncbi.nlm.nih.gov/38659838/)

2. **Citation for ccAF (version 1)**:

[Neural G0: a quiescent-like state found in neuroepithelial-derived cells and glioma.](https://www.embopress.org/doi/full/10.15252/msb.20209522) Samantha A. O'Connor, Heather M. Feldman, Chad M. Toledo, Sonali Arora, Pia Hoellerbauer, Philip Corrin, Lucas Carter, Megan Kufeld, Hamid Bolouri, Ryan Basom, Jeffrey Delrow, Jose L. McFaline-Figueroa, Cole Trapnell, Steven M. Pollard, Anoop Patel, Patrick J. Paddison, Christopher L. Plaisier. Mol Syst Biol. 2021 Jun;17(6):e9522. doi: [10.15252/msb.20209522](https://doi.org/10.15252/msb.20209522). PMID: [34101353](https://pubmed.ncbi.nlm.nih.gov/34101353/)
