# Install

## Dependencies

### C compiler

The **ccAFv2** neural network and its weights have been compiled into C code, so you don't need to install the PyTorch deep learning framework to run the classifier. As a result, installing from source requires a C compiler. You can install one for your operating system as follows:
- **Linux**: `sudo apt install build-essential python3-dev` (Debian/Ubuntu) or `sudo dnf install gcc python3-devel` (Fedora/RHEL)
- **macOS**: `xcode-select --install`
- **Windows**: [Microsoft C++ Build Tools](https://visualstudio.microsoft.com/visual-cpp-build-tools/) (select the "Desktop development with C++" workload)

### Python dependencies

ccAFv2 requires Python 3.9 or later and the following six Python packages:
1. [numpy](https://numpy.org/) ([install](https://numpy.org/install/))
2. [pandas](https://pandas.pydata.org/) ([install](https://pandas.pydata.org/docs/getting_started/install.html))
3. [scipy](https://scipy.org/) ([install](https://scipy.org/install/))
4. [scanpy](https://scanpy.readthedocs.io/en/stable/) ([install](https://scanpy.readthedocs.io/en/stable/installation.html))
5. [anndata](https://anndata.scverse.org/en/stable/) ([install](https://anndata.scverse.org/en/stable/installation.html))
6. [matplotlib](https://matplotlib.org/stable/) ([install](https://matplotlib.org/stable/install/index.html))

pip installs these automatically when you install ccAFv2.

## Installing ccAFv2

Install ccAFv2 from PyPI:

```sh
pip install ccAFv2
```

Or install the latest version directly from GitHub:

```sh
pip install git+https://github.com/plaisier-lab/ccAFv2_py.git
```

## Setting up a Docker container

To run ccAFv2 in Docker, first [install Docker](https://docs.docker.com/get-docker/). Then, from the command line, pull a Miniconda image:

```sh
docker pull anaconda/miniconda
```

Start the container, replacing `<path to scRNA-seq data directory>` with the directory that contains the scRNA-seq data you want to classify:

```sh
docker run -it -v '<path to scRNA-seq data directory>:/files' anaconda/miniconda
```

This starts the container in interactive mode and leaves you at a command prompt. Install git and a C compiler:

```sh
apt-get update
apt-get install -y git build-essential
```

Then install ccAFv2:

```sh
pip install git+https://github.com/plaisier-lab/ccAFv2_py.git
```

You're now ready to run ccAFv2 on your data in the `/files` directory.
