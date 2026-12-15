# Install

## Dependencies

The **ccAFv2** underlying weights and neural network model has been compiled into C code to remove the dependency on installing PyTorch deep learning tool to run the classifier. However, this means that installation requires a C compiler. You can install a C compiler for your operating system using:
- **Linux** - `sudo apt install build-essential python3-dev` (Debian/Ubuntu) or `sudo dnf install gcc python3-devel`
- **macOS** - `xcode-select --install`
- **Windows** - [Microsoft C++ Build Tools] ("Desktop development with C++")

### Python dependencies
Additionally, using ccAFv2 requires Python greater than or equal to version 3.9, and six Python pacakge dependencies that must be met to classify cell cycle states:
1. [numpy](https://numpy.org/) - ([install](https://numpy.org/install/))
2. [pandas](https://pandas.pydata.org/) - ([install](https://pandas.pydata.org/docs/getting_started/install.html))
3. [scipy](https://www.scipy.org/index.html) - ([install](https://www.scipy.org/install.html))
4. [scanpy](https://scanpy.readthedocs.io/en/latest/) - ([install](https://scanpy.readthedocs.io/en/latest/installation.html))
5. [anndata](https://anndata.scverse.org/en/stable/) - ([intsall](https://anndata.scverse.org/en/stable/installation.html))
6. [matplotlib](https://matplotlib.org/stable/) - ([install](https://matplotlib.org/stable/#install))

## Installation of ccAF classifier
The ccAFv2 classifier can be installed from PyPI using:

```sh
pip install ccAFv2
```

Or directly from github using:


```sh
pip install git+https://github.com/plaisier-lab/ccAFv2_py.git
```


## Setting up a Docker image

If you want to use Docker to run ccAFv2 please follow the recipe below. First, please [install Docker](https://docs.docker.com/get-docker/) and then from the command line run:

```sh
docker pull anaconda/miniconda
```

Then run the Docker container using the following command (replace <path to scRNA-seq profiles directory> with the directory where you have the scRNA-seq data to be classified):

```sh
docker run -it -v '<path to scRNA-seq profiles directory>:/files' anaconda/miniconda
```

This will start the Docker container in interactive mode and will leave you at a command prompt. Then install git and the C compilers.

```sh
apt-get update
apt-get install git
apt-get install build-essential
```

Install ccAFv2:

```sh
pip install git+https://github.com/plaisier-lab/ccAFv2_py.git
```

Then you are ready to apply ccAFv2 to your data in the `/files` directory.
