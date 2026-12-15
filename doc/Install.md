# Install

## Dependencies
There are four dependencies that must be met for ccAF to classify cell cycle states:
1. [numpy](https://numpy.org/) - ([install](https://numpy.org/install/))
2. [scipy](https://www.scipy.org/index.html) - ([install](https://www.scipy.org/install.html))
3. [scanpy](https://scanpy.readthedocs.io/en/latest/) - ([install](https://scanpy.readthedocs.io/en/latest/installation.html))

## Installation of ccAF classifier
The ccAFv2 classifier can be installed with the following command:

```sh
pip install git+https://github.com/plaisier-lab/ccAFv2_py.git
```

## Setting up a Docker image

We facilitate the use of ccAFv2 by providing code for creating a Docker container which has all the dependencies and libraries required to run the ccAFv2 classifier. First, please [install Docker](https://docs.docker.com/get-docker/) and then from the command line run:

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

You will then want to change directory to where you have your scRNA-seq or trasncriptome profiling data.

