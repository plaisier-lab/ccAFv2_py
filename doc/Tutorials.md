# Tutorials

## Classifying human nerual stems cells at 8 post conception weeks

### Input for classification

It is expected that the input for the ccAFv2 classifier will be a scanpy AnnData object that has been thorougly quality controlled. Is is preferred that the data in the object be SCTransformed; however, the standard approach for normalization only applies to the highly variable genes. This can exclude genes needed for the accurate classification of the cell cycle. During the running of the ccAFv2 classifier it will tell you how many genes overlap with the classifier marker genes.

### Test data

The human neural stem cells (hNSCs) from a human fetus 8 post-conception weeks (PCW8) [(Zeng et al., 2023)](https://pubmed-ncbi-nlm-nih-gov.ezproxy1.lib.asu.edu/37192616/) is available for use as a testing dataset:
- [PCW8 hNSCs h5ad file](https://zenodo.org/records/10968634/files/W8-1_normalized_ensembl.h5ad?download=1)

Download this file and place it into the directory in which you wish to run the ccAFv2 tutorial below. This data has been QC'd and normalized using SCTransform in Seurat following our best practices [here](https://github.com/plaisier-lab/ccafv2_R/blob/main/README.md#input-for-classification).

### Cell cycle classification

Classification is as easy as two lines that can be added to any Seurat workflow. First the library must be loaded and then the PredictCellCycle function is run:

```python
# Load packages
import pandas as pd
import scanpy as sc
import ccAFv2

# Load up test dataset
pwc8_scdata = sc.io.read_h5ad('W8-1_normalized_ensembl.h5ad')

# Run ccAFv2 to predict cell labels
pcw8_scdata = ccAFv2.predict_labels(pwc8_scdata , species='human', gene_id='ensembl')
```
When the classifier is running it should look something like this:

```python
Running ccAFv2:
    Preparing data for classification...
    Marker genes present in this dataset: 845
    Missing marker genes in this dataset: 16
    The number of projection genes found in the new data is 496.
  Predicting cell cycle state probabilities...
  Choosing cell cycle state...
Done.
```

It is important to look at how many marker genes were present in the dataset. We found that when less than 689 marker genes (or 80%) were found in the dataset that this led significantly less accurate predictions.

The number of projection genes relates to the genes used to project the cells into the 10 bins of the unit circle. There are 500 genes in total, and again we want to keep that as high as possible.

The `species` and `gene_id` format can be modified to predict datasets from either human or mouse, and with ensembl or gene symbols. The configuration desired is specified in the parameterization of the `predict_labels` function:

```python
ccAFv2.predict_labels(scanpy_obj,
                      species='human',
                      gene_id='ensembl')
```
- **scanpy_obj**: a scanpy object must be supplied to classify, no default
- **species**: from which species did the samples originate, either 'human' or 'mouse', defaults to 'human'
- **gene_id**: what type of gene ID is used, either 'ensembl' or 'symbol', defaults to 'ensembl'

### Cell cycle classification results

The results of the cell cycle classification are stored in the obs Pandas DataFrame as both calibrated likelihoods for each cell cycle state and the final celly cycle state call for every cell. Which looks like:

```python
>>> pcw8_ccAFv2.obs
                            Unnamed..0 week_stage  cell_type  ...    M/Early G1         S          S/G2
AAACCTGTCAGTTCGA-1-1-0-0-0      314182       W8-1          7  ...  4.646067e-05  0.020724  6.685681e-04
AAACCTGTCTCTTATG-1-1-0-0-0      314186       W8-1         16  ...  2.332164e-03  0.206494  1.643907e-02
AAACGGGAGGGTCTCC-1-1-0-0-0      314192       W8-1         12  ...  4.232478e-12  0.000396  2.213289e-03
AAACGGGGTTCGAATC-1-1-0-0-0      314202       W8-1          7  ...  1.605157e-09  0.000592  1.790275e-05
AAACGGGGTTCGCGAC-1-1-0-0-0      314203       W8-1          7  ...  7.375730e-10  0.000202  3.676856e-05
...                                ...        ...        ...  ...           ...       ...           ...
TTTATGCGTTGTCGCG-3-1-0-0-0      344534       W8-1          2  ...  1.458167e-15  0.000224  8.214408e-07
TTTGCGCGTCAAGCGA-3-1-0-0-0      344574       W8-1         16  ...  4.671195e-08  0.004149  1.093070e-02
TTTGGTTAGTCAAGGC-3-1-0-0-0      344585       W8-1         12  ...  4.312795e-10  0.001048  1.649916e-03
TTTGGTTCAGTAAGAT-3-1-0-0-0      344589       W8-1         16  ...  4.337755e-09  0.000541  1.008446e-03
TTTGGTTGTGGACGAT-3-1-0-0-0      344598       W8-1         16  ...  5.779889e-08  0.974737  3.200939e-03

[2562 rows x 32 columns]
```

Or we can specifically request the ccAFv2 calls with the following:

```python
>>> pcw8_ccAFv2.obs['ccAFv2']

AAACCTGTCAGTTCGA-1-1-0-0-0           G1
AAACCTGTCTCTTATG-1-1-0-0-0           G1
AAACGGGAGGGTCTCC-1-1-0-0-0    Neural G0
AAACGGGGTTCGAATC-1-1-0-0-0           G1
AAACGGGGTTCGCGAC-1-1-0-0-0           G1
                                ...
TTTATGCGTTGTCGCG-3-1-0-0-0         G2/M
TTTGCGCGTCAAGCGA-3-1-0-0-0    Neural G0
TTTGGTTAGTCAAGGC-3-1-0-0-0           G1
TTTGGTTCAGTAAGAT-3-1-0-0-0           G1
TTTGGTTGTGGACGAT-3-1-0-0-0            S
Name: ccAFv2, Length: 2562, dtype: category
Categories (8, str): ['Neural G0' < 'G1' < 'Late G1' < 'S' < 'S/G2' < 'G2/M' <
                      'M/Early G1' < 'Unknown']
```

### Plotting cell cycle states

We provide plotting functions that colorize the cell cycle states in the way used in our manuscripts. We strongly suggest using these functions when plotting if possible.

#### Plotting a UMAP with cell cycle states

Plotting cells using their first two dimensions from a dimensionality reduction method (e.g., PCA, tSNE, or UMAP) is a common way to represent single cell or nuclei RNA-seq data. Below we provide code to plot the cells colorized based on their called cell cycle state.

```python
# Plot UMAP of U5 hNSCs
ccAFv2.plot_UMAP(pcw8_ccAFv2, fig_save_path='ccAFv2_UMAP_PCW8.pdf')
```

In the figures folder you will find the PDF 'umapccAFv2_UMAP_PCW8.pdf'. Below is the UMAP for the hNSCs from a human fetus 8 weeks post-conception colorized using the cell cycle states. The expected flow of the cell cycle states can be seen in the UMAP.

![UMAP DimPlot colorized with ccAFv2 cell cycle states](https://github.com/plaisier-lab/ccAFv2_py/blob/main/doc/figs/ccAFv2_UMAP_PCW8.jpg?raw=true)

#### Plotting the cell cycle states on a unit circle

Plotting cells using their theta position allows us to see where a cell would map on the unit circle. Below we provide code to plot the cells colorized based on their called cell cycle state.

```python
# Plot cells on unit circle colorized by ccAFv2 calls
ccAFv2.plot_circ_manifold(pcw8_ccAFv2, 10, 'circ_PCW8_hNSC.pdf')
```

In the folder specified you will find the PDF file, e.g., in this case 'circ_PCW8_hNSC.pdf'. Below is the circiular manifold for the hNSCs from a human fetus 8 weeks post-conception colorized using the cell cycle states. The expected pattern of cell cycle phases looks very similar to the pattern observed from U5 hNSCs.

![Circular manifold plot colorized with ccAFv2 cell cycle states](https://github.com/plaisier-lab/ccAFv2_py/blob/main/doc/figs/circ_PCW8_hNSC.jpg?raw=true)
