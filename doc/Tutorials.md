# Tutorials

## Classifying human neural stem cells at 8 post-conception weeks

### Input for classification

ccAFv2 expects a scanpy AnnData object that has been thoroughly quality controlled. We recommend normalizing the data with SCTransform. Be aware that normalization approaches that keep only highly variable genes can drop genes the classifier needs. When ccAFv2 runs, it reports how many of its marker genes are present in your data.

### Test data

Human neural stem cells (hNSCs) from a fetus at 8 post-conception weeks (PCW8) [(Zeng et al., 2023)](https://pubmed.ncbi.nlm.nih.gov/37192616/) are available as a test dataset:
- [PCW8 hNSCs h5ad file](https://zenodo.org/records/10968634/files/W8-1_normalized_ensembl.h5ad?download=1)

Download this file and place it in the directory where you will run the tutorial below. The data have been quality controlled and normalized with SCTransform in Seurat, following [our best practices](https://github.com/plaisier-lab/ccafv2_R/blob/main/README.md#input-for-classification).

### Cell cycle classification

Classification takes just two lines that you can add to any scanpy workflow: import the package, then run the `predict_labels` function:

```python
# Load packages
import scanpy as sc
import ccAFv2

# Load the test dataset
pcw8_ccAFv2 = sc.read_h5ad('W8-1_normalized_ensembl.h5ad')

# Run ccAFv2 to predict cell cycle states
pcw8_ccAFv2 = ccAFv2.predict_labels(pcw8_ccAFv2, species='human', gene_id='ensembl', include_g0=True)
```

While the classifier runs, the output should look something like this:

```text
Running ccAFv2:
    Preparing data for classification...
    Marker genes present in this dataset: 845
    Missing marker genes in this dataset: 16
    The number of projection genes found in the new data is 496.
  Predicting cell cycle state probabilities...
  Choosing cell cycle state...
Done.
```

Check how many marker genes were found in your dataset. We found that when fewer than 689 marker genes (80%) were present, predictions were significantly less accurate.

The projection genes are used to place cells into the 10 bins of the unit circle. There are 500 projection genes in total, and again, the more that are present, the better.

You can set the species and gene ID type to classify human or mouse data that use Ensembl IDs or gene symbols. These options are parameters of the `predict_labels` function:

```python
ccAFv2.predict_labels(adata,
                      species='human',
                      gene_id='ensembl',
                      threshold=0,
                      include_g0=False)
```
- **adata**: the scanpy AnnData object to classify (required).
- **species**: the species the samples came from, either `'human'` or `'mouse'`. Default: `'human'`.
- **gene_id**: the type of gene ID used, either `'ensembl'` or `'symbol'`. Default: `'ensembl'`.
- **threshold**: the minimum likelihood required to call a state; cells below it are labeled `'Unknown'`. Default: `0`.
- **include_g0**: if `True`, report Neural G0, G1, and Late G1 separately; if `False`, combine them into a single G0/G1 state. Default: `False`.

### Cell cycle classification results

The results are stored in the `.obs` pandas DataFrame: a likelihood for each cell cycle state and the final cell cycle state call for every cell. For example:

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

To see only the ccAFv2 calls:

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

We provide plotting functions that color the cell cycle states the same way as in our manuscripts. We strongly recommend using them where possible.

#### Plotting a UMAP with cell cycle states

A common way to display single-cell or single-nucleus RNA-seq data is to plot cells by the first two dimensions of a dimensionality reduction (e.g., PCA, t-SNE, or UMAP). The code below plots cells colored by their cell cycle state:

```python
# Plot UMAP of PCW8 hNSCs
ccAFv2.plot_UMAP(pcw8_ccAFv2, fig_save_path='ccAFv2_UMAP_PCW8.pdf')
```

scanpy saves the plot as `figures/umapccAFv2_UMAP_PCW8.pdf`. Below is the UMAP of hNSCs from a human fetus at 8 post-conception weeks, colored by cell cycle state. The expected progression of cell cycle states is visible in the UMAP.

![UMAP colored by ccAFv2 cell cycle states](https://github.com/plaisier-lab/ccAFv2_py/blob/main/doc/figs/ccAFv2_UMAP_PCW8.jpg?raw=true)

#### Plotting cell cycle states on a unit circle

Plotting cells by their theta position shows where each cell maps on the unit circle. The code below plots cells colored by their cell cycle state:

```python
# Plot cells on the unit circle, colored by ccAFv2 calls
ccAFv2.plot_circ_manifold(pcw8_ccAFv2, fig_save_path='circ_PCW8_hNSC.pdf')
```

The plot is saved to the path you specify, in this case `circ_PCW8_hNSC.pdf`. Below is the circular manifold of hNSCs from a human fetus at 8 post-conception weeks, colored by cell cycle state. The pattern of cell cycle states closely resembles the pattern seen in U5 hNSCs.

![Circular manifold colored by ccAFv2 cell cycle states](https://github.com/plaisier-lab/ccAFv2_py/blob/main/doc/figs/circ_PCW8_hNSC.jpg?raw=true)
