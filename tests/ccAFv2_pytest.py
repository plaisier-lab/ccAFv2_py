
##########################################################
## OncoMerge:  ccAFve_pytest.py                         ##
##  ______     ______     __  __                        ##
## /\  __ \   /\  ___\   /\ \/\ \                       ##
## \ \  __ \  \ \___  \  \ \ \_\ \                      ##
##  \ \_\ \_\  \/\_____\  \ \_____\                     ##
##   \/_/\/_/   \/_____/   \/_____/                     ##
## @Developed by: Plaisier Lab                          ##
##   (https://plaisierlab.engineering.asu.edu/)         ##
##   Arizona State University                           ##
##   242 ISTB1, 550 E Orange St                         ##
##   Tempe, AZ  85281                                   ##
## @Author:  Chris Plaisier, Samantha O'Connor          ##
## @License:  GNU GPLv3                                 ##
##                                                      ##
## If this program is used in your analysis please      ##
## mention who built it. Thanks. :-)                    ##
##########################################################

# Run this file to test ccAFv2 installation and scanpy functions

################################
## Setup docker image for run ##
################################

# docker run -it -v '/home/cplaisier:/files' anaconda/miniconda
# apt-get update
# apt-get install git
# apt-get install build-essential


#############################################
## Install Python packages for classifiers ##
#############################################

# pip install --force-reinstall git+https://github.com/plaisier-lab/ccAFv2_py.git


##########################################
## Load Python packages for classifiers ##
##########################################

import ccAFv2
import numpy  as np
import scanpy as sc


## Analyze human NSCs 8 post conception weeks
data_path = '/files/ccAFv2_py/data/W8-1_normalized_ensembl.h5ad'
pcw8_adata = sc.io.read_h5ad(data_path)
pcw8_adata.obs['ccAFv2_orig'] = pcw8_adata.obs['ccAFv2']
pcw8_ccAFv2 = ccAFv2.predict_labels(pcw8_adata, include_g0=True)
ccAFv2.plot_UMAP(pcw8_ccAFv2, show_figure=False, fig_save_path='pcw8_hNSC.pdf')
#ccAFv2.plot_circ_manifold(pcw8_ccAFv2, 10, '/files/ccAFv2_py/circ_pcw8_hNSC.pdf')
pcw8_ccAFv2_regressed = ccAFv2.regress_out_cell_cycle(pcw8_ccAFv2, species = 'human', gene_id = 'ensembl')
ccAFv2.plot_UMAP(pcw8_ccAFv2_regressed, show_figure=False, fig_save_path='pcw8_hNSC_regressed.pdf')
pcw8_ccAFv2_regressed = ccAFv2.regress_out_cell_cycle(pcw8_ccAFv2, cc_states = ['Late G1','S','S/G2','G2/M','M/Early G1'], species = 'human', gene_id = 'ensembl')
ccAFv2.plot_UMAP(pcw8_ccAFv2_regressed, show_figure=False, fig_save_path='pcw8_hNSC_regressed_noNeuralG0.pdf')
pcw8_ccAFv2.obs.to_csv('/files/ccAFv2_py/ccAFv2_py_11_18_2026.csv')


## This uses the exact normalization the R version uses (SCTransform, and was used to train the model
adata = sc.io.read_csv("/files/ccAFv2_py/data/training_data_U5_7_28_2026.csv", first_column_names=True).T
u5_ccAFv2 = ccAFv2.predict_labels(adata, include_g0=True)
ccAFv2.plot_UMAP(u5_ccAFv2, show_figure=False, fig_save_path='UMAP_U5_hNSC.pdf')
ccAFv2.plot_circ_manifold(u5_ccAFv2, 10, '/files/ccAFv2_py/circ_U5_hNSC.pdf')
u5_ccAFv2.obs.to_csv('/files/ccAFv2_py/u5_ccAFv2_py_training_data_11_19_2026.csv')


## This works okay, but normalization is off so 10 on the bubble calls are different
data_path = '/files/ccAFv2_py/data/U5_normalized_ensembl_all_genes.h5ad'
u5_adata = sc.io.read_h5ad(data_path)
u5_ccAFv2 = ccAFv2.predict_labels(u5_adata, include_g0=True)
ccAFv2.plot_circ_manifold(u5_ccAFv2, 10, '/files/ccAFv2_py/circ_U5_hNSC.pdf')
u5_ccAFv2.obs.to_csv('/files/ccAFv2_py/u5_adata_ccAFv2_py_12_12_2026.csv')



