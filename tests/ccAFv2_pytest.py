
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

# pip install --force-reinstall git+https://github.com/plaisier-lab/ccAFv2_py.git

##########################################
## Load Python packages for classifiers ##
##########################################

import ccAFv2
import h5py
import numpy  as np
import scanpy as sc
import pathlib

import matplotlib.pyplot as plt


def _getHDF5str(str_array):
    '''Generate a string array from individual bchar values'''

    return ''.join(c.astype(str)  for c in str_array.squeeze())

def _getHDF5Data(hdf5Obj):
    """
    Recursively load data from HDF5 file.
    """
    d = {}
    for key, item in hdf5Obj.items():

        if   isinstance(item, h5py.Dataset):
            if item.dtype == 'S10':
                d[key] = _getHDF5str(item[()])
            else:

                d[key] = item[()]

        elif isinstance(item, h5py.Group):
            d[key] = _getHDF5Data(item)

    return d

def loadData(filename):

    """
    Load data from HDF5 file into a python Dictionary
    This function will attempt to load MATLAB *.mat files based on thier
    file names.
    There maybe problems with the dictionary returned in that it may need
    to be squeezed.
    """
    d = {}
    with h5py.File(filename, 'r') as hdf5Obj:
        d =  _getHDF5Data(hdf5Obj)

    return d

if __name__ == "__main__":
    lbl_encoder_dict    = { 0 : 'G1',
                            1 : 'G2/M',
                            2 : 'Late G1',
                            3 : 'M/Early G1',
                            4 : 'Neural G0',
                            5 : 'S',
                            6 : 'S/G2',
                            7 : 'Unknown'}

    print('Loading test data and comparison data...')

    # Load hdf5 input and output data to test the classifier installation
    cwdir = pathlib.Path(__file__).parent

    oup_data_path = cwdir / "R_ccAFv2_out.hdf5"
    oup_data = loadData(oup_data_path)

    inp_data_path =  cwdir / "R_ccAFv2_inp.hdf5"
    inp_data = loadData(inp_data_path)


    print('Running model...')
    # run the loop.  Hey who knew by default hdf5 files were C_contiguous
    oup_test = np.zeros(oup_data['U5'].shape, dtype = 'float32')
    for ind in range(inp_data['U5'].shape[0]):

        oup_test[ind,:] = ccAFv2.run_model(inp_data['U5'][ind,:].reshape(1,861))

    print('Calculating model difference in predictions...')
    predict_delta = oup_data['U5']-oup_test

    # take the mean and standard deviation of the output data and the test data
    mean_diff = np.mean(predict_delta, axis = 0)
    sdev_diff = np.std(predict_delta, axis = 0)

    # Make a formated string array to print the data we just calculated
    formatted_array = np.array([f'{val.strip()} stage mean difference = {mn:.2e} \u00B1 {sd:.2e}' for (key, val), mn, sd in zip(lbl_encoder_dict.items(), mean_diff, sdev_diff)])

    print('Difference between predictions \nR model and python model\n')
    for n in formatted_array:
        print(f'{n}\n')

    if not any(mean_diff > 0.03):
        print('All test predictions are satisfactory')
    else:
        print('The test predictions did not match previous predictions.')

    #  Load up test dataset sorry I have an old path in here you may need to change that.
    data_path = pathlib.Path("../Data/W8-1_normalized_ensembl.h5ad")
    pwc8_scdata = sc.read_h5ad(data_path)

    g0_switch = False

    # Run ccAFv2 to predict cell labels
    labels, predictions = ccAFv2.predict_labels(pwc8_scdata, species='human', gene_id='ensembl', include_g0 = g0_switch)


    # Save into scanpy object
    print('Adding predicted labels to dataset')
    pwc8_scdata.obs['ccAFv2'] = labels

    print('Performing UMAP plotting')
    ccAFv2.plot_UMAP(pwc8_scdata, show_figure = True)

    print('Generating Threshold Plot')
    ccAFv2.plot_threshold(class_probs = predictions, include_g0 = g0_switch, show_figure = True)

    print('Calculating cell-cycle order')
    cell_orders = ccAFv2.cellcycle_order(predictions, include_g0 = g0_switch)

    print('Ploting Cell Cycle Clock')
    cell_orders, fig = ccAFv2.plot_cellcycleclock(class_probs = predictions, labels = labels, include_g0 = g0_switch, show_figure = True)



import ccAFv2
import numpy  as np
import scanpy as sc

data_path = '/files/ccAFv2_py/data/W8-1_normalized_ensembl.h5ad'
pcw8_adata = sc.read_h5ad(data_path)
pcw8_adata.obs['ccAFv2_orig'] = pcw8_adata.obs['ccAFv2']
pcw8_ccAFv2 = ccAFv2.predict_labels(pcw8_adata, include_g0=True)
pcw8_ccAFv2.obs.to_csv('/files/ccAFv2_py/ccAFv2_py_11_18_2026.csv')

#data_path = '/files/ccAFv2_py/data/U5_normalized_ensembl.h5ad'
#u5_adata = sc.read_h5ad(data_path)
## TODO: Need to load up as CSV file
#u5_adata.obs['ccAFv2_orig'] = u5_adata.obs['ccAFv2']
u5_ccAFv2 = ccAFv2.predict_labels(u5_adata, include_g0=True)
u5_ccAFv2.obs.to_csv('/files/ccAFv2_py/u5_ccAFv2_py_11_18_2026.csv')


adata = sc.read_csv("/files/ccAFv2_py/data/training_data_U5_7_28_2026.csv", first_column_names=True).T
u5_ccAFv2 = ccAFv2.predict_labels(adata, include_g0=True)
u5_ccAFv2.obs.to_csv('/files/ccAFv2_py/u5_ccAFv2_py_training_data_11_19_2026.csv')


