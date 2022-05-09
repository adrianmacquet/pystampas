#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Jan  5 10:40:03 2021

@author: amacquet
"""

import numpy as np
import os
import glob

import argparse

# Parse arguments
parser = argparse.ArgumentParser()
parser.add_argument('preproc_dir', type=str)
parser.add_argument('y_thr', type=float)
parser.add_argument('n_thr', type=float)
args = parser.parse_args()

folder = args.preproc_dir + '/psd/'
ifos = os.listdir(folder)

for ifo in ifos:
    folder_ifo = folder + '/' + ifo
    resolutions = os.listdir(folder_ifo)
    
    for res in resolutions:
        folder_data = folder_ifo + '/' + res
        files = glob.glob(folder_data + '/*')

        n = len(files)
        i = 0       
        y_thr = args.y_thr
        n_thr = args.n_thr
        model = np.load(files[0])
        n_freqs = len(model[:,0])
        freqs = model[:,0]
        MEAN = np.zeros((n, n_freqs))
        
        for f in files:
            
            print(str(i + 1) + '/' + str(n), end='\r')
            
            data = np.load(f)
            MEAN[i, :] = data[:,1]
            
            i += 1
            
        i = np.where(MEAN>=y_thr, 1, 0) 
        n_maps = np.sum(i, axis=0) # Number of maps which have MEAN >= y_thr
        bad_freqs = np.where(n_maps > n_thr)[0]
        result = np.column_stack((freqs[bad_freqs], bad_freqs))
        filename = 'frequencies/' + ifo + '_' + str(res) + '.txt'
        os.makedirs('frequencies', exist_ok=True)
        np.savetxt(filename, result, fmt='%.4f %d')






