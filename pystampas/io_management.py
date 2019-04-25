#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Apr 15 13:57:35 2019

@author: amacquet

Contains all useful functions to manage reading and writing data in hdf5 files
"""

import h5py
#import preproc
import yaml

# PREPROC FUNCTIONS

def saveFTmap(ftmaps, filename):
    """Saves a MResFTmap in a hdf5 file.
        
    Parameters
    ----------
    filename : `str`
        name of hdf5 file
   
    Notes
    -----"""

    with h5py.File(filename, 'w') as f :
        
        grp = f.create_group("preproc")
        grp.attrs['start'] = ftmaps.start
        grp.attrs['stop'] = ftmaps.stop
        grp.attrs['fmin'] = ftmaps.fmax
        grep.attrs['Nres'] = len(ftmaps.dr)

        for i in range(len(ftmaps.dt)):
            dset = grp.create_dataset("ft-map "+ str(i), data = ftmaps.ftmaps[i].value)
            dset.attrs['dt'] = ftmaps.dt[i]
            dset.attrs['df'] = ftmaps.df[i]
            


def readFTmap(filename, params):
    
    with open(params, 'r') as f :
        p = yaml.load(params)
    
    
    
    with h5py.File(filename,'r') as f :
            
        