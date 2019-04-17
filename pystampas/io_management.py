#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Apr 15 13:57:35 2019

@author: amacquet

Contains all useful functions to manage reading and writing data in hdf5 files
"""

import h5py
#import preproc
#import yaml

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
        for i in range(len(ftmaps.dt)):
            dset = f.create_dataset("ft-map "+ str(i), data = ftmaps.ftmaps[i].value)
            dset.attrs['start'] = ftmaps.start
            dset.attrs['stop'] = ftmaps.stop
            dset.attrs['fmin'] = ftmaps.fmin
            dset.attrs['fmax'] = ftmaps.fmax
            #dset.attrs['det'] = ftmaps.det
            dset.attrs['dt'] = ftmaps.dt[i]
            dset.attrs['df'] = ftmaps.df[i]



        
        
        