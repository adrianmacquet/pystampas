#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Apr 15 13:57:35 2019

@author: amacquet

Contains all useful functions to manage reading and writing data in hdf5 files
"""

import h5py
from pystampas import preproc as p
from gwpy.spectrogram import Spectrogram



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
        grp.attrs['fmin'] = ftmaps.fmin
        grp.attrs['fmax'] = ftmaps.fmax
        grp.attrs['Nres'] = len(ftmaps.dt)

        for i in range(len(ftmaps.dt)):
            dset = grp.create_dataset("ft-map "+ str(i), data = ftmaps.ftmaps[i].value)
            dset.attrs['dt'] = ftmaps.dt[i]
            dset.attrs['df'] = ftmaps.df[i]
            

def load_ftmap(filename, det = None):
    """Loads a multi-resolution ftmap from a hdf5 file.

    Parameters
    ----------
    filename : 'str'
        Path to the hdf5 file

    Returns
    ----------
    preproc : 'MResFTmap'
        MResFTmap object containing the ft-maps
    """


    with h5py.File(filename, 'r') as f :
        metadata = f['preproc'].attrs
        start = metadata.start
        stop = metadata.stop
        fmin = metadata.fmin
        fmax = metadata.fmax

        Nres = metadata.Nres
        ftmaps = [Spectrogram]*NRes
        delta_t = [float]*NRes
        delta_f = [float]*NRes

        for i in range(NRes):
            ftmap = f['preproc']['ft-map ' + str(i)]
            dt = ftmap.attrs['dt']
            df = ftmap.attrs['df']
            t = np.arange(start, stop, dt)
            f = np.arange(start, stop, df)
            ftmaps[i] = Spectrogram(ftmap[:], times = t, frequencies = f)
            delta_t[i] = dt
            delta_f[i] = df

    preproc = p.new_MResFTmap_from_file(start, stop, fmin, fmax, delta_t, delta_f, ftmaps)
    return preproc

        






























