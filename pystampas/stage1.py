#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon May 20 11:15:34 2019

@author: amacquet
"""
import numpy as np
import h5py
from gwpy.spectrogram import Spectrogram

class Pixel:
    """Represents a pixel of a ft-map.
    a Pixel is defined by the coordinates (t,f) of their bottom-left corner and their (dt, df) resolution.
    """
    def __init__(self, t, f, dt, df):
        self.t = t
        self.f = f
        self.dt = dt
        self.df = df

class Cluster:
    """Represents a (single-ifo) cluster.
    A Cluster consists in an array of Pixels plus other informations such are t_start, t_stop,
    fmin, fmax...
    """
    
    def __init__(self, seeds):
        self.start = np.min(list(p.t for p in seeds))
        self.stop = np.max(list(p.t + p.dt for p in seeds))
        self.fmin = np.min(list(p.f for p in seeds))
        self.fmax = np.max(list(p.f + p.df for p in seeds))
        self.dt = np.min(list(p.dt for p in seeds))
        self.df = np.min(list(p.df for p in seeds))
        self.seeds = seeds
        
    def reconstruct_ftmap(self):
        """Reconstructs a ft-map from that cluster.
        
        Returns
        ----------
        ft-map : 'gwpy.spectrogram.Spectrogram'
            a Spectrogram object containing the reconstructed ft-map.
        """
        return Spectrogram(np.random.random(10,10)) # Dummy object
        
    

def stage1_for_one_window(det, start, stop, p):
    print('todo')
