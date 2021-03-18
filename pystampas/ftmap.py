#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Mar 17 11:23:59 2021

@author: amacquet
"""

import numpy as np
import matplotlib.pyplot as plt

from gwpy.spectrogram import Spectrogram
from gwpy.time import tconvert
data = np.random.normal(size=(1024,1970))

class TFmap(Spectrogram):
    
    def __init__(self, data, **kwargs):
        super().__init__()
        
    def crop(self, t_start=None, t_end=None):
        
        if t_end < t_start or t_start < self.t0.value or t_end > self.xspan[1]:
            print('Crop : times given outside the ftmap. No effect.')
            return self
        
        
        if t_start != None:
            t_before = t_start - self.t0.value
            i_start = int(t_before/self.dt.value)

        else:
            i_start = 0
         
        if t_end != None:
            t_after = t_end - self.t0.value
            i_end = int(t_after/self.dt.value)
        else:
            i_end = -1
    
        cropped_ftmap = self[i_start:i_end, :]
    
        return cropped_ftmap
    def plot(self, figsize=(12,6), **kwargs):
        fig = plt.figure(figsize=figsize)
        t0 = tconvert(self.t0.value)
        ax = fig.gca()
        f = ax.imshow(self, origin='lower', extent = (0, self.xspan[1] - self.xspan[0], self.yspan[0], self.yspan[1]), aspect='auto', **kwargs)
        ax.grid()
        ax.set_xlabel('Time [s] from ' + str(t0))
        ax.set_ylabel('Frequency [Hz]')
        plt.colorbar(f, ax=ax, label='Y')
 
        return fig, ax
    
ftmap = TFmap(data, t0=1185580818, dt=0.5, f0=30, df=1)
