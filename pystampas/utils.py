#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr  9 11:00:58 2019

@author: amacquet
"""

from gwpy.spectrogram import Spectrogram

def show_map(filename):
    ftmap = Spectrogram.read(filename)
    print('v')
    ftmap.abs().plot(vmin=0, vmax=5)
