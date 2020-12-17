#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Dec 17 15:28:14 2020

@author: amacquet
"""

from pystampas.utils import make_ftmap, make_coherent_ftmap, make_multires_ftmap

# The scripts use the parameter file pystampas/params/utils.py by default.
# You can specify another parameter file as last argument of the functions.

# Important params to set to process real data:
# DO_MC : set to false
# CALIBRATION
# RUN

t_start = 1259010519
t_end = t_start + 100

#parameter_file = 'adhoc_params.yml'

# Make mono-resolution ft-map
def plot_monores_map():
    print(help(make_ftmap))
    ftmap = make_ftmap(t_start, t_end, 'H1', 1.0) # params_file = 'path/to/custom_params.yml'
    # Note : df automatically set to 1 / dt

    return ftmap

## Make multi-resolution ft-map
def plot_multires_map():
    
    print(help(make_multires_ftmap))
    multires_ftmap = make_multires_ftmap(t_start, t_end, 'H1') # params_file = 'path/to/custom_params.yml'
    # Note : set resolutions in parameter file

    return multires_ftmap
## Make coherent ft-map
def plot_coherent_ftmap():
    ra = 0.0
    dec = 0.0
    coherent_ftmap = make_coherent_ftmap(t_start, t_end, 'H1', 'L1', ra, dec) # params_file = 'path/to/custom_params.yml'

    return coherent_ftmap

# To plot a ft-map:
# 
# fig = ftmap.plot()



