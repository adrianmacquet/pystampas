#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Jun 29 13:37:29 2021

@author: amacquet
"""

import numpy as np
import matplotlib.pyplot as plt
from pystampas.ftmap import FTmap


cl = FTmap.load('/home/amacquet/cluster.npz')

def get_bandwidth(cluster, frac):
    """Compute the bandwidth of a cluster.
    
    Bandwith is the width of the frequency interval that contains 'frac' of the total energy
    of the cluster.
    
    """
    sum_per_f = np.sum(cluster.abs().value, axis=0) # Mean value per frequency bin
    sum_total = np.sum(sum_per_f)
    ordered = np.sort(sum_per_f)
    ordered = np.flip(np.cumsum(ordered)) / sum_total
    
    width = np.where(ordered>=1 - frac)[0][-1]
    bandwith = width * cluster.df.value
    return bandwith