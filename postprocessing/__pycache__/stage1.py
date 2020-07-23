#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jul 15 10:35:55 2020

@author: amacquet
"""

import numpy as np
import matplotlib.pyplot as plt

cluster_type = np.dtype([('t_start', np.float64), ('t_end', np.float64), ('fmin', np.float64),\
                         ('fmax', np.float64), ('npix', np.int32), ('energy', np.float64),\
                         ('snr_frac', np.float64)])




