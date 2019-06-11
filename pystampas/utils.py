#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr  9 11:00:58 2019

@author: amacquet
"""
import yaml
import numpy as np
from scipy.interpolate import interp1d

from gwpy.timeseries import TimeSeries
from pystampas.preproc import MResFTmap
from pystampas.injections import new_injection

def preproc_debug(start, stop, det):

    # Read params file
    with open('preproc.yml', 'r') as f:
        p = yaml.load(f, Loader=yaml.FullLoader)

    maps = MResFTmap(start=start, stop=stop, params=p)
    tsd = maps.get_data(p, det)

    if p['DO_INJ'] == True:

        if p['INJ']['START'] == 'random':
            p['INJ']['START'] = start + np.random.random() * 30.0

        # Get injection data - resample and interpolate to make it compatible with background data
        inj_t, inj_h = new_injection(p)

        f = interp1d(inj_t, inj_h, bounds_error=False, fill_value=0)
        new_h = f(tsd.times.value)

        inj_tsd = TimeSeries(new_h, times = tsd.times.value)

        # Perform injection
        tsd = tsd.inject(inj_tsd)

    maps.build(p, tsd)

    if p['SAVE_PREPROC'] == True:
        fname = 'preproc_' + str(start) + '-' + str(stop) + '-' + det + '.h5'
        maps.save(fname)

    if p['PLOT_PREPROC'] == True:
        maps.plot()

    return maps