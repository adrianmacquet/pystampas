#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Post-processing vetos definitions.
"""

import numpy as np

def apply_Rveto(triggers, thr):

    # For N > 2 detectors, the SNR ratio is defined as the ratio between the two highest incoherent SNR.
    thr = float(thr)
    snrs = np.stack(triggers['snrs'].values, axis=0)
    snrs_sorted = np.sort(snrs, axis=1)
    snrs_max = snrs_sorted[:,-1]
    snrs_max2 = snrs_sorted[:, -2]

    ratio = snrs_max / snrs_max2
    pass_veto = (ratio <= thr)
    
    surviving_triggers = triggers.loc[pass_veto]
    
    return surviving_triggers

def apply_ExtremelyLoud(triggers, thr):

    thr = float(thr)
    snrs = np.stack(triggers['snrs'].values, axis=0)
    snrs_max = np.max(snrs, axis=1)

    pass_veto = (snrs_max <= thr)
    
    surviving_triggers = triggers.loc[pass_veto]
    
    return surviving_triggers

def remove_frequency(triggers, freq):
    
    fmean = 0.5 * (triggers['fmin'].values + triggers['fmax'].values)
    mask = (fmean <= freq - 5)|(fmean >= freq + 5)
    surviving_triggers = triggers.loc[mask]

    return surviving_triggers


def apply_SNRfrac(triggers, thr):
    
    thr = float(thr)
    snrfrac = triggers['snrfrac'].values
    pass_veto = (snrfrac <= thr)
    surviving_triggers = triggers.loc[pass_veto]

    return surviving_triggers

veto_functions = {
        'Rveto' : apply_Rveto,
        'SNRfrac' : apply_SNRfrac,
        'ExtremelyLoud' : apply_ExtremelyLoud,
        }


def apply_veto(triggers, veto_name, threshold):
    
    if veto_name not in veto_functions.keys():
        print('Veto ' + veto_name + 'not recognized. No cut applied.')
        print('Available vetos : ' )
        print([k for k in veto_functions.keys()])
    
    veto_function = veto_functions[veto_name]
    surviving_triggers = veto_function(triggers, threshold)
    surviving_triggers.reset_index(inplace=True, drop=True)
    
    return surviving_triggers


