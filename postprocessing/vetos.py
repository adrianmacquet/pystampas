#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Post-processing vetos definitions.
"""

import numpy as np

def apply_Rveto(triggers, thr):

    snrs = np.stack(triggers['snrs'].values, axis=0)
    snr_cluster = snrs[:,0]
    snr2 = np.max(snrs[:,1:])
    ratio = snr_cluster / snr2
    pass_veto = (ratio <= thr)
    
    surviving_triggers = triggers.loc[pass_veto]
    
    return surviving_triggers

def apply_SNRfrac(triggers, thr):
    
   
    snrfrac = triggers['snrfrac1'].values
    pass_veto = (snrfrac <= thr)
    surviving_triggers = triggers.loc[pass_veto]

    return surviving_triggers

veto_functions = {
        'Rveto' : apply_Rveto,
        'SNRfrac' : apply_SNRfrac,
        }


def apply_veto(triggers, veto_name, threshold):
    
    if veto_name not in veto_functions.keys():
        print('Veto ' + veto_name + 'not recognized. No cut applied.')
        print('Available vetos : ' )
        print([k for k in veto_functions.keys()])
    
    veto_function = veto_functions[veto_name]
    surviving_triggers = veto_function(triggers, threshold)

    return surviving_triggers


