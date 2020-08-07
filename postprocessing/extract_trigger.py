#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Aug  4 15:44:16 2020

@author: amacquet
"""

import glob

import numpy as np

from pystampas.jobs import trigger_type

def merge_triggers(triggers_dir):

    all_triggers = np.empty(0, dtype=trigger_type)

    trigger_files = glob.glob(triggers_dir + '/triggers*')

    for f in trigger_files:
        triggers = np.load(f)
        all_triggers = np.append(all_triggers, triggers)
        
    return all_triggers[all_triggers["p_lambda"] > np.NINF]

def apply_cut(triggers, vetos, cut):

    print('Applying ' + cut + ' over ' + str(len(triggers)) + ' triggers...')
    n_triggers = len(triggers)
    if cut == 'SNRfrac':
        triggers = triggers[triggers['snrfrac1'] < vetos['SNRfrac']['THR']]

    if cut == 'UNBALANCED_ENERGY_DET1':
        energy_frac = triggers['snr1'] / triggers['snr2']
        triggers = triggers[energy_frac < vetos['UNBALANCED_ENERGY_DET1']['THR']]

    if cut == 'UNBALANCED_ENERGY_DET2':
        energy_frac = triggers['snr2'] / triggers['snr1']
        triggers = triggers[energy_frac < vetos['UNBALANCED_ENERGY_DET2']['THR']]

    if cut == 'ShortestResolution':
        triggers = triggers[triggers['resfrac'] < vetos['ShortestResolution']['THR']]

    if cut == 'TFratio':
        tf_ratio = (triggers['fmax'] - triggers['fmin']) / (triggers['stop'] - triggers['start'])
        triggers = triggers[tf_ratio < vetos['TFratio']['THR']]

    if cut == 'MinDuration':
        dur = triggers['stop'] - triggers['start']
        triggers = triggers[dur > vetos['MinDuration']['THR']]

    if cut == 'allCut':
        snrfrac = triggers['snrfrac1']
        energy_frac1 = triggers['snr1'] / triggers['snr2']
        energy_frac2 = triggers['snr2'] / triggers['snr1']
        tf_ratio = (triggers['fmax'] - triggers['fmin']) / (triggers['stop'] - triggers['start'])
        dur = triggers['stop'] - triggers['start']

        thr1 = vetos['SNRfrac']['THR']
        thr2 = vetos['UNBALANCED_ENERGY_DET1']['THR']
        thr3 = vetos['UNBALANCED_ENERGY_DET1']['THR']
        thr4 = vetos['TFratio']['THR']
        thr5 = vetos['MinDuration']['THR']

        triggers = triggers[(snrfrac < thr1)&(energy_frac1 < thr2)&(energy_frac2 < thr3)&\
                            (tf_ratio > thr4)&(dur > thr5)]

    n_cut = n_triggers - len(triggers)
    print(str(n_cut) + ' triggers have been vetoed by ' + cut + '.')

    return triggers
