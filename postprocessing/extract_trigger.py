#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Aug  4 15:44:16 2020

@author: amacquet
"""

import os
import glob

import numpy as np

from pystampas.jobs import trigger_type
from pystampas.injections import Injection

def merge_triggers(triggers_dir):

    all_triggers = np.empty(0, dtype=trigger_type)

    trigger_files = glob.glob(triggers_dir + '/triggers*')

    for f in trigger_files:
        try:
            triggers = np.load(f)
            all_triggers = np.append(all_triggers, triggers)
        except Exception as e:
            print('Error occured when reading file ' + f + ' :')
            print(e)


    return all_triggers[all_triggers["p_lambda"] > np.NINF]

# Write veto functions here
def apply_snrfrac(triggers, thr):
    triggers = triggers[triggers['snrfrac1'] < thr]
    return triggers

def apply_unbalanced_energy(triggers, thr):
    energy_frac1 = triggers['snr1'] / triggers['snr2']
    energy_frac2 = triggers['snr2'] / triggers['snr1']
    triggers = triggers[(energy_frac1 < thr)&(energy_frac2 < thr)]
    return triggers

def apply_tfratio(triggers, thr):
    tf_ratio = (triggers['fmax'] - triggers['fmin']) / (triggers['stop'] - triggers['start'])
    triggers = triggers[tf_ratio < thr]
    return triggers

def apply_min_duration(triggers, thr):
    dur = triggers['stop'] - triggers['start']
    triggers = triggers[dur > thr]
    return triggers

def apply_max_residual_energy(triggers, thr):
    e1_0 = np.abs(triggers['e1_null'])
    e2_0 = np.abs(triggers['e2_null'])
    triggers = triggers[(e1_0 < thr)&(e2_0 < thr)]
    return triggers

def apply_single_cut(triggers, vetos, cut):

    print('Applying ' + cut + ' over ' + str(len(triggers)) + ' triggers...')
    n_triggers = len(triggers)

    if cut == 'noCut':
        return triggers

    if cut == 'SNRfrac':
        triggers = apply_snrfrac(triggers, vetos['SNRfrac']['THR'])

    if cut == 'UnbalancedEnergy':
        triggers = apply_unbalanced_energy(triggers, vetos['UnbalancedEnergy']['THR'])

    if cut == 'TFratio':
        triggers = apply_tfratio(triggers, vetos['TFratio']['THR'])

    if cut == 'MinDuration':
        triggers = apply_min_duration(triggers, vetos['MinDuration']['THR'])

    if cut == 'MaxResidualEnergy':
        triggers = apply_max_residual_energy(triggers, vetos['MaxResidualEnergy']['THR'])

    n_cut = n_triggers - len(triggers)
    print(str(n_cut) + ' triggers have been vetoed by ' + cut + '.')

    return triggers

def apply_multiple_cuts(triggers, vetos, cuts):

    for cut in cuts:
        triggers = apply_single_cut(triggers, vetos, cut)

    return triggers

inj_type = np.dtype([('waveform', 'U50'), ('alpha', np.float64), ('ra', np.float64), \
                     ('dec', np.float64), ('iota', np.float64),  ('psi', np.float64), \
                     ('start', np.float64), ('realstart', np.float64)])


def extract_injections(inj_dir, det1, det2):

    print('Extracting injections...\n')

    # Manage inverted det order case
    if not os.path.exists(inj_dir + '/' + det1 + det2):
        det1, det2 = det2, det1
    waveforms = os.listdir(inj_dir + '/' + det1 + det2)
    os.makedirs(inj_dir + '/results', exist_ok=True)

    for wvf in waveforms:
        print('Waveform : ' + wvf)
        alphas = os.listdir(inj_dir + '/' + det1 + det2 + '/' + wvf)
        injections = []

        # Loop over amplitude factors
        for j, alpha in enumerate(alphas):
            triggers_dir = inj_dir + '/' + det1 + det2 + '/' + wvf + '/' + alpha

            inj_files = glob.glob(triggers_dir + '/inj*')
            for f in inj_files:
                try:
                    inj = Injection.load_dict(f)
                except Exception as e:
                    print('Error occured when reading file ' + f + ' :')
                    print(e)
                injections = np.append(injections, inj)

        fname = inj_dir + '/results/injections_' + det1 + det2 + '_' + wvf
        saved_inj = []
        for inj in injections:
            t = (inj['waveform'], inj['alpha'], inj['ra'], inj['dec'], inj['iota'], inj['psi'], inj['start'], inj['realstart'])
            saved_inj.append(t)

        data = np.array(saved_inj, dtype=inj_type)
        np.save(fname, data, allow_pickle=False)

        print('Injections file created : ' + fname + '.npy.\n')



