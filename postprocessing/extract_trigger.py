#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Aug  4 15:44:16 2020

@author: amacquet
"""

import os
import glob

import numpy as np

from gwpy.segments import Segment, DataQualityDict

from pystampas.jobs import trigger_type
from pystampas.injections import Injection
from pystampas.params import read_inj_params
from pystampas.detectors import Detector

inj_type = np.dtype([('waveform', 'U50'), ('alpha', np.float64),  ('hrss', np.float64),\
                     ('ra', np.float64), ('dec', np.float64), ('iota', np.float64),\
                     ('psi', np.float64), ('start', np.float64), ('realstart', np.float64),\
                     ('found', np.bool), ('F1', np.float64), ('F2', np.float64), ('F', np.float64),\
                     ('delay', np.float64)])

def merge_triggers(triggers_dir):
    """Merge all trigger files in a directory into a single trigger array.
    
    Parameters
    ----------
    triggers_dir : str
        Path to triggers directory
    
    Returns
    -------
    all_triggers : [trigger_type]
        Array containing triggers caracteristics.
    """
    
    all_triggers = np.empty(0, dtype=trigger_type)
    trigger_files = glob.glob(triggers_dir + '/trigger*')

    for f in trigger_files:
        try:
            triggers = np.load(f)
            
            #Exclude "null" triggers (generated when some data is notched in ifo 2)
            null_triggers = triggers['start'] == 0
            triggers = triggers[~null_triggers]
            all_triggers = np.append(all_triggers, triggers)
        except Exception as e:
            print('Error occured when reading file ' + f + ' :')
            print(e)

    return all_triggers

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

def apply_dqflags(triggers, ifo1, ifo2, DQdicts_path):
    
    # Read dictionaries containing segments to flag
    DQdict_ifo1 = DataQualityDict.read(DQdicts_path[ifo1])
    DQdict_ifo2 = DataQualityDict.read(DQdicts_path[ifo2])

    # Get flagged segments for both ifos (type gwpy.segments.SegmentList)
    active_segments_ifo1 = DQdict_ifo1.union().active
    active_segments_ifo2 = DQdict_ifo2.union().active

    i_passed = []

    # Get clusters that intersect DQflags segments
    for i, tr in enumerate(triggers):
        tr_segment = Segment(tr['start'], tr['stop'])
        
        if tr['ifo1'] == ifo1:
            active_segments = active_segments_ifo1
        elif tr['ifo1'] == ifo2:
            active_segments = active_segments_ifo2
        else:
            print('Warning : ' + tr['ifo1'] + ' is not a recognized detector.')
            
        if not active_segments.intersects_segment(tr_segment):
            i_passed.append(i)

    triggers = triggers[i_passed]
    
    return triggers

def apply_dqflags_stage1(clusters, DQdicts_path):
    
    # Read dictionaries containing segments to flag
    DQdict = DataQualityDict.read(DQdicts_path)

    # Get flagged segments for both ifos (type gwpy.segments.SegmentList)
    active_segments= DQdict.union().active

    i_passed = []

    # Get clusters that intersect DQflags segments
    for i, cl in enumerate(clusters):
        cl_segment = Segment(cl['t_start'], cl['t_end'])
                    
        if not active_segments.intersects_segment(cl_segment):
            i_passed.append(i)

    clusters = clusters[i_passed]
    
    return clusters

def apply_ScatteredLightVeto(clusters, fmax=60, max_dur=15):
    
    dur = clusters['t_end'] - clusters['t_start']
    f = clusters['fmax']
    clusters = clusters[(dur > max_dur)|(f > fmax)]

    return clusters

def apply_single_cut(triggers, vetos, cut, ifo1=None, ifo2=None, stage=2):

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

    if cut == 'DQFlags':
        if stage == 1:
            triggers = apply_dqflags_stage1(triggers, vetos['DQFlags'][ifo1])
        else:
            triggers = apply_dqflags(triggers, ifo1, ifo2, vetos['DQFlags'])

    if cut == 'ScatteredLightVeto':
        triggers = apply_ScatteredLightVeto(triggers, vetos['ScatteredLightVeto']['FMAX'],\
                                            vetos['ScatteredLightVeto']['MAX_DUR'])
    return triggers

def apply_multiple_cuts(triggers, vetos, cuts, ifo1=None, ifo2=None, stage=2):

    for cut in cuts:
        triggers = apply_single_cut(triggers, vetos, cut, ifo1, ifo2, stage)

    return triggers


def extract_injections(inj_dir, ifo1, ifo2):
    """Merge all injections into a single file for each waveform."""
    
    print('\Merge injections...')

    # Manage inverted det order case
    if not os.path.exists(inj_dir + '/' + ifo1 + ifo2):
        ifo1, ifo2 = ifo2, ifo1
    waveforms = os.listdir(inj_dir + '/' + ifo1 + ifo2)
    os.makedirs(inj_dir + '/results', exist_ok=True)

    for wvf in waveforms:
        print('Waveform : ' + wvf)
        alphas = os.listdir(inj_dir + '/' + ifo1 + ifo2 + '/' + wvf)
        injections = []
        wvf_params = read_inj_params(wvf)

        n_alphas = len(alphas)
        # Loop over amplitude factors
        for j, alpha in enumerate(alphas):
            
            print('Amplitude factor ' + str(j) + '/' + str(n_alphas), end='\r')
            triggers_dir = inj_dir + '/' + ifo1 + ifo2 + '/' + wvf + '/' + alpha

            inj_files = glob.glob(triggers_dir + '/inj*')
            for f in inj_files:
                try:
                    inj = Injection.load_dict(f) # Dictionary
                except Exception as e:
                    print('Error occured when reading file ' + f + ' :')
                    print(e)
                    continue
                inj['hrss'] = wvf_params['HRSS'] * np.sqrt(float(alpha))
                injections = np.append(injections, inj)

        fname = inj_dir + '/results/injections_' + ifo1 + ifo2 + '_' + wvf
        saved_inj = []
        for inj in injections:
            # Compute antenna factors and time delay
            det1 = Detector(ifo1)
            det2 = Detector(ifo2)
            delay = det2.compute_delay(inj['realstart'], inj['ra'], inj['dec']) - \
                    det1.compute_delay(inj['realstart'], inj['ra'], inj['dec'])

            f1p, f1x = det1.compute_antenna_factor(inj['realstart'], inj['ra'], inj['dec'])
            f2p, f2x = det1.compute_antenna_factor(inj['realstart'], inj['ra'], inj['dec'])

            f1 = np.sqrt(f1p**2 + f1x**2)
            f2 = np.sqrt(f2p**2 + f2x**2)
            f = 0.5*(f1p*f2p + f1x*f2x)

            t = (inj['waveform'], inj['alpha'], inj['hrss'], inj['ra'], inj['dec'], inj['iota'], inj['psi'], \
                 inj['start'], inj['realstart'], False, f1, f2, f, delay)
            saved_inj.append(t)

        data = np.array(saved_inj, dtype=inj_type)
        np.save(fname, data, allow_pickle=False)

        print('Injections file created : ' + fname + '.npy.\n')



