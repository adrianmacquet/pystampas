#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr  6 14:02:12 2021

@author: amacquet
"""

import os
import yaml
import glob
import argparse

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from pystampas.injections import Injection

from vetos import apply_veto

def associate_injection(triggers, inj):
    """Try to associate a trigger to an injection.
    
    Parameters
    ----------
    inj : [inj_type]
        Custom array containing injections caracteristics.
    triggers : [trigger_type]
        Custom array containing triggers caracteristics.
    duration : float
        Duration of the waveform injected.
    fmin : float
        Minimal frequency of the waveform injected.
    fmax : float
        Maximal frequency of the waveform injected.

    Returns
    -------
    good_trigger : [trigger_type] 
        Trigger that matches the injection.
        
    Notes
    -----
    In case there are several triggers that match the injection, the function returns the most
    significant one.
    If there is no trigger matching the injection, it returns a 'null_trigger' which has statistic
    0.    
    """
    inj_start = inj.start
    inj_stop = inj.start + inj.duration
    inj_fmin = inj.fmin
    inj_fmax = inj.fmax

    # Select triggers that overlap the injection in time and frequency range
    overlap = (triggers['start'] < inj_stop)&(triggers['stop'] > inj_start)&(triggers['fmin'] < inj_fmax)&(triggers['fmax'] > inj_fmin)


    matching_triggers = triggers[overlap]
    if len(matching_triggers) == 0:
        return ['no trigger']
    elif len(matching_triggers) == 1:
        return matching_triggers.iloc[0]
    else:
        i = np.nanargmax(matching_triggers['p_lambda'])
        return matching_triggers.iloc[i]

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
    
    all_triggers = pd.DataFrame()
    
    trigger_files = glob.glob(triggers_dir + '/trigger*')

    i = 0
    n = len(trigger_files)
    for f in trigger_files:
        i = i + 1
        try:
            triggers = pd.read_pickle(f)            
            all_triggers = all_triggers.append(triggers)
        except Exception as e:
            print('Error occured when reading file ' + f + ' :')
            print(e)

    return all_triggers

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('path', type=str)
    parser.add_argument('ifos', type=str)
    parser.add_argument('--vetos', nargs='+', type=str)
    args=parser.parse_args()

    return args

args = parse_input()

inj_dir = args.path
ifos = args.ifos
waveforms = os.listdir(inj_dir + '/' + ifos)


print('Associate injections with triggers...')

if args.vetos:
    print('Please select thresholds for the specified post-processing vetos : ')
    vetos_thr = []
    for veto in args.vetos:
        thr = input(veto + ' : ')
        vetos_thr.append(float(thr))

inj_infos = {'VETOS': {},
             'THRESHOLD' : 0}
if args.vetos:
    for i in range(len(args.vetos)):
        inj_infos['VETOS'][args.vetos[i]] = vetos_thr[i]

report_dir = 'report/inj'
with open(report_dir + '/inj_infos.yml', 'w') as f:
    yaml.dump(inj_infos, f)
    
    

for wvf in waveforms:

    wvf_dir = inj_dir + '/' + ifos + '/' + wvf

    print('Waveform : ' + wvf, end='\r')
    wvf_dir = inj_dir + '/' + ifos + '/' + wvf
    alphas = os.listdir(wvf_dir)
    injections = pd.read_pickle(inj_dir + '/results/injections_' + ifos + '_' + wvf + '.pickle')
    good_triggers = pd.DataFrame()
    n_alphas = len(alphas)
    # Loop over amplitude factors
    for j, alpha in enumerate(alphas):

        good_injections = injections.loc[injections.alpha==float(alpha)]
        triggers_dir = wvf_dir + '/' + alpha
        triggers = merge_triggers(triggers_dir) 
        
        if args.vetos:
            for i, veto in enumerate(args.vetos):
                triggers = apply_veto(triggers, veto, vetos_thr[i])
        
        # Associate triggers with injections
        for i, inj in good_injections.iterrows():
            inj.duration = 40
            inj.fmin = 130
            inj.fmax = 160

            good_trigger = associate_injection(triggers, inj)
            good_triggers = good_triggers.append(good_trigger)


    filename = inj_dir + '/results/triggers_' + ifos + '_' + wvf + '_allCut.pickle'
    good_triggers.to_pickle(filename)

print('\nJob done.')
