#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Extract triggers from an INJ dag and match them with the corresponding injection.

@author: amacquet
"""

import os
import sys
import argparse

import yaml
import numpy as np

from pystampas.params import read_inj_params, read_params
from pystampas.trigger import trigger_2det_type, trigger_3det_type
from vetos import remove_frequency, apply_Rveto, apply_SNRfrac, apply_DQveto, apply_CutLowFreq
from functions import merge_triggers

inj_type = np.dtype([('alpha', float), ('start', float), ('ra', float), ('dec', float), \
                     ('iota', float), ('psi', float), ('found', bool)])

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('path', type=str, help='Path to raw results (e.g inj/)')
    parser.add_argument('ifos', type=str, help='Detector network (e.g H1L1V1)')
    
    # Define vetos here
    parser.add_argument('--notch', nargs='+', type=float, help='Remove triggers at specific frequencies')
    parser.add_argument('--SNRfrac', type=float, help='Apply SNRfrac veto (Arg : threshold)')
    parser.add_argument('--Rveto', type=float, help='Apply Rveto (Arg: threshold)')
    parser.add_argument('--CutLowFreq', type=float, help='Remove low frequency triggers')
    parser.add_argument('--DQflags', nargs='+', type=str, help='Apply DQveto for the given\
detectors (Arg: detector names')

    args=parser.parse_args()

    return args

## - FUNCTION DEFINITIONS - ##

def match_injection(triggers, start, stop, fmin, fmax, statistic='p_lambda'):
    """Try to associate a trigger to an injection.
    Triggers that overlap the boundix box of the injection in both time and frequency are selected.
    In case there are several triggers selected, the function returns the most
    significant one.
    If there is no trigger that overlap the injection, it returns a 'null_trigger' which has 0
    significance.    
    """

    stops = triggers['start1'] + triggers['duration']
    # Select triggers that overlap the injection in time and frequency range
    overlap = (triggers['start1'] < stop)&(stops > start)&\
    (triggers['fmin'] < fmax)&(triggers['fmax'] > fmin)

    matching_triggers = triggers[overlap]
    if len(matching_triggers) == 0:
        return np.zeros(1, dtype=triggers.dtype)
    elif len(matching_triggers) == 1:
        return matching_triggers[0]
    else:
        i = np.nanargmax(matching_triggers[statistic])
        return matching_triggers[i]

## - MAIN SCRIPT - ##
        
args = parse_input()

inj_dir = args.path
ifos = args.ifos
waveforms = os.listdir(inj_dir + '/' + ifos)

# Get number of detectors in the network
if len(args.ifos) == 4:
    trigger_dtype = trigger_2det_type
if len(args.ifos) == 6:
    trigger_dtype = trigger_3det_type

# Read injections parameters
filename = 'dag/INJ/injection_parameters.txt'
try:
    injections = np.genfromtxt(filename)
except Exception as e:
    print(e)
    print('Error: could not read file ' + filename + '.')
    sys.exit(1)
    
p = read_params('inj')
statistic = p.get('DETECTION_STATISTIC', 'p_lambda') # Detection statistic to use
    
print('Associate injections with triggers for each waveform...')

vetos_used = {}

for wvf in waveforms:
    print('Waveform : ' + wvf)

    wvf_dir = inj_dir + '/' + ifos + '/' + wvf
    wvf_params = read_inj_params(wvf)
    alphas = os.listdir(wvf_dir)
    
    result_dir = inj_dir + '/results/' + wvf
    os.makedirs(result_dir, exist_ok=True)

    n_alphas = len(alphas)
    
    all_triggers =  np.empty(0, dtype=trigger_dtype) 

    injections_list = []
    
    # Loop over amplitude factors and merge triggers
    for j, alpha in enumerate(alphas):
        print('Amplitude factor ' + str(j) + '/' + str(len(alphas)), end='\r')


        good_triggers_noCut =  np.empty(0, dtype=trigger_dtype) # Without post-processing vetos
        good_triggers_allCut =  np.empty(0, dtype=trigger_dtype) # After post-processing vetos

        triggers_dir = wvf_dir + '/' + alpha
        triggers_noCut = merge_triggers(triggers_dir) 
        triggers_allCut = triggers_noCut.copy()
        
        # Apply post-processing vetos to the list of triggers
        if args.notch is not None:
            for f in args.notch:
                triggers_allCut = remove_frequency(triggers_allCut, f)

            vetos_used['Frequency notch'] = args.notch

        if args.DQflags is not None:
        
            for ifo in args.DQflags:
                filename = 'DQflags/vetoed_segments_' + ifo + '.txt'
                triggers_allCut = apply_DQveto(triggers_allCut, ifo, filename)
    
            vetos_used['DQflags'] = True 

        if args.CutLowFreq is not None:
            triggers_allCut = apply_CutLowFreq(triggers_allCut, args.CutLowFreq)
            vetos_used['CutLowFreq'] = args.CutLowFreq
            
        if args.SNRfrac is not None:
            triggers_allCut = apply_SNRfrac(triggers_allCut, args.SNRfrac)
            vetos_used['SNRfrac'] = args.SNRfrac

        if args.Rveto is not None:
            triggers_allCut = apply_Rveto(triggers_allCut, args.Rveto)
            vetos_used['Rveto'] = args.Rveto

        # Match each injection with the corresponding trigger
        for i in range(len(injections)):
            
            start = injections[i,0]
            injj = (alpha, start, injections[i,1], injections[i,2], injections[i,3], \
                    injections[i,3], False)
            injections_list.append(injj)
            duration = wvf_params['DURATION']
            stop = start + duration
            fmin = wvf_params['FMIN']
            fmax = wvf_params['FMAX']

            good_trigger_allCut = match_injection(triggers_allCut, start, stop, fmin, fmax, \
                                                  statistic=statistic)
            good_triggers_allCut = np.append(good_triggers_allCut, good_trigger_allCut)
            good_trigger_noCut = match_injection(triggers_noCut, start, stop, fmin, fmax, \
                                                 statistic=statistic)
            good_triggers_noCut = np.append(good_triggers_noCut, good_trigger_noCut)
            all_triggers = np.append(all_triggers, good_trigger_allCut)
        np.save(result_dir + '/triggers_' + str(alpha) + '_allCut', good_triggers_allCut)
        np.save(result_dir + '/triggers_' + str(alpha) + '_noCut', good_triggers_noCut)

    injections_list = np.array(injections_list, dtype=inj_type)
    np.save(inj_dir + '/results/triggers_' + wvf + '_allCut', all_triggers)
    np.save(inj_dir + '/results/injections_' + wvf, injections_list)

os.makedirs('report/inj', exist_ok=True)
with open('report/inj/vetos_used.yml', 'w') as f:
    yaml.dump(vetos_used, f, sort_keys=False)

print('\n Triggers associated with injections. Run postprocessing/efficiency_estimation.py to \
compute detection efficiency and generate html report pages.')
