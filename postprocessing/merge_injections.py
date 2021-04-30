#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Merge injections characteristics generated during an INJ dag.

@author: amacquet
"""
import os
import glob
import argparse

import pandas as pd

from pystampas.injections import Injection


def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('path' , type=str)
    parser.add_argument('ifos', type=str)
    args=parser.parse_args()

    return args

args = parse_input()

print('Merge injections from detectors ' + args.ifos + '...')    
inj_dir = args.path
ifos = args.ifos
save_dir = inj_dir + '/results'
os.makedirs(save_dir, exist_ok=True)

waveforms = os.listdir(inj_dir + '/' + ifos)

for wvf in waveforms:
    print('Waveform : ' + wvf, end='\r')
    wvf_dir = inj_dir + '/' + ifos + '/' + wvf
    alphas = os.listdir(wvf_dir)
    injections = []
    
    n_alphas = len(alphas)
    # Loop over amplitude factors
    for j, alpha in enumerate(alphas):
        
        triggers_dir = wvf_dir + '/' + alpha

        inj_files = glob.glob(triggers_dir + '/inj*')
        for f in inj_files:
            try:
                inj = Injection.load_dict(f) # Dictionary
            except Exception as e:
                print('Error occured when reading file ' + f + ' :')
                print(e)
                continue
            injections.append(inj)

    all_injections = pd.DataFrame.from_dict(injections)

    filename_injections = save_dir + '/injections_' + ifos + '_' + wvf + '.pickle'

    all_injections.to_pickle(filename_injections)

print('\nJob done.')