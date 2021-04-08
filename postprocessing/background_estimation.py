#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr  6 11:01:23 2021

@author: amacquet
"""

import os
import sys
import argparse

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from functions import compute_far, get_loudest_triggers,\
plot_loudest_triggers
from plots import make_diagnostic_plots_bkg
def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('path', type=str)
    parser.add_argument('ifos', type=str)
    parser.add_argument('--vetos', nargs='+', type=str)
    args=parser.parse_args()

    return args

args = parse_input()

if args.vetos:
    args.vetos.append('noCut')
    args.vetos.append('allCut')

else: 
    args.vetos = ['noCut', 'allCut']

if not os.path.exists(args.path):
    print('Path does not exist.')
    sys.exit(1)

print('Analyze background...\n')

# Prepare report directory
report_dir = 'report/bkg'
os.makedirs(report_dir, exist_ok=True) 
os.makedirs(report_dir + '/FARs', exist_ok=True)
os.makedirs(report_dir + '/diagnostic', exist_ok=True)
os.makedirs(report_dir + '/loudest', exist_ok=True)

os.popen('cp analysis.yml '  + report_dir + '/params')
os.popen('cp meta.yml '  + report_dir + '/params')
os.popen('cp params/bkg.yml '  + report_dir + '/params')

# Read lifetime
with open('dag/BKG/lifetime_' + args.ifos + '.txt', 'r') as f:
    data = f.read().splitlines()
    physical_time = float(data[0])
    lifetime = float(data[1])
    dur = physical_time / 86400

print('Amount of data analyzed : ' + format(dur, '.2f') + ' day(s)')
print('Amount of background simulated : ' + format(lifetime/86400, '.2f') + ' day(s) (' \
      + format(lifetime / 31536000, '.2f') + ' year(s)).\n')


results = {'Total lifetime': lifetime,
           'Physical lifetime': physical_time,
           'FAR reached': format(1/lifetime, '.2e') + 's^-1'
          }

big_far_plot =  plt.figure()
ax = big_far_plot.gca()

for veto in args.vetos:
    
    # Read triggers
    triggers_file = args.path + '/results/triggers_' + args.ifos + '_' + veto + '.pickle'
    try:
        triggers = pd.read_pickle(triggers_file)
    except Exception as e:
        print('Error : cannot read triggers file ' + triggers_file)
        print(e)
        
        
    print('Loudest trigger after ' + veto + ' : ' + format(np.nanmax(triggers['p_lambda']), '.2f'))
    results['Loudest - ' + veto] = format(np.nanmax(triggers['p_lambda']), '.2f')
    # Compute and plot FAR (only tail of the distribution to gain_time)
    
    loudest_triggers = triggers[triggers['p_lambda']>=0]
    
    p_lambda, far = compute_far(loudest_triggers['p_lambda'].values, lifetime)

    ax.plot(p_lambda, far, lw=1, ls='-', label=veto)
    ax.fill_between(p_lambda, far, alpha=0.5)

    # Plot variable distributions
    if veto == 'allCut':
        
        print('Make diagnostic plots...')
        make_diagnostic_plots_bkg(triggers, report_dir + '/diagnostic')    

        # Extract and plot loudest triggers
        print('Extract and plot loudest triggers...')
        
        n_loudest = 10
        loudest_triggers = get_loudest_triggers(triggers, n_loudest)
#        plot_loudest_triggers(loudest_triggers, report_dir + '/loudest')
#        plot_loudest_triggers(loudest_triggers, report_dir + '/loudest')
#        plot_loudest_triggers(loudest_triggers, report_dir + '/loudest')

        
# Save FAR plot with every veto
filename = report_dir + '/FARs/far_everyCut.png'
ax.set_yscale('log')
ax.legend(fontsize=12)
ax.set_xlabel(r'$p_{\Lambda}$', fontsize=15)
ax.set_ylabel(r'FAR [$s^{-1}$]', fontsize=15)
ax.tick_params(labelsize=10)
ax.set_ylim(auto=True)
plt.savefig(filename)
plt.close()

    