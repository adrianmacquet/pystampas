#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr  6 11:01:23 2021

@author: amacquet
Analyze zero-lag triggers and generate FAR and diagnostic plots.
"""

import os
import sys
import argparse

import yaml
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d

from functions import get_loudest_triggers, plot_loudest_triggers, compute_fap
from plots import make_diagnostic_plots_bkg
from generate_html import make_bkg_html

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('path', type=str, help='Path to triggers directory (e.g zerolag/)')
    parser.add_argument('ifos', type=str, help='Detector pair (e.g H1L1)')
    parser.add_argument('--vetos', nargs='+', type=str, help='Post-processing vetos to use')
    parser.add_argument('--use_FAR_file', type=str, help='FAR file to use')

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

print('Set-up report directory...')

# Prepare report directory
report_dir = 'report/zerolag'
os.makedirs(report_dir, exist_ok=True) 
os.makedirs(report_dir + '/FARs', exist_ok=True)
os.makedirs(report_dir + '/diagnostic', exist_ok=True)  
os.makedirs(report_dir + '/loudest', exist_ok=True)
os.makedirs(report_dir + '/params', exist_ok=True)

# Copy parameter files
os.popen('cp analysis.yml '  + report_dir + '/params')
os.popen('cp meta.yml '  + report_dir + '/params')
os.popen('cp params/bkg.yml '  + report_dir + '/params')

if os.path.exists('frequencies'):
    os.popen('cp -r frequencies/ ' + report_dir + '/params')

# Copy dag informations
with open('analysis.yml', 'r') as f:
    analysis = yaml.load(f, Loader=yaml.FullLoader)

default_html = '/home/' + os.environ['USER'] + '/public_html/PySTAMPAS/' +  \
os.path.split(os.getcwd())[-1]
html_dir = analysis.get('HTML_DIR', default_html)

# Centralize all informations about the project into one file
with open('meta.yml', 'r') as f:
    meta = yaml.load(f, Loader=yaml.FullLoader)

analysis['DETECTORS'] = args.ifos
analysis['USER'] = meta['USER']
analysis['PIPELINE VERSION'] = meta['PIPELINE VERSION']
analysis['PROJECT DIRECTORY'] = os.getcwd()

with open(report_dir + '/dag_infos.yml', 'w') as f:
    yaml.dump(analysis, f, sort_keys=False)

print('Analyze background...\n')

# Read lifetime false alarm rate from BKG analysis
lifetime_file = 'dag/BKG/lifetime_' + args.ifos + '.txt'
if os.path.exists(lifetime_file):
    with open(lifetime_file, 'r') as f:
        data = f.read().splitlines()
        physical_time = float(data[0])
        lifetime = float(data[1])
        dur = physical_time / 86400
        
    print('Amount of data analyzed : ' + format(dur, '.2f') + ' day(s)')
    
else : 
    print('Warning : lifetime file ' + lifetime_file + 'not found. Lifetime will be set to 1s.')
    physical_time = 1.0
    lifetime = 1.0

if args.use_FAR_file:
    far_file =  args.use_FAR_file

else: # default
    far_file = 'report/bkg/far_allCut.npy' 

try:
    data = np.load(far_file)
    stat = data[:,0]
    far = data[:,1]
    
except Exception as e:
    print('Warning : error when reading FAR file ' + far_file + ' : ')
    print(e)
    print('FAR and p-value of zero-lag triggers will not be computed.')
    
results = {'Physical lifetime': physical_time,
          }

big_far_plot =  plt.figure()
ax = big_far_plot.gca()


# Read triggers (after every cut)
triggers_file = args.path + '/results/triggers_' + args.ifos + '_allCut.pickle'
if not os.path.exists(triggers_file):
    print('Error : triggers file ' + triggers_file + ' not found.')
    exit(1)
try:
    triggers = pd.read_pickle(triggers_file)
except Exception as e:
    print('Error : cannot read triggers file ' + triggers_file)
    print(e)

tstart = triggers['start'].values
mask = (tstart < 1177369600)|(tstart > 1177369800)
triggers = triggers.loc[mask]
triggers.reset_index(drop=True, inplace=True)

if np.any(np.isnan(triggers['p_lambda'])) == True:
    print('Warning : some triggers have NaN value.')

print('Number of triggers : ' + str(len(triggers)))
results['Number of triggers'] = len(triggers)
print('Loudest trigger : ' + format(np.nanmax(triggers['p_lambda']), '.2f'))
results['Loudest trigger'] = format(np.nanmax(triggers['p_lambda']), '.2f')

# Compute FAR and FAP for each trigger
print('Compute false alarm...')
far_of_plambda = interp1d(stat, far, bounds_error=False, fill_value=(np.min(far), np.max(far)))
far_triggers = far_of_plambda(triggers['p_lambda'].values)
fap_triggers = 1 - np.exp(-physical_time * far_triggers)
triggers['far'] = far_triggers
triggers['fap'] = fap_triggers

triggers.to_pickle(triggers_file)

# Plot loudest triggers on top of FAR curve
p_lambda = np.sort(triggers['p_lambda'].values)
fig = plt.figure()
ax = plt.gca()
ax.plot(stat, far, lw=1, ls='-', label='BKG')
ax.fill_between(stat, far, alpha=0.5)

n = int(min(len(p_lambda), 50))
ax.scatter(p_lambda[-n:], far_of_plambda(p_lambda[-n:]), color='r', marker='x', label='Coincident triggers')

ax.set_yscale('log')
ax.set_ylabel(r'FAR [$s^{-1}$]')
ax.set_xlabel(r'$p_{\Lambda}$')

plt.savefig(report_dir + '/FARs/far_zerolag.png')
plt.close()

print('Make diagnostic plots...')
make_diagnostic_plots_bkg(triggers, report_dir + '/diagnostic')    

# Extract and plot loudest triggers
print('Extract and plot loudest triggers...')

n_loudest = 10
loudest_triggers = get_loudest_triggers(triggers, n_loudest)
plot_loudest_triggers(loudest_triggers, report_dir + '/loudest')
loudest_falsealarm = compute_fap(loudest_triggers, far_of_plambda, physical_time)
np.save(report_dir + '/loudest/falsealarm', loudest_falsealarm)

loudest_triggers.to_pickle(report_dir + '/loudest/loudest_triggers_allCut.pickle')
        

# Save results summary
with open(report_dir + '/results_bkg.yml', 'w') as f:
    yaml.dump(results, f, sort_keys=False)


# Generate html pages
print('Generate html pages...')
make_bkg_html(html_dir, report_dir,args.ifos, zerolag=True)
print('Post-processing done.')
exit(0)









    
