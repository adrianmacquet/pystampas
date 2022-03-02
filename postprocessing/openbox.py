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
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d

from pystampas.params import read_params

from functions import get_loudest_triggers, plot_loudest_triggers, compute_fap
from plots import make_diagnostic_plots_bkg
from generate_html import make_bkg_html

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('path', type=str, help='Path to triggers directory (e.g zerolag/)')
    parser.add_argument('ifos', type=str, help='Detector pair (e.g H1L1)')
    parser.add_argument('--vetos', nargs='+', type=str, help='Post-processing vetos to use')
    parser.add_argument('--use_FAR_file', type=str, help='specific FAR file to use')
    parser.add_argument('--report', type=str, help='Path to non-standard report directory')

    args=parser.parse_args()

    return args


args = parse_input()

# Manage vetos : vetos = ['noCut', ...list of vetos used..., 'allCut']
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
if args.report is None:
    report_dir = 'report/zerolag'
else:
    report_dir = 'report/zerolag_' + args.report
    
os.makedirs(report_dir, exist_ok=True) 
os.makedirs(report_dir + '/FARs', exist_ok=True)
os.makedirs(report_dir + '/diagnostic', exist_ok=True)  
os.makedirs(report_dir + '/loudest', exist_ok=True)
os.makedirs(report_dir + '/params', exist_ok=True)

# Copy dag informatoins
with open('analysis.yml', 'r') as f:
    analysis = yaml.load(f, Loader=yaml.FullLoader)

default_html = '/home/' + os.environ['USER'] + '/public_html/PySTAMPAS/' +  \
os.path.split(os.getcwd())[-1]
html_dir = analysis.get('HTML_DIR', default_html)

# Centralize information on the project into one file
with open('meta.yml', 'r') as f:
    meta = yaml.load(f, Loader=yaml.FullLoader)

analysis['Detectors'] = ''.join(args.ifos)
analysis['User'] = meta['USER']
analysis['Pipeline version'] = meta['PIPELINE VERSION']
analysis['Project directory'] = os.getcwd()
analysis['Type'] = 'Zero-lag'
with open(report_dir + '/dag_infos.yml', 'w') as f:
    yaml.dump(analysis, f, sort_keys=False)

# Copy parameter files into the report directory
os.popen('cp -r params report/')

# Get detection statistic to use for triggers significance
params_bkg = read_params('bkg')
statistic = params_bkg.get('DETECTION_STATISTIC', 'p_lambda')
if statistic == 'l_lambda':
    statistic = 'L_lambda'
print('Analyze zero-lag...\n')

# Read lifetime
lifetime_file = 'dag/BKG/lifetime_' + args.ifos + '.txt'
if os.path.exists(lifetime_file):
    with open(lifetime_file, 'r') as f:
        data = f.read().splitlines()
        physical_time = float(data[0])
        lifetime = float(data[1])
        dur = physical_time / 86400
        
    print('Amount of data analyzed : ' + format(dur, '.2f') + ' day(s)')
    print('Background lifetime : ' + format(lifetime/86400, '.2f') + ' day(s) (' \
          + format(lifetime / 31536000, '.2f') + ' year(s)).\n')
    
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
    print('Please run post-processing for background dag before.')
    sys.exit(1)
results = {'Physical lifetime': physical_time,
          }


# Read triggers 
triggers_file = args.path + '/results/triggers_' + args.ifos + '_allCut.npy'
if not os.path.exists(triggers_file):
    print('Error : triggers file ' + triggers_file + ' not found.')
    exit(1)
try:
    triggers = np.load(triggers_file)
except Exception as e:
    print('Error : cannot read triggers file ' + triggers_file)
    print(e)


if np.any(np.isnan(triggers['p_lambda'])) == True:
    print('Warning : some triggers have NaN value.')

print('Number of triggers : ' + str(len(triggers)))
results['Number of triggers'] = len(triggers)
print('Loudest trigger : ' + format(np.nanmax(triggers[statistic]), '.2f'))
results['Loudest trigger'] = format(np.nanmax(triggers[statistic]), '.2f')

far_of_plambda = interp1d(stat, far, bounds_error=False, fill_value=(np.min(far), np.max(far)))


# Plot loudest triggers on top of FAR curve
significance = np.sort(triggers[statistic])
fig = plt.figure()
ax = plt.gca()
ax.plot(stat, far, lw=1, ls='-', label='BKG')
ax.fill_between(stat, far, alpha=0.5)

n = int(min(len(significance), 50))
ax.scatter(significance[-n:], far_of_plambda(significance[-n:]), color='r', marker='x', label='Coincident triggers')

ax.set_yscale('log')
ax.set_ylabel(r'FAR [$s^{-1}$]')
ax.set_xlabel(statistic)

plt.savefig(report_dir + '/FARs/far_zerolag.png')
plt.close()

print('Make diagnostic plots...')
make_diagnostic_plots_bkg(triggers, report_dir + '/diagnostic')    

# Extract and plot loudest triggers
print('Extract and plot loudest triggers...')

n_loudest = 50
loudest_triggers = get_loudest_triggers(triggers, n_loudest, triggers[statistic])
plot_loudest_triggers(loudest_triggers, report_dir + '/loudest')
loudest_falsealarm = compute_fap(loudest_triggers, far_of_plambda, physical_time, statistic=statistic)
np.save(report_dir + '/loudest/falsealarm', loudest_falsealarm)

np.save(report_dir + '/loudest/loudest_triggers_allCut', loudest_triggers)
        

# Save results summary
with open(report_dir + '/results_zl.yml', 'w') as f:
    yaml.dump(results, f, sort_keys=False)


# Generate html pages
print('Generate html pages...')
make_bkg_html(html_dir, report_dir,args.ifos, zerolag=True, html_name=args.report)
print('Post-processing done.')
exit(0)









    
