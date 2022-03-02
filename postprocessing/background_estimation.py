#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr  6 11:01:23 2021

@author: amacquet
Analyze background triggers and generate FAR and diagnostic plots.
"""

import os
import sys
import argparse

import yaml
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d

from pystampas.params import read_params

from functions import compute_far, get_loudest_triggers,\
plot_loudest_triggers, compute_fap
from plots import make_diagnostic_plots_bkg
from generate_html import make_bkg_html

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('path', type=str, help='Path to triggers directory (e.g stage2/)')
    parser.add_argument('ifos', type=str, help='Detector pair (e.g H1L1)')
    parser.add_argument('--vetos', nargs='+', type=str, help='Post-processing vetos to use')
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
    report_dir = 'report/bkg'
else:
    report_dir = 'report/bkg_' + args.report
    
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

with open(report_dir + '/dag_infos.yml', 'w') as f:
    yaml.dump(analysis, f, sort_keys=False)

# Copy parameter files into the report directory
os.popen('cp -r params report/')

# Get detection statistic to use for triggers significance
params_bkg = read_params('bkg')
statistic = params_bkg.get('DETECTION_STATISTIC', 'p_lambda')
if statistic == 'l_lambda':
    statistic = 'L_lambda'
print('Analyze background...\n')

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


results = {'Background lifetime': lifetime,
           'Physical lifetime': physical_time,
           'FAR of loudest BKG trigger': format(1/lifetime, '.2e') + 's^-1'
          }

big_far_plot =  plt.figure()
ax = big_far_plot.gca()

# Compute and plot far for each veto (sumerimposed plot)
for veto in args.vetos:
    print('Veto : ' + veto)
    # Read triggers
    triggers_file = args.path + '/results/triggers_' + args.ifos + '_' + veto + '.npy'
    if not os.path.exists(triggers_file):
        print('Warning : triggers file ' + triggers_file + ' not found. Skip to next veto.')
        continue
    try:
        triggers = np.load(triggers_file)
    except Exception as e:
        print('Error : cannot read triggers file ' + triggers_file)
        print(e)

    if np.any(np.isnan(triggers['p_lambda'])) == True:
        print('Warning : some triggers have NaN value. This should not happen normally...')
    
    print('Number of triggers : ' + str(len(triggers)))
    print('Loudest trigger after ' + veto + ' : ' + format(np.nanmax(triggers[statistic]), '.2f'))
    results['Remaining after ' + veto] = str(len(triggers))
    results['Loudest - ' + veto] = format(np.nanmax(triggers[statistic]), '.2f')

    # Compute and plot FAR       
    stat, far = compute_far(triggers[statistic], lifetime)

    ax.plot(stat, far, lw=1, ls='-', label=veto)
    ax.fill_between(stat, far, alpha=0.5)

    # Analyze loudest triggers after all vetos
    if veto == 'allCut':
        
        # Save values of FAR
        data = np.column_stack((stat, far))
        filename = report_dir + '/FAR'
        np.save(filename, data)
        
        far_of_plambda = interp1d(stat, far, fill_value=0, bounds_error=False)
        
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
        FAR = np.column_stack((stat, far))
        np.save(report_dir + '/far_allCut.npy', FAR)
# Save FAR plot with every veto

left_xlim = params_bkg.get('SAVE_THR', 0.5)       
        
filename = report_dir + '/FARs/far_everyCut.png'
ax.set_yscale('log')
ax.legend(fontsize=12)
ax.set_xlabel(statistic, fontsize=15)
ax.set_ylabel(r'FAR [$s^{-1}$]', fontsize=15)
ax.set_ylim(top=1e-6)
ax.set_xlim(left=left_xlim)
ax.tick_params(labelsize=10)
ax.set_ylim(auto=True)
plt.savefig(filename)
plt.close()

# Save results summary
with open(report_dir + '/results_bkg.yml', 'w') as f:
    yaml.dump(results, f, sort_keys=False)


# Generate html pages
print('Generate html pages...')
make_bkg_html(html_dir, report_dir, args.ifos, html_name=args.report)
print('Post-processing done for background estimation. See report pages in ' + html_dir + '.')
exit(0)









    
