#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr  6 15:32:08 2021

@author: amacquet
"""
import os
import argparse
import yaml

import pandas as pd
import numpy as np

from pystampas.params import read_inj_params
from pystampas.utils import compute_waveform_energy

from plots import plot_efficiency, make_diagnostic_plots_inj
from functions import compute_efficiency, compute_hrss50
from generate_html import make_inj_html
def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('path', type=str)
    parser.add_argument('ifos', type=str)
    parser.add_argument('--threshold', type=float, help='Threshold on plambda to recover injections')
    parser.add_argument('--distance', type=float, help='Nominal distance for ad hoc waveforms [Mpc]')

    args=parser.parse_args()

    return args

args = parse_input()

print('Set up report directory for INJ dag...\n')

inj_dir = args.path
ifos = args.ifos
waveforms = os.listdir(inj_dir + '/' + ifos)

report_dir = 'report/inj'
os.makedirs(report_dir + '/params', exist_ok=True) 
os.popen('cp analysis.yml '  + report_dir + '/params')
os.popen('cp meta.yml '  + report_dir + '/params')
os.popen('cp params/inj.yml '  + report_dir + '/params')
os.popen('cp params/waveforms.yml '  + report_dir + '/params')

if os.path.exists('frequencies'):
    os.popen('cp -r frequencies/ ' + report_dir + '/params')

if args.threshold:
    threshold = args.threshold
else:
    threshold = 0.00001
    print('Warning : no threshold defined for injections recovery. Set to 0+.')
    
if args.distance:
    distance_adhoc = args.distance
else:
    distance_adhoc = 1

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

with open(report_dir + '/inj_infos.yml', 'r') as f:
    inj_infos = yaml.load(f, Loader=yaml.FullLoader)
inj_infos['THRESHOLD'] = threshold
with open(report_dir + '/inj_infos.yml', 'w') as f:
    inj_infos = yaml.dump(inj_infos, f)

# Summary arrays
hrss_50 = []
dist_50 = []
energy_50 = []
hrss_0 = []
dist_0 = []
energy_0 = []
mean_freqs = []
durations = []

for wvf in waveforms:

    print('Waveform ' + wvf)
    # Prepare report directory
    os.makedirs(report_dir + '/' + wvf, exist_ok=True)
    os.makedirs(report_dir + wvf + '/diagnostic', exist_ok=True)
    os.makedirs(report_dir + wvf + '/efficiency', exist_ok=True)

    inj_params = read_inj_params(wvf)
    
    # Read results
    triggers_noCut = np.load(inj_dir + '/results/triggers_' + ifos + '_' + wvf + '_allCut.npy')
    triggers_allCut = np.load(inj_dir + '/results/triggers_' + ifos + '_' + wvf + '_allCut.npy')
        
    injections = pd.read_pickle(inj_dir + '/results/injections_' + ifos + '_' + wvf + '.pickle')
    
    # Compute efficiency
    print(len(triggers_allCut))
    print(len(injections))
    alphas, efficiency, errors = compute_efficiency(triggers_allCut, injections, threshold=threshold)
    injections['found'] = False
    mask = (triggers_allCut['p_lambda'] >= threshold)
    injections.loc[mask, 'found'] = True
    # Get physical quantities from amplitude factors
    
    # Conversions memo :
    # injected time serie : sqrt(alpha) *  (see pystampas.injections.Injection l 132)
    # hrss ~ h              -> scales like sqrt(alpha)
    # energy ~ (dh / dt)**2 -> scales like alpha
    # distance ~ 1 / h      -> scales like 1 / sqrt(alpha)

    hrss0 = inj_params['HRSS'] # hrss corresponding to alpha = 1
    hrss = hrss0 * np.sqrt(alphas)
    hrss50 = compute_hrss50(hrss, efficiency, errors)
    alpha50 = (hrss50 / inj_params['HRSS'])**2 
    
    # Distance [Mpc]
    if distance_adhoc != 0 and inj_params['DISTANCE'] == 'adhoc':
        distance0 = distance_adhoc
    else:
        distance0 = inj_params['DISTANCE']
    distances = distance0 / np.sqrt(alphas)
    distance50  = distance0 / np.sqrt(alpha50)

    # Energy (depends on distance) [Solar masses]
    energy_dic = inj_params.get('ENERGY', 0)
    energy0 = compute_waveform_energy(wvf, distance0)
    energy50 = energy0 * alpha50
    energies = energy0 * alphas
    if not np.isclose(energy_dic, energy0, rtol=1e-2) and inj_params['DISTANCE'] != 'adhoc':
        print('Warning : signal energy computed from strain data differs from the value \
given in the waveforms dictionary (' + format(energy0, '.2e') + ' instead of '\
+ format(energy_dic, '.2e') + ').')

    # Display results
    mf = 0.5 * (inj_params['FMIN'] + inj_params['FMAX'])
    mean_freqs.append(mf)
    durations.append(inj_params['DURATION'])

    hrss_50.append(format(hrss50, '.2e'))
    dist_50.append(format(distance50, '.2f'))
    energy_50.append(format(energy50, '.2e'))

    hrss_0.append(format(hrss0, '.2e'))
    dist_0.append(format(distance0, '.2f'))
    energy_0.append(format(energy0, '.2e'))
    print('\n')
    print('hrss @50% : ' + format(hrss50, '.3e') + '.')
    print('distance @50% : ' + format(distance50, '.3e') + ' Mpc.')
    print('energy @50% : ' + format(energy50, '.3e') + ' Msun.')

    # Plot efficiency curves
    print('\nPlot efficiency curves...')
    save_dir = report_dir + '/' + wvf + '/efficiencies'
    os.makedirs(save_dir, exist_ok=True)
    
    plot_efficiency(hrss, efficiency, errors, 'hrss', hrss50, save_dir + '/efficiency_hrss_' + str(threshold) + '.png')
    plot_efficiency(distances, efficiency, errors, 'distance', distance50, save_dir + '/efficiency_dist_' + str(threshold) + '.png')
    plot_efficiency(energies, efficiency, errors, 'energy', energy50, save_dir + '/efficiency_energy_' + str(threshold) + '.png')

    # Save efficiency results
    data = np.column_stack((alphas, efficiency, errors))
    np.savetxt(report_dir + '/' + wvf + '/eff_' + str(threshold) + '.txt', data, \
               fmt='%.3e %.3f %.5f', header='ALPHA \t Efficiency \t Error')

    # Make diagnostic plots
    print('Make diagnostic plots...')
    save_dir = report_dir + '/' + wvf + '/diagnostic'
    os.makedirs(save_dir, exist_ok=True)
    make_diagnostic_plots_inj(triggers_allCut, injections, save_dir, inj_params)

    print('Done for waveform ' + wvf + '.\n')


# Save summary of results for each waveform
results = np.array([waveforms, hrss_0, dist_0, energy_0, hrss_50, dist_50, energy_50,\
                mean_freqs, durations])
header = 'Waveform hrss0 dist0 energy0 hrss50 dist50 energy50 f0 dur'
np.savetxt(report_dir + '/results.txt', np.transpose(results), \
       fmt='%s', header=header)

# Generate html pages
make_inj_html(html_dir, report_dir, args.ifos)


print('Job done.\n')


