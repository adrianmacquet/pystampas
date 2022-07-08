#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Post-processing script for INJ dag.

"""

import os
import sys
import argparse
import numpy as np
import yaml
from pystampas.params import read_params, read_inj_params, read_yaml

from vetos import remove_frequency, apply_SNRfrac, apply_Rveto, apply_DQveto, \
    apply_CutLowFreq, remove_bkg_triggers
from inj_functions import match_injection, compute_efficiency, \
    update_injections, compute_hrss50, compute_hrss_at_eff
from utils import check_dag_metrics, get_analysis_params, check_inj_output
from pystampas.trigger import trigger_2det_type, trigger_3det_type
from bkg_functions import merge_triggers
from inj_plots import plot_efficiency, make_diagnostic_plots_inj
from generate_html import make_inj_html
inj_type = np.dtype([('alpha', float), ('start', float), ('ra', float), ('dec', float), \
                     ('iota', float), ('psi', float), ('found', bool), ('snr', float)])

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('params_file', type=str, help='Path to parameters file\
                        used by INJ jobs')

    parser.add_argument('--skip_associate', action='store_true', \
                        help='Skip associating triggers with injections')
    # Define vetos here
    parser.add_argument('--notch', nargs='+', type=float, \
                        help='Remove triggers at specific frequencies')
    parser.add_argument('--SNRfrac', \
                        type=float, help='Apply SNRfrac veto')
    parser.add_argument('--Rveto', type=float, help='Apply Rveto')
    parser.add_argument('--DQflags', nargs='+', type=str, \
                        help='Apply DQveto for the given detectors')
    parser.add_argument('--CutLowFreq', type=float, \
                        help='Remove low frequency triggers')
    parser.add_argument('--threshold', type=float, \
                        help='Threshold on the detection statistic to recover injections')
    parser.add_argument('--distance', type=float, default=1,\
                        help='Nominal distance for ad hoc waveforms [Mpc]')
    parser.add_argument('--use_dry', action='store_true',\
                        help='Remove background triggers found in dry run')

    args=parser.parse_args()

    return args

args = parse_input()

print('\nRun postprocessing for INJ dag\n')

# Read parameters and prepare output directories
print('Read parameters file ' + args.params_file)
p = read_params(args.params_file, analysis_type='inj')

save_dir = p.get('MERGED_TRIGGERS_DIR', 'inj/results')
report_dir = p.get('INJ_REPORT_DIR', 'report/inj')

os.makedirs(save_dir, exist_ok=True)
os.makedirs(report_dir, exist_ok=True)

print('Output of INJ jobs: ' + p['INJ_DIR'])
print('Path to merged clusters: ' + save_dir)
print('Report directory: ' + report_dir)


# Check DAG completion
print('\nCheck DAG output files...')
dag_file = p['DAG_DIR'] + '/' + p['DAG_FILE_INJ']

metrics = check_dag_metrics(dag_file) 

with open(report_dir + '/dag_metric.yml', 'w') as f:
    yaml.dump(metrics, f)

# Create and save a summary of the analysis
analysis_params = get_analysis_params(p)
with open(report_dir + '/analysis_params.yml', 'w') as f:
    yaml.dump(analysis_params, f)

# Copy parameter files into the report directory
os.popen('cp -r params ' + report_dir)

# Check output of background DAG and get lifetime
print('\nCheck that all required injections have been performed..')

check_inj_output(p)


## PART 1 - Associate injections - ##
print('\nAssociate injections with triggers (1 to 1 correspondence)...')

waveforms_dic = read_yaml(p['WAVEFORM_LIST'])
waveforms = list(waveforms_dic.keys())
statistic = p.get('DETECTION_STATISTIC', 'p_lambda') # Detection statistic to use

ifos = p['IFOS']
if len(ifos) == 2:
    trigger_dtype = trigger_2det_type
elif len(ifos) == 3:
    trigger_dtype = trigger_3det_type


vetos = {'noCut': 'default'}
result_dir = p['MERGED_TRIGGERS_DIR']

n_inj = p['INJ']['N_INJ']

filename = p['DAG_DIR'] + '/injection_parameters.txt'
try:
    injections = np.genfromtxt(filename)
except Exception as e:
    print(e)
    print('Error: could not read file ' + filename + '.')
    sys.exit(1)

if args.skip_associate == False:
    # Loop over each waveform
    for wvf in waveforms:
        print('Waveform : ' + wvf)
    
        wvf_dir = p['INJ_DIR'] + '/' +  wvf
        wvf_params = read_inj_params(wvf)
        alphas = os.listdir(wvf_dir)
        
        os.makedirs(result_dir, exist_ok=True)
    
        n_alphas = len(alphas)
        
        all_triggers =  np.empty(0, dtype=trigger_dtype) 
    
        injections_list = []
        
        # Loop over amplitude factors and merge triggers
        for j, alpha in enumerate(alphas):
            if float(alpha) == 0:
                continue # Dry run

            print('Amplitude factor ' + str(j) + '/' + str(len(alphas)), end='\r')
    
            good_triggers_noCut =  np.empty(0, dtype=trigger_dtype) # Without post-processing vetos
            good_triggers_allCut =  np.empty(0, dtype=trigger_dtype) # After post-processing vetos

    
            triggers_dir = wvf_dir + '/' + alpha
            triggers_noCut = merge_triggers(triggers_dir) 
            triggers_allCut = triggers_noCut.copy()
            
            # Apply post-processing vetos to the triggers
            if args.notch is not None:
                for f in args.notch:
                    triggers_allCut = remove_frequency(triggers_allCut, f)
    
                vetos['notch'] = args.notch
    
            if args.DQflags is not None:
            
                for ifo in args.DQflags:
                    filename = 'DQflags/vetoed_segments_' + ifo + '.txt'
                    triggers_allCut = apply_DQveto(triggers_allCut, ifo, filename)
        
                vetos['DQflags'] = True 
    
            if args.CutLowFreq is not None:
                triggers_allCut = apply_CutLowFreq(triggers_allCut, args.CutLowFreq)
                vetos['CutLowFreq'] = args.CutLowFreq
                
            if args.SNRfrac is not None:
                triggers_allCut = apply_SNRfrac(triggers_allCut, args.SNRfrac)
                vetos['SNRfrac'] = args.SNRfrac
    
            if args.Rveto is not None:
                triggers_allCut = apply_Rveto(triggers_allCut, args.Rveto)
                vetos['Rveto'] = args.Rveto
    
            if args.use_dry:
                dry_dir = wvf_dir + '/0.00e+00'
                if os.path.exists(dry_dir):
                    triggers_dry = merge_triggers(dry_dir) 
                    triggers_allCut = remove_bkg_triggers(triggers_allCut, triggers_dry)
                    vetos['Dry run'] = True
                else:
                    print('Warning: cannot found dry run directory ' + dry_dir + '.')
            # Match each injection with the corresponding trigger

            for i in range(len(injections)):
                
                # Read injection snr file
                network_snr = 0
                filename_snr = triggers_dir + '/snr_' + str(i) + '.txt'

                snrs = np.loadtxt(filename_snr, dtype=str)
                snrs_val = snrs[:,1].astype(float)
                
                for snr in snrs_val:
                    network_snr += snr**2
                network_snr = np.sqrt(network_snr)
                
                start = injections[i,0]
                injj = (alpha, start, injections[i,1], injections[i,2], injections[i,3], \
                        injections[i,3], False, network_snr)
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
            #np.save(result_dir + '/triggers_' + str(alpha) + '_allCut', good_triggers_allCut)
            #np.save(result_dir + '/triggers_' + str(alpha) + '_noCut', good_triggers_noCut)
    
        injections_list = np.array(injections_list, dtype=inj_type)
        np.save(p['MERGED_TRIGGERS_DIR'] + '/triggers_' + wvf + '_allCut', all_triggers)
        np.save(p['MERGED_TRIGGERS_DIR'] + '/injections_' + wvf, injections_list)

print('Done associate injections.\n')
print('Compute detection efficiency for each waveform...')

if args.threshold is not None:
    threshold = float(args.threshold)
    vetos['Threshold'] = args.threshold
else:
    threshold = 0.0001
with open(report_dir + '/vetos.yml', 'w') as f:
    yaml.dump(vetos, f, sort_keys=False)

# Summary arrays
hrss_90 = []
dist_90 = []
hrss_50 = []
dist_50 = []
hrss_0 = []
dist_0 = []
mean_freqs = []
durations = []

results_dir = p['MERGED_TRIGGERS_DIR']

# LOOP OVER WAVEFORMS
for wvf in waveforms:

    print('Waveform: ' + wvf)
    
    # Prepare report directory
    os.makedirs(report_dir + '/' + wvf, exist_ok=True)
    os.makedirs(report_dir + '/' + wvf + '/diagnostic', exist_ok=True)
    os.makedirs(report_dir + '/' + wvf + '/efficiency', exist_ok=True)

    inj_params = read_inj_params(wvf)
    
    # Read results (just allCut for the moment)
    triggers_allCut = np.load(results_dir + '/triggers_' + wvf + '_allCut.npy')
    injections = np.load(results_dir + '/injections_' + wvf + '.npy')
    
    # Compute efficiency for each amplitude factor
    alphas = waveforms_dic[wvf]
    alphas = np.array(alphas).astype(float)
    alphas, efficiency, errors = compute_efficiency(triggers_allCut, injections,\
statistic=statistic, threshold=threshold)


    injections = update_injections(injections, triggers_allCut, statistic=statistic, threshold=threshold)
    # Get physical quantities from amplitude factors
    
    # Conversions memo :
    # injected time serie : sqrt(alpha) * h (see pystampas.injections.Injection l 132)
    # hrss ~ h              -> scales like sqrt(alpha)
    # energy ~ (dh / dt)**2 -> scales like alpha
    # distance ~ 1 / h      -> scales like 1 / sqrt(alpha)

    hrss0 = inj_params['HRSS'] # hrss corresponding to alpha = 1, written in the waveform description file
    hrss = hrss0 * np.sqrt(alphas)
    
    hrss50 = compute_hrss50(hrss, efficiency, errors)
    alpha50 = (hrss50 / inj_params['HRSS'])**2 
    
    hrss90 = compute_hrss_at_eff(hrss, efficiency, errors, 0.9)
    alpha90 = (hrss90 / inj_params['HRSS'])**2 

    # Distance [Mpc]
    distance_adhoc = args.distance
    if distance_adhoc != 0 and inj_params['DISTANCE'] == 'adhoc':
        distance0 = distance_adhoc
    else:
        distance0 = inj_params['DISTANCE'] # Distance corresponding to alpha = 1
    distances = distance0 / np.sqrt(alphas)
    distance50  = distance0 / np.sqrt(alpha50)
    distance90  = distance0 / np.sqrt(alpha90)

    # Energy (depends on distance) [Solar masses]
    # energy_dic = inj_params.get('ENERGY', 0)
    # energy0 = compute_waveform_energy(wvf, distance0)
    # energy50 = energy0 * alpha50
    # energies = energy0 * alphas
    
    # Safety check
#     if not np.isclose(energy_dic, energy0, rtol=1e-2) and inj_params['DISTANCE'] != 'adhoc':
#         print('Warning : signal energy computed from strain data differs from the value \
# given in the waveforms dictionary (' + format(energy0, '.2e') + ' instead of '\
# + format(energy_dic, '.2e') + ').')

    # Display and save results
    mf = 0.5 * (inj_params['FMIN'] + inj_params['FMAX'])
    mean_freqs.append(mf)
    durations.append(inj_params['DURATION'])

    hrss_50.append(format(hrss50, '.2e'))
    dist_50.append(format(distance50, '.2f'))

    hrss_90.append(format(hrss90, '.2e'))
    dist_90.append(format(distance90, '.2f'))

    hrss_0.append(format(hrss0, '.2e'))
    dist_0.append(format(distance0, '.2f'))
    print('hrss @50% : ' + format(hrss50, '.3e') + '.')
    print('distance @50% : ' + format(distance50, '.3e') + ' Mpc.\n')
    data = np.column_stack((alphas, efficiency, errors))
    np.savetxt(report_dir + '/' + wvf + '/eff_' + str(threshold) + '.txt', data, \
               fmt='%.3e %.3f %.5f', header='ALPHA \t Efficiency \t Error')

    # Make plots
    eff_dir = report_dir + '/' + wvf + '/efficiency'
    os.makedirs(eff_dir, exist_ok=True)
    
    plot_efficiency(hrss, efficiency, errors, 'hrss', hrss50, eff_dir + '/efficiency_hrss_' + str(threshold) + '.png')
    plot_efficiency(distances, efficiency, errors, 'distance', distance50, eff_dir + '/efficiency_dist_' + str(threshold) + '.png')

    diagnostic_dir = report_dir + '/' + wvf + '/diagnostic'
    os.makedirs(diagnostic_dir, exist_ok=True)
    make_diagnostic_plots_inj(triggers_allCut, injections, diagnostic_dir\
                              , inj_params, statistic)


# Save summary of results for each waveform
results = np.array([waveforms, hrss_0, dist_0, hrss_50, dist_50,\
                    hrss_90, dist_90, mean_freqs, durations])
header = 'Waveform hrss0 dist0 energy0 hrss50 dist50 hrss90 dist90 energy50 f0 dur'
np.savetxt(report_dir + '/results.txt', np.transpose(results), \
       fmt='%s', header=header)

print('\nGenerate HTML report pages...')
html_dir = p['HTML_DIR'] + '/injections'
make_inj_html(html_dir, report_dir)


