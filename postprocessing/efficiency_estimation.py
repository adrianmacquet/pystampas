#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Compute detection efficiency for each waveform, make diagnostic plots and generate HTML pages.
"""

import os
import argparse
import yaml

import numpy as np
from scipy.optimize import curve_fit
from scipy.interpolate import interp1d
from scipy.special import gamma

from pystampas.params import read_inj_params, read_params
from pystampas.utils import compute_waveform_energy

from plots import plot_efficiency, make_diagnostic_plots_bkg, make_diagnostic_plots_inj
from generate_html import make_inj_html

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('path', type=str)
    parser.add_argument('ifos', type=str)
    parser.add_argument('--threshold', type=float, help='Threshold on plambda to recover injections')
    parser.add_argument('--distance', type=float, help='Nominal distance for ad hoc waveforms [Mpc]')

    args=parser.parse_args()

    return args


def compute_errorbar(efficiency, N_inj_recovered, N_inj_total, verbose=False):
    """Compute standard deviation of the estimator for detection efficiency
    using the Bayesian approach defined in 10.2172/15017262.
    """
    eff = np.linspace(0, 1, 1000)
    
    def p(eff, n_rec, n_inj):
        result = gamma(n_inj+2) / (gamma(n_rec + 1) * gamma(n_inj - n_rec + 1))*eff**n_rec * (1-eff)**(n_inj-n_rec)
        return result

    p_of_eff = p(eff, N_inj_recovered, N_inj_total)
    
    s_peff = np.sort(p_of_eff)
    res = np.cumsum(s_peff) / np.sum(p_of_eff)
    
    result = len(res[res>1-0.685]) / len(res) # 0.685 if for 1 sigma error bar
    error = result / 2
    
    if verbose==True:
        print('Compute Bayesian error bar for efficiency estimation:')
        print('Total injections: ' + str(N_inj_total))
        print('Recovered: ' + str(N_inj_recovered))
        print('Estimator for efficiency: ' + str(efficiency))
        print('Standard deviation of estimator: ' + str(error))
        
    return error

def compute_efficiency(alphas, path, statistic='p_lambda', threshold=0.1):
    """Compute detection efficiency for a given waveform.
    
    Parameters
    ----------
    triggers : [trigger_type]
        Most significant trigger matched with each injection.
    injs : [inj_type]
        Injections characteristics.
    threshold : float
        Detection threshold over which injections are considered recovered.
        
    Returns
    -------
    alphas : [float]
        Amplitude factors
    efficiency : [float]
        Detection efficiency
    errors : [float]
        Error bars over detection efficiency
    """

    efficiency = np.zeros(len(alphas))
    errors = np.zeros(len(alphas))

    # Loop over alpha factors
    for j, alpha in enumerate(alphas):

        filename = path + '/triggers_' + str(alpha) + '_allCut.npy'
        triggers = np.load(filename)
        stat = triggers[statistic]
        n_recovered = len(triggers[stat >= threshold])
        efficiency[j] = n_recovered / len(triggers)
        
        # Compute 1 sigma error bar
        error = compute_errorbar(efficiency[j], n_recovered, len(triggers))
        errors[j] = error

    order = np.argsort(alphas)
    alphas = np.sort(alphas)
    efficiency = efficiency[order]
    errors = errors[order]

    return alphas, efficiency, errors

def compute_hrss50(hrss, eff, err):
    """Compute hrss@50%
    
    Parameters
    ----------
    hrss : [float]
        Array containing hrss.
    eff : [float]
        Array containing efficiencies.
    err : [float]
        Array containing error over efficiencies.
    
    Returns
    -------
    hrss_50 : float
        Estimated value of hrss for which detection efficiency is 0.5.
        
    Notes
    -----
    Two methods are used to modelize eff(hrss). The first one tries to fit a sigmoid to the
    data while the second one uses an interpolation.
    """
    
    def logistic_curve(x, k , x0):
        return 1 / (1 + np.exp(-k * (x - x0)))
    try:
        popt, pcov = curve_fit(logistic_curve, np.log10(hrss), eff, p0=[5, np.mean(np.log10(hrss))])
        hrss_50 = 10**popt[1]
    except:
        hrss_50 = -1
        print('Warning : fit for efficiency curve did not converge. Using interpolate instead.')
        
    # Compute hrss@50% with interpolation
    x = np.log10(hrss)
    f = interp1d(x, eff)
    xx = np.linspace(np.min(x), np.max(x), 1000)
    yy = np.abs(f(xx) - 0.5)
    i_min = np.argmin(yy)
    
    hrss_50_2 = 10**xx[i_min]
        
    if hrss_50 == -1:
        return hrss_50_2
    else:
        if not np.isclose(np.log10(hrss_50), np.log10(hrss_50_2), atol=0.2):
            print('Warning : curve fit and interpolation give different values for hrss50 :')
            print('Curve fit : ' + format(hrss_50), '.2e')
            print('Interpolation : ' + format(hrss_50_2), '.2e')
            print('You should check efficiency plot.')
            
    return hrss_50

def update_injections(injections, triggers, statistic='p_lambda', threshold=0.1):
    
    found = np.where(triggers[statistic] >= threshold)
    injections[found]['found'] = True
    return injections
## - MAIN SCRIPT - ##

args = parse_input()

print('Set up report directory for INJ dag...\n')

inj_dir = args.path
ifos = args.ifos
waveforms = os.listdir(inj_dir + '/' + ifos)

report_dir = 'report/inj'

# Copy dag informations
with open('analysis.yml', 'r') as f:
    analysis = yaml.load(f, Loader=yaml.FullLoader)

default_html = '/home/' + os.environ['USER'] + '/public_html/PySTAMPAS/' +  \
os.path.split(os.getcwd())[-1]
html_dir = analysis.get('HTML_DIR', default_html)

with open('meta.yml', 'r') as f:
    meta = yaml.load(f, Loader=yaml.FullLoader)

analysis['Detectors'] = args.ifos
analysis['User'] = meta['USER']
analysis['Pipeline version'] = meta['PIPELINE VERSION']
analysis['Project directory'] = os.getcwd()

with open(report_dir + '/dag_infos.yml', 'w') as f:
    yaml.dump(analysis, f, sort_keys=False)

# Copy parameter files into the report directory
os.popen('cp -r params report/')

# Parse optional arguments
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


with open(report_dir + '/vetos_used.yml', 'r') as f:
    vetos = yaml.load(f, Loader=yaml.FullLoader)
vetos['Detection threshold'] = threshold
with open(report_dir + '/vetos_used.yml', 'w') as f:
    yaml.dump(vetos, f)

p = read_params('inj')
statistic = p.get('DETECTION_STATISTIC', 'p_lambda')
print('Detection statistic to compute efficiency: ' + statistic)
# Summary arrays
hrss_50 = []
dist_50 = []
energy_50 = []
hrss_0 = []
dist_0 = []
energy_0 = []
mean_freqs = []
durations = []

# LOOP OVER WAVEFORMS

for wvf in waveforms:

    print('Waveform ' + wvf)
    # Prepare report directory
    os.makedirs(report_dir + '/' + wvf, exist_ok=True)
    os.makedirs(report_dir + '/' + wvf + '/diagnostic', exist_ok=True)
    os.makedirs(report_dir + '/' + wvf + '/efficiency', exist_ok=True)

    inj_params = read_inj_params(wvf)
    
    # Read results
    #triggers_noCut = np.load(inj_dir + '/results/triggers_' + ifos + '_' + wvf + '_noCut.npy')
    triggers_allCut = np.load(inj_dir + '/results/triggers_' + wvf + '_allCut.npy')
    injections = np.load(inj_dir + '/results/injections_' + wvf + '.npy')
    
    # Compute efficiency
    path_to_triggers = inj_dir + '/results/' + wvf 
    wvf_dir = inj_dir + '/' + ifos + '/' + wvf
    alphas = os.listdir(wvf_dir)
    alphas = np.array(alphas).astype(float)
    alphas, efficiency, errors = compute_efficiency(alphas, path_to_triggers, statistic=statistic, \
                                                    threshold=threshold)
    injections = update_injections(injections, triggers_allCut, statistic=statistic, threshold=threshold)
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
    make_diagnostic_plots_bkg(triggers_allCut, save_dir)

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


