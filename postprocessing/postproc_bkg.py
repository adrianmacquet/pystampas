#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Nov  8 09:26:52 2019

@author: amacquet
"""

import os
import glob
import sys
from itertools import permutations

import yaml
import numpy as np
import matplotlib.pyplot as plt

from pystampas.jobs import trigger_type
from generate_html import make_bkg_html

def run_background_postprocessing(ifos, html_dir):
    '''Performs post-processing for a background dag (extract triggers, apply vetos, compute FAR...)
    '''

    # Select results dir
    stage2_dir = input('Select background stage 2 directory (default : stage2/) :')
    if stage2_dir == '':
        stage2_dir = 'stage2'
    if not os.path.exists(stage2_dir):
        print(stage2_dir + ' not found.')
        sys.exit(1)

    inverted_order = ifos[2:] + ifos[:2]
    if not (os.path.exists(stage2_dir + '/' + ifos) or os.path.exists(stage2_dir + '/' + inverted_order)):
        print('Error : path to stage2 dag results not found.')
        sys.exit(1)

    # Extract triggers
    skip = input('Skip extract triggers (y/n) ? ')
    if not(skip == 'y' or skip == 'yes' or skip == True):
        extract_background_triggers(stage2_dir, ifos[2:], ifos[:2])

    # Read veto parameters
    with open('postprocessing/vetos.yml', 'r') as f:
        vetos = yaml.load(f, Loader=yaml.FullLoader)

    # Background analysis
    report_dir = 'report/' + stage2_dir
    os.makedirs(report_dir, exist_ok=True)
    analyze_background(stage2_dir + '/results', report_dir, ifos, vetos)

    # Generate html pages

    make_bkg_html(html_dir, ifos)

def extract_background_triggers(stage2_dir, det1, det2):
    """Extracts properties of triggers generated during stage 2 and save them into a single file.
    """

    os.makedirs(stage2_dir + '/results', exist_ok=True)
    all_triggers = np.empty(0, dtype=trigger_type)

    for d1, d2 in permutations([det1, det2]):
        print('Extracting BKG triggers from ' + stage2_dir + '/' + det1 + det2 + '...')

        triggers_dir = stage2_dir + '/' + d1 + d2 + '/summary'
        windows = os.listdir(triggers_dir)
        print(str(len(windows)) + ' windows to read.')
        if len(windows >= 100):
            print('This could take a while...')

        for i, w in enumerate(windows):
            if i % 50 == 0:
                print(str(i) + '/' + str(len(windows)))

            files = glob.glob(triggers_dir + '/' + w + '/*.npy')
            for f in files:
                try:
                    triggers = np.load(f)
                except ValueError:
                    print('Error : could not read file ' + f)
                all_triggers = np.append(all_triggers, triggers)

    fname = stage2_dir + '/results/triggers_' + det1 + det2 + '_symmetrized'
    np.save(fname, all_triggers)

    # Security in case detector order is inverted
    np.save(stage2_dir + '/results/triggers_' + det2 + det1 + '_symmetrized', all_triggers)

def analyze_background(results_dir, report_dir, ifos, vetos):
    """Performs analysis of background triggers. Outputs FAR curves and all kind of diagnostic
    plots.
    """

    print('Analyzing background triggers...')

    # Copy parameter files into the report directory
    os.popen('cp params/bkg.yml '  + report_dir)
    os.popen('cp params/preproc.yml '  + report_dir)
    os.popen('cp postprocessing/vetos.yml '  + report_dir)
    os.popen('cp analysis.yml '  + report_dir)
    os.popen('cp meta.yml '  + report_dir)

    # Read trigger file and lifetime
    fname_triggers = results_dir + '/triggers_' + ifos + '_symmetrized.npy'
    triggers = np.load(fname_triggers)
    triggers = triggers[triggers['fmin'] >= 100]
    with open('dag/BKG/lifetime_H1L1.txt', 'r') as f:
        data = f.read().splitlines()
        physical_time = float(data[0])
        lifetime = float(data[1])

    loudest = np.max(triggers['p_lambda'])
    dur = physical_time / 86400
    print('Physical duration of the analysis : ' + format(dur, '.2f') + ' day(s)')
    print('Lifetime : ' + format(lifetime/86400, '.2f') + ' day(s) (' + format(lifetime / 31536000)\
          + ' common year(s)).')
    print('Loudest trigger before vetos has statistic p_lambda of ' + format(loudest, '.2f') + \
          ' and FAR of ' + format(1/lifetime, '.2e') + '.')

    # Save basic results for html display
    results_stage2 = {'Total lifetime ': lifetime,
                      'Physical lifetime ': physical_time,
                      'FAR reached ': format(1/lifetime, '.2e') + 's^-1',
                      'Loudest trigger - No Cut ' : format(loudest, '.2f')
                      }

    # Vetos and FAR
    os.makedirs(report_dir + '/FARs', exist_ok=True)
    triggers_allCut = np.copy(triggers)

    labels = ['All triggers']
    all_triggers = [triggers]

    if 'UNBALANCED_ENERGY_DET1' in vetos:
        energy_ratio1 = triggers['snr1'] / triggers['snr2']
        er1 = triggers_allCut['snr1'] / triggers_allCut['snr2']

        threshold = vetos['UNBALANCED_ENERGY_DET1']['THR']
        n_unbalanced = len(energy_ratio1[energy_ratio1 >= threshold])
        print(str(n_unbalanced) + ' triggers removed for having E1 > ' + str(threshold) + ' E2.')

        triggers_allCut = triggers_allCut[er1 < threshold]
        unbalanced_triggers1 = triggers[energy_ratio1 >= threshold]
        print('Loudest trigger after unbalanced energy cut E1 >> E2 has p_lambda of ' \
              + format(np.max(triggers[energy_ratio1 < threshold]['p_lambda']), '.2f'))
        results_stage2['Loudest trigger after E1 >> E2 cut'] = \
        format(np.max(triggers[energy_ratio1 < threshold]['p_lambda']), '.2f')

        b,f = compute_far(triggers[energy_ratio1 < threshold]['p_lambda'], lifetime)
        fname = report_dir + '/FARs/far_' + ifos + '_unbalanced1.png'
        plot_far(b, f, fname, label='E1 <' + str(threshold) + 'E2')

        all_triggers.append(unbalanced_triggers1)
        labels.append('Vetoed by E1 >> E2')

    if 'UNBALANCED_ENERGY_DET2' in vetos:
        energy_ratio2 = triggers['snr2'] / triggers['snr1']
        er2 = triggers_allCut['snr2'] / triggers_allCut['snr1']

        threshold = vetos['UNBALANCED_ENERGY_DET2']['THR']
        n_unbalanced = len(energy_ratio2[energy_ratio2 >= threshold])
        print(str(n_unbalanced) + ' triggers removed for having E2 > ' + str(threshold) + ' E1')

        triggers_allCut = triggers_allCut[er2 < threshold]
        unbalanced_triggers2 = triggers[energy_ratio2 >= threshold]
        print('Loudest trigger after unbalanced energy cut E2 >> E1 has p_lambda of ' \
              + format(np.max(triggers[energy_ratio2 < threshold]['p_lambda']), '.2f'))
        results_stage2['Loudest trigger after E2 >> E1 cut'] = \
        format(np.max(triggers[energy_ratio2 < threshold]['p_lambda']), '.2f')

        b,f = compute_far(triggers[energy_ratio2 < threshold]['p_lambda'], lifetime)
        fname = report_dir + '/FARs/far_' + ifos + '_unbalanced2.png'
        plot_far(b, f, fname, label='E2 >' + str(threshold) + 'E1')

        all_triggers.append(unbalanced_triggers2)
        labels.append('Vetoed by E2 >> E1')


    if 'SNR_FRAC' in vetos:
        if vetos['SNR_FRAC']['STAGE'] == 'STAGE2':
            snrfrac = triggers['snrfrac1']
            snrfrac_allCut = triggers_allCut['snrfrac1']
            threshold = vetos['SNR_FRAC']['THR']
            n_high_snrfrac = len(snrfrac[snrfrac >= threshold])
            print(str(n_high_snrfrac) + ' triggers removed because of SNRfrac energy.')

            triggers_allCut = triggers_allCut[snrfrac_allCut < threshold]
            highSNRfrac_triggers = triggers[snrfrac >= threshold]
            print('Loudest trigger after SNRfrac cut has p_lambda of ' + \
                  format(np.max(triggers[snrfrac < threshold]['p_lambda']), '.2f'))
            results_stage2['Loudest trigger after SNRfrac cut'] = \
            format(np.max(triggers[snrfrac < threshold]['p_lambda']), '.2f')

            b,f = compute_far(triggers[snrfrac < threshold]['p_lambda'], lifetime)
            fname = report_dir + '/FARs/far_' + ifos + '_snrfrac.png'
            plot_far(b, f, fname, label='Passed SNRfrac cut')

            all_triggers.append(highSNRfrac_triggers)
            labels.append('Vetoed by SNRfrac')

    print('Loudest trigger after all cuts  has p_lambda of ' + \
          format(np.max(triggers_allCut['p_lambda']), '.2f'))
    results_stage2['Loudest trigger after all cuts'] = \
    format(np.max(triggers_allCut['p_lambda']), '.2f')


    with open(report_dir + '/results_stage2.yml', 'w') as f:
        yaml.dump(results_stage2, f, sort_keys=False)


    b, f = compute_far(triggers['p_lambda'], lifetime)
    fname = report_dir + '/FARs/far_' + ifos + '_noCut.png'
    plot_far(b, f, fname, label='No cut')

    b, f = compute_far(triggers_allCut['p_lambda'], lifetime)
    fname = report_dir + '/FARs/far_' + ifos + '_allCut.png'
    plot_far(b, f, fname, label='Passed all cuts')

    # Diagnostic plots
    os.makedirs(report_dir + '/diagnostic', exist_ok=True)
    diagnostic_plots(all_triggers, labels, report_dir + '/diagnostic')


def compute_far(statistic, lifetime=1):
    """Computes the false alarm rate curve for a list of triggers and a lifetime"""

    statistic[np.where(np.isnan(statistic))] = 0.0
    bins = np.linspace(np.min(statistic), np.max(statistic), 1000)
    N, stat = np.histogram(statistic,bins)
    N_cum = np.cumsum(N)

    N_cum_inv = np.max(N_cum) - N_cum

    far = N_cum_inv / lifetime

    return bins, far

def plot_far(bins, N, fname, label=''):

    bar_width = bins[1] - bins[0]
    x = np.zeros(len(N))
    for i, stat in enumerate(bins[:-1]):
        x[i] = 0.5*(bins[i]+bins[i+1])
    plt.bar(x,N,width = bar_width,color = 'b', label=label)
    plt.yscale('log')
    plt.ylabel(r'False Alarm Rate [$s^{-1}$]')
    plt.xlabel('$p_{\Lambda}$')
    plt.legend()
    plt.savefig(fname)
    plt.close()


def diagnostic_plots(all_triggers, labels, diagnostic_dir):
    '''Generates diagnostic plots for background analysis'''

    # Trigger distribution in t-f plane
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter((triggers['start'] + triggers['stop']) / 2,  (triggers['fmin'] + triggers['fmax']) / 2, marker='x', s=0.1, label=label)
    plt.xlabel('GPS time [s]')
    plt.ylabel('Mean frequency [Hz]')
    plt.savefig(diagnostic_dir + '/freq_vs_time.png')
    plt.title('Trigger repartition')
    plt.legend()
    plt.close()

    # p_lambda of time
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter((triggers['start'] + triggers['stop']) / 2, triggers['p_lambda'], marker='x', s=0.1, label=label)
    plt.xlabel('GPS time [s]')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.legend()
    plt.title(r'$p_{\Lambda}$ repartition in time')
    plt.savefig(diagnostic_dir + '/plambda_vs_time.png')
    plt.close()

    # SNR of time
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter((triggers['start'] + triggers['stop']) / 2, triggers['snr'], marker='x', s=0.1, label=label)
    plt.xlabel('GPS time [s]')
    plt.ylabel(r'$SNR_{\Gamma}$')
    plt.legend()
    plt.title(r'$SNR_{\Gamma}$ repartition in time')
    plt.savefig(diagnostic_dir + '/snr_vs_time.png')
    plt.close()

    # p_lambda distribution
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.hist(triggers['p_lambda'], 500, label=label)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.legend()
    plt.title(r'Distribution of $p_{\Lambda}$')
    plt.savefig(diagnostic_dir + '/hist_plambda.png')
    plt.close()

    # SNR distribution
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.hist(triggers['snr'], 500, label=label)
    plt.xlabel(r'$SNR_{\Gamma}$')
    plt.legend()
    plt.title(r'Distribution of $SNR_{\Gamma}$')
    plt.savefig(diagnostic_dir + '/hist_snr.png')
    plt.close()

    # RA distribution
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.hist(triggers['ra'], 500, label=label)
    plt.xlabel('Reconstructed RA [Hr]')
    plt.legend()
    plt.savefig(diagnostic_dir + '/hist_ra.png')
    plt.close()

    # DEC distribution
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.hist(triggers['dec'], 500, label=label)
    plt.xlabel('Reconstructed DEC [deg]')
    plt.legend()
    plt.savefig(diagnostic_dir + '/hist_dec.png')
    plt.close()


    #_, u = np.unique(triggers['start'], return_index=True)
    #clusters = triggers[u]


    # SNR vs plambda
    name = diagnostic_dir + '/snr_of_plambda.png'
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter(triggers['p_lambda'], np.sqrt(triggers['snr']), label=label, marker='x', s=0.1)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel(r'$SNR_{\Gamma}$')
    plt.yscale('log')
    plt.legend()
    plt.savefig(name)
    plt.close()

    # Autopowers of plambda
    name = diagnostic_dir + '/e1_of_plambda.png'
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter(triggers['p_lambda'], triggers['snr1'], label=label, marker='x', s=0.1)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel(r'$E_1$')
    plt.yscale('log')
    plt.legend()
    plt.savefig(name)
    plt.close()

    name = diagnostic_dir + '/e2_of_plambda.png'
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter(triggers['p_lambda'], triggers['snr2'], label=label, marker='x', s=0.1)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel(r'$E_2$')
    plt.legend()
    plt.yscale('log')
    plt.savefig(name)
    plt.close()

    # Residual energies of plambda
    name = diagnostic_dir + '/e1null_of_plambda.png'
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter(triggers['p_lambda'], np.abs(triggers['e1_null']), label=label, marker='x', s=0.1)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel(r'$E_1^0$')
    plt.legend()
    plt.yscale('log')
    plt.savefig(name)
    plt.close()

    name = diagnostic_dir + '/e2null_of_plambda.png'
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter(triggers['p_lambda'], np.abs(triggers['e2_null']), label=label, marker='x', s=0.1)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel(r'$E_2^0$')
    plt.yscale('log')
    plt.legend()
    plt.savefig(name)
    plt.close()

    # Autopowers comparison
    name = diagnostic_dir + '/e1_vs_e2.png'
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter(triggers['snr1'], triggers['snr2'], label=label, marker='x', s=0.1)
    plt.xlabel(r'$E_1$')
    plt.ylabel(r'$E_2$')
    plt.xscale('log')
    plt.yscale('log')
    plt.legend()
    plt.savefig(name)
    plt.close()

    #--Focus on loud triggers--#
    thr = 3.0
    # Trigger distribution in t-f plane
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        louds = triggers[triggers['p_lambda'] >= thr]
        label = labels[i]
        plt.scatter((louds['start'] + louds['stop']) / 2, louds['fmin'], marker='x', s=0.1, label=label)
    plt.xlabel('GPS time [s]')
    plt.ylabel('fmin [Hz]')
    plt.savefig(diagnostic_dir + '/louds_fmin_vs_time.png')
    plt.title('Loud triggers repartition - fmin')
    plt.legend()
    plt.close()

    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        louds = triggers[triggers['p_lambda'] >= thr]
        label = labels[i]
        plt.scatter((louds['start'] + louds['stop']) / 2, louds['fmax'], marker='x', s=0.1, label=label)
    plt.xlabel('GPS time [s]')
    plt.ylabel('fmax [Hz]')
    plt.savefig(diagnostic_dir + '/louds_fmax_vs_time.png')
    plt.title('Loud triggers repartition - fmax')
    plt.legend()
    plt.close()

    # duration vs df
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        louds = triggers[triggers['p_lambda'] >= thr]
        label = labels[i]
        plt.scatter(louds['stop'] - louds['start'], louds['fmax'] - louds['fmin'], marker='x', s=0.1, label=label)
    plt.xlabel('Duration [s]')
    plt.ylabel('Frequency width [Hz]')
    plt.savefig(diagnostic_dir + '/louds_df_vs_dur.png')
    plt.title('Loud triggers df vs duration')
    plt.legend()
    plt.close()

    # autopowers
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        louds = triggers[triggers['p_lambda'] >= thr]
        label = labels[i]
        plt.scatter(louds['snr1'], louds['snr2'], marker='x', s=0.1, label=label)
    plt.xlabel(r'$E_1$')
    plt.ylabel(r'$E_2$')
    plt.xscale('log')
    plt.yscale('log')
    plt.savefig(diagnostic_dir + '/louds_e1_vs_e2.png')
    plt.title('Loud triggers autopowers')
    plt.legend()
    plt.close()












