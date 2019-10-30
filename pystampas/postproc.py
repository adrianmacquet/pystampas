#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Sep  4 14:54:00 2019

@author: amacquet
"""
import os
import warnings
import glob

import yaml
import numpy as np
import matplotlib.pyplot as plt

from pystampas.params import read_params
from pystampas.postproc_src import extract_triggers as ex
from pystampas.postproc_src import background as bkg
from pystampas.postproc_src import efficiency as inj

plt.style.use('seaborn')

warnings.filterwarnings("ignore")

trigger_type = np.dtype([('snr', np.float64), ('lambda', np.float64), ('snr1', np.float64), ('snr2', np.float64),  ('start', np.float64), \
                         ('stop', np.float64),  ('fmin', np.float64),  ('fmax', np.float64), \
                         ('ra', np.float64), ('dec', np.float64), ('det1', 'U2'), \
                         ('det2', 'U2'), ('realwin', np.int64), ('fakewin', np.int32)])

null_trigger = np.zeros(1, dtype=trigger_type)
null_trigger['det1'] = 'X1'
null_trigger['det2'] = 'X2'

def extract_trigger(search_dir, analysis, det1, det2):

    with open(search_dir + '/params/postproc.yml', 'r') as f:
        params = yaml.load(f, Loader=yaml.FullLoader)

    if analysis == 'BKG':
        os.makedirs(search_dir + '/stage2/results', exist_ok=True)
        ex.extract_triggers_bkg(search_dir + '/stage2', det1, det2)
    if analysis == 'INJ':
        os.makedirs(search_dir + '/inj/results', exist_ok=True)
        ex.extract_triggers_inj(search_dir + '/inj', params)

    if analysis == 'STAGE1':
        os.makedirs(search_dir + '/stage1/results', exist_ok=True)
        ex.extract_clusters(search_dir + '/stage1', params)


def post_process_inj(search_dir):

    # Read parameters
    with open(search_dir + '/params/inj.yml', 'r') as f:
        params = yaml.load(f, Loader=yaml.FullLoader)

    with open(search_dir + '/params/postproc.yml', 'r') as f:
        postproc_params = yaml.load(f, Loader=yaml.FullLoader)

    # Post-processing output will be put in the report/inj subfolder
    results_dir = search_dir +'/report/inj'

    os.makedirs(results_dir, exist_ok=True)
    os.popen('cp ' + search_dir + '/params/inj.yml '  + results_dir)
    os.popen('cp ' + search_dir + '/params/postproc.yml '  + results_dir)
    os.popen('cp ' + search_dir + '/analysis.yml '  + results_dir)
    os.popen('cp ' + search_dir + '/meta.yml '  + results_dir)

    for wvf in os.listdir(search_dir + '/inj/raw'):
        os.makedirs(results_dir + '/' + wvf, exist_ok=True)
        with open(os.environ['STAMPASDIR'] + '/waveforms/' + wvf +'.yml', 'r') as f:
            inj_params = yaml.load(f, Loader=yaml.FullLoader)

        # Read triggers and injs for all kinds of vetos
        for veto in postproc_params['VETOS']:
            fname_triggers = search_dir + '/inj/results/triggers_' + veto + '_' + wvf + '.txt'
            fname_injs = search_dir + '/inj/results/injs_' + veto + '_' + wvf + '.txt'
            triggers = np.loadtxt(fname_triggers, dtype=trigger_type, ndmin=1)
            injs = np.loadtxt(fname_injs)

            # Compute and plot efficiency for different vetos and p_lambda thresholds
            n_plots = len(postproc_params['THRESHOLDS'])
            fig, ax = plt.subplots(nrows=n_plots, ncols=2, sharey=True)

            for i, thr in enumerate(postproc_params['THRESHOLDS']):
                alphas, efficiency, errors = inj.compute_efficiency(triggers, injs, threshold=thr)
                title = 'Threshold = ' + str(thr)
                inj.plot_efficiency(ax[i,:],alphas, efficiency, errors, title, inj_params)

                data = np.vstack((alphas, efficiency, errors))
                np.savetxt(results_dir + '/' + wvf + '/eff_' + veto + '_' + str(thr) + '.txt', data)

            plt.tight_layout()
            fig.savefig(results_dir + '/' + wvf + '/efficiency_' + veto +'.png')


    # Missed / found

    # Diagnostic plots


def post_process_bkg(search_dir, det1, det2):

    # Read parameters
    with open(search_dir + '/params/stage2.yml', 'r') as f:
        params = yaml.load(f, Loader=yaml.FullLoader)

    with open(search_dir + '/params/postproc.yml', 'r') as f:
        postproc_params = yaml.load(f, Loader=yaml.FullLoader)

    # Post-processing output will be put in the report/inj subfolder
    results_dir = search_dir +'/report/bkg'

    os.makedirs(results_dir, exist_ok=True)
    os.popen('cp ' + search_dir + '/params/bkg.yml '  + results_dir)
    os.popen('cp ' + search_dir + '/params/postproc.yml '  + results_dir)
    os.popen('cp ' + search_dir + '/analysis.yml '  + results_dir)
    os.popen('cp ' + search_dir + '/meta.yml '  + results_dir)


    # Read triggers for all kind of vetos
    for veto in postproc_params['VETOS']:
        fname_triggers = search_dir + '/stage2/results/triggers_' + veto + '_' + det1 + det2 + '.npy'
        triggers = np.load(fname_triggers)
        # FAR
        b, f = bkg.compute_far(triggers, 174*86400*320)
        fname = results_dir + '/far_' + veto + '.png'
        bkg.plot_far(b, f, fname)

        # Loudest triggers


    # Diagnostic plots

def merge_psd(det):

    p = read_params('preproc')
    for i in range(len(p['DELTA_T'])):

        #freqs = np.empty(0)


        dt = p['DELTA_T'][i]
        df = p['DELTA_F'][i]
        folder = 'psd/' + det + '/RES-' + str(dt) + 's-' + str(df) + 'Hz'
        psd = np.zeros(int(dt * 1980))
        files = glob.glob(folder + '/psd*')
        N = len(files)
        for i, f in enumerate(files):
            if i % 100 == 0:
                print(str(i) + '/' + f)
            data = np.load(f)
            freqs = data[:,0]
            psd = psd + data[:,1] / N

        folder = 'report/psd/' +  det
        os.makedirs(folder, exist_ok=True)
        fname = folder + '/psd_RES-' + str(dt) + 's-' + str(df) + 'Hz'
        data = np.column_stack((freqs, psd))
        np.savetxt(fname, data)

        plt.plot(freqs, psd)
        plt.xlabel('Frequency [Hz]')
        plt.ylabel(r'Normalized SNR ($Y / \sigma$)')
        plt.savefig(fname + '.png')
        plt.close()











