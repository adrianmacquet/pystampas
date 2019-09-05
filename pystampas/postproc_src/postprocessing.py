#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Sep  4 15:15:26 2019

@author: amacquet
"""

import os
import yaml
from efficiency import *

def post_process_inj(title, project_folder=os.getcwd()):

    # Read parameters
    with open(project_folder + '/params/inj.yml', 'r') as f:
        params = yaml.load(f, Loader=yaml.FullLoader)

    with open(project_folder + '/params/postproc.yml', 'r') as f:
        postproc_params = yaml.load(f, Loader=yaml.FullLoader)

    # Post-processing output will be put in the report/inj subfolder
    results_folder = project_folder +'/report/inj'

    os.makedirs(results_folder, exist_ok=True)
    os.popen('cp ' + project_folder + '/params/inj.yml '  + results_folder)
    os.popen('cp ' + project_folder + '/analysis.yml '  + results_folder)
    os.popen('cp ' + project_folder + '/meta.yml '  + results_folder)

    for wvf in os.listdir(project_folder + '/inj'):
        os.makedirs(results_folder + '/' + wvf, exist_ok=True)
        with open(os.environ['STAMPASDIR'] + '/waveforms/' + wvf +'.yml', 'r') as f:
            inj_params = yaml.load(f, Loader=yaml.FullLoader)

        # Extract triggers
        triggers, injs = extract_triggers_inj(project_folder + '/inj/' + wvf, params['INJ']['N_INJ'])

        # Compute and plot efficiency for different vetos and p_lambda thresholds

        n_plots = len(postproc_params['THRESHOLDS'])

        fig, ax = plt.subplots(nrows=n_plots, ncols=2, sharey=True)

        for i, thr in enumerate(postproc_params['THRESHOLDS']):
            alphas, efficiency, errors = compute_efficiency(triggers, injs, threshold = thr)
            title = 'Threshold = ' + str(thr)
            plot_efficiency(ax[i,:],alphas, efficiency, errors, title, inj_params)

        plt.tight_layout()
        fig.savefig(results_folder + '/' + wvf + '/efficiency.png')
        # Missed / found

        # Diagnostic plots

