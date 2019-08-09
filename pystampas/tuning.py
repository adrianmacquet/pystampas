#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Jul 30 16:29:24 2019

@author: amacquet
"""

import os

import yaml
import numpy as np

from pystampas.preproc import preproc_for_one_window
from pystampas.stage1 import  stage1_inj
from pystampas.params import read_params

#p = yaml.load(open('/home/amacquet/PyStampas/tuning/tuning_1/params/tuning.yml','r'))
#p['BURSTEGARD']['THR'] = 2.0
#p['BURSTEGARD']['RADIUS'] = 2

def analyze_window(win_id, params):

    params_inj = params['INJ']
    det = params['DET']
    start = params['START']
    stop = params['STOP']

    ftmaps = preproc_for_one_window(det, start, stop, params, injection_params=params_inj)
    clusters = stage1_inj(ftmaps, det, start, stop, params)

    # Save clusters
    folder = params['CLUSTER_DIR'] + '/' + str(params['BURSTEGARD']['THR']) + '/' \
    + str(params['BURSTEGARD']['RADIUS'])

    os.makedirs(folder, exist_ok=True)

    fname = folder + '/clusters_' + str(win_id) + '.txt'

    fmin = list(cl.fmin for cl in clusters)
    fmax = list(cl.fmax for cl in clusters)
    start = list(cl.start for cl in clusters)
    stop = list(cl.stop for cl in clusters)
    npix = list(cl.nb_pix for cl in clusters)
    snr = list(cl.compute_snr() for cl in clusters)

    data = np.array([start, stop, fmin, fmax, npix, fmax, snr])
    data = np.transpose(data)
    np.savetxt(fname, data)

def tuning_job(r, thr):

    cfg, analysis, params = read_params('tuning')

    params['BURSTEGARD']['THR'] = thr
    params['BURSTEGARD']['RADIUS'] = r

    for i in range(params['N_MAPS']):
        analyze_window(i, params)

def tuning_dag():

    # Read parameters
    cfg, analysis, params = read_params('tuning')

    # Create and write the dag file : 1 job = N_MAPS windows to process.
    jobId = 1
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stamp_as_tuning.dag'

    # Explore parameters space

    thresholds = np.arange(params['PARAMS_RANGE']['THR'][0], params['PARAMS_RANGE']['THR'][1], 0.02)
    radii = np.arange(params['PARAMS_RANGE']['RADIUS'][0], params['PARAMS_RANGE']['RADIUS'][1], 1)

    with open(dag_file,'w') as f:
        for thr in thresholds:
            for r in radii:
                f.write('JOB '+ str(jobId) + ' dag/stamp_as_tuning.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--dag_tuning_job\" ')
                f.write('THR=\"' + str(thr) + '\" ')
                f.write('RADIUS=\"' + str(r) + '\" ')

                f.write('\n \n')
                jobId = jobId + 1

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' jobs.\n')
