#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Mar 26 14:40:40 2021

@author: amacquet
"""

import os
import sys
import gc
import numpy as np
import re
from pystampas.params import read_params
from pystampas.ftmap import FTmap, load_preproc
from pystampas.detectors import Detector
from pystampas.stage2 import compute_coherence_allsky

from concurrent.futures import ProcessPoolExecutor
from itertools import repeat

trigger_type = np.dtype([('p_lambda', np.float64), ('snr', np.float64), ('snr1', np.float64),\
                         ('snr2', np.float64), ('start', np.float64), ('stop', np.float64),\
                         ('fmin', np.float64),  ('fmax', np.float64), \
                         ('ifo1', 'U2'), ('ifo2', 'U2'), ('tau', np.float64), ('npix', np.int32),\
                         ('e1_null', np.float64), ('e2_null', np.float64),\
                         ('snrfrac1', np.float64), ('start_lag', np.float64), \
                         ('minilag', np.int32), ('ftmap', 'U150'), ('ftmap1','U150'), \
                         ('ftmap2', 'U150')])


def dag_stage2_3det(ifo1, ifo2, ifo3):

    print('Set-up stage2 dag for 3 detectors search...\n')
    # Read parameters
    p = read_params('bkg')

    # Create subdirectories
    os.makedirs(p['TRIGGERS_DIR'], exist_ok=True)
    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + p['PROJECT_NAME']
    os.makedirs(scratchPath, exist_ok=True)
    os.makedirs(scratchPath + '/logs/stage2', exist_ok=True)

    # Read windows file generated at stage 1
    win_file = 'dag/BKG/windows-' + ifo1 + ifo2 + ifo3 + '.txt'
    print('Read windows file ' + win_file + ' generated at stage1...\n')
    try:
        wins = np.loadtxt(win_file)
    except OSError:
        print('Error : cannot read windows file. Check stage1 results.')
        sys.exit(1)

    N_win_tot = len(wins)
    if p['N_LAG'] > N_win_tot:
        print('Not enough windows to make all the lags. Maximum number of lags is '\
              + str(N_win_tot) + '.')
        sys.exit(1)

    # Get list of clusters extracted at stage 1 for both detectors
    clusters_ifo1 = np.load(p['CLUSTER_LIST'][ifo1])    
    clusters_ifo2 = np.load(p['CLUSTER_LIST'][ifo2])    
    clusters_ifo3 = np.load(p['CLUSTER_LIST'][ifo3])    

    # Create and write the dag file : 1 job = N1 clusters * N2 big lags
    print('Writing dag file...')
    jobId = 1
    dag_file = 'dag/BKG/pystampas_stage2_3det' + ifo1 + ifo2 + ifo3 + '.dag'
    with open(dag_file,'w') as f:
        
        # 1 vs 23
        
        cl_start = 0
        cl_stop = -1
        while cl_stop < len(clusters_ifo1) -1:
            cl_stop = min(cl_stop + p['N_CLUSTER_JOB'], len(clusters_ifo1) -1)

            lag_start = 0
            lag_stop = -1

            while lag_stop < p['N_LAG'] -1:
                lag_stop = min(lag_stop + p['N_LAG_JOB'], p['N_LAG'] - 1)
                f.write('JOB '+ str(jobId) + ' dag/pystampas_stage2_3det.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--job_stage2_3det\" ')
                f.write('ifo1=\"' + ifo1 + '\" ')
                f.write('ifo2=\"' + ifo2 + '\" ')
                f.write('ifo3=\"' + ifo3 + '\" ')
                f.write('CL_START=\"' + str(cl_start) + '\" ')
                f.write('CL_STOP=\"' + str(cl_stop) + '\" ')
                f.write('LAG_START=\"' + str(lag_start) + '\" ')
                f.write('LAG_STOP=\"' + str(lag_stop) + '\" ')
                f.write('JOB_ID=\"' + str(jobId) + '\" ')
                f.write('scratchPath=\"' + scratchPath + '\" ')

                f.write('\n \n')
                jobId = jobId + 1
                lag_start = lag_stop + 1

            cl_start = cl_stop + 1

        # 2 vs 13
        cl_start = 0
        cl_stop = -1
        while cl_stop < len(clusters_ifo2) -1:
            cl_stop = min(cl_stop + p['N_CLUSTER_JOB'], len(clusters_ifo2) -1)

            lag_start = 0
            lag_stop = -1

            while lag_stop < p['N_LAG'] -1:
                lag_stop = min(lag_stop + p['N_LAG_JOB'], p['N_LAG'] - 1)
                f.write('JOB '+ str(jobId) + ' dag/pystampas_stage2_3det.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--job_stage2_3det\" ')
                f.write('ifo1=\"' + ifo2 + '\" ')
                f.write('ifo2=\"' + ifo1 + '\" ')
                f.write('ifo3=\"' + ifo3 + '\" ')
                f.write('CL_START=\"' + str(cl_start) + '\" ')
                f.write('CL_STOP=\"' + str(cl_stop) + '\" ')
                f.write('LAG_START=\"' + str(lag_start) + '\" ')
                f.write('LAG_STOP=\"' + str(lag_stop) + '\" ')
                f.write('JOB_ID=\"' + str(jobId) + '\" ')
                f.write('scratchPath=\"' + scratchPath + '\" ')

                f.write('\n \n')
                jobId = jobId + 1
                lag_start = lag_stop + 1

            cl_start = cl_stop + 1
            
        # 3 vs 12
        cl_start = 0
        cl_stop = -1
        while cl_stop < len(clusters_ifo2) -1:
            cl_stop = min(cl_stop + p['N_CLUSTER_JOB'], len(clusters_ifo3) -1)

            lag_start = 0
            lag_stop = -1

            while lag_stop < p['N_LAG'] -1:
                lag_stop = min(lag_stop + p['N_LAG_JOB'], p['N_LAG'] - 1)
                f.write('JOB '+ str(jobId) + ' dag/pystampas_stage2_3det.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--job_stage2_3det\" ')
                f.write('ifo1=\"' + ifo3 + '\" ')
                f.write('ifo2=\"' + ifo1 + '\" ')
                f.write('ifo3=\"' + ifo2 + '\" ')
                f.write('CL_START=\"' + str(cl_start) + '\" ')
                f.write('CL_STOP=\"' + str(cl_stop) + '\" ')
                f.write('LAG_START=\"' + str(lag_start) + '\" ')
                f.write('LAG_STOP=\"' + str(lag_stop) + '\" ')
                f.write('JOB_ID=\"' + str(jobId) + '\" ')
                f.write('scratchPath=\"' + scratchPath + '\" ')

                f.write('\n \n')
                jobId = jobId + 1
                lag_start = lag_stop + 1

            cl_start = cl_stop + 1


    # Compute lifetime
    real_lifetime = 1 # Dummy
    n_minilag = int(p['MAP_DUR'] / p['MINILAG_DT'])
    bkg_lifetime = real_lifetime * n_minilag * p['N_LAG']

    with open('dag/BKG/lifetime_' + ifo1 + ifo2 + ifo3 + '.txt', 'w') as f:
        f.write(str(real_lifetime) + '\n')
        f.write(str(bkg_lifetime))

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s).\n')
    print(str(n_minilag * p['N_LAG']) + ' time-slides will be performed.')
    print('Background lifetime : ' + format(bkg_lifetime /(86400*365.25), '.2f') + ' years.')
    print('To run the dag : condor_submit_dag ' + dag_file + '.\n')

def job_stage2_3det(ifo1, ifo2, ifo3, cl_start, cl_stop, lag_start, lag_stop, jobId):

    # Read parameters and windows files
    p = read_params('bkg')
    win_file = 'dag/BKG/windows-' + ifo1 + ifo2 + ifo3 + '.txt'
    wins = np.loadtxt(win_file)

    clusters_ifo1 = np.load(p['CLUSTER_LIST'][ifo1])        

    # Loop over ifo1 windows that have clusters
    for i in range(cl_start, cl_stop + 1):

        print('Stage 2 for ' + ifo1 + ' cluster number ' + str(i) + '...\n')

        # Get cluster file and window index        
        cluster_file = clusters_ifo1[i]['file']
        window_index = re.findall('[0-9]{5}', cluster_file)[0]
        print('DEBUG : cluster ' + cluster_file + ' has been matched with window number ' \
+ window_index + '.')
        window_index = int(window_index)
        win1 = wins[window_index]
        # Loop over lags to perform
        for lag in range(lag_start, lag_stop + 1):

            # Get lag windows
            lag_index = (window_index + lag + p['START_LAG']) % len(wins)
            
            all_triggers = []
            print('Lag ' + str(lag) + ' for ' + ifo1 + ' window ' + str(window_index) + ' : '\
+ ifo2 + ' window ' + str(lag_index) + '.')
            win2 = wins[lag_index]
            
            ftmaps2 = load_preproc(ifo2, win2[0], win2[1], p, jobId)
            ftmaps3 = load_preproc(ifo3, win2[0], win2[1], p, jobId)

            ftmap2 = FTmap.concatenate(ftmaps2)
            ftmap2.t0 = win1[0]

            ftmap3 = FTmap.concatenate(ftmaps3)
            ftmap3.t0 = win1[0]

            # Compute coherence 
            ftmap1 = FTmap.load(cluster_file)
            triggers = stage2_with_minilags_3det(ftmap1, ftmap2, ftmap3,  ifo1, ifo2, ifo3, p)
            all_triggers = np.append(all_triggers, triggers)
            ftmap1 = None
            del ftmap1
            ftmap2 = None

            # Save triggers
            save_dir = p['TRIGGERS_DIR'] + '/' + ifo1 + ifo2 + '/lag' + str(lag)
            os.makedirs(save_dir, exist_ok=True)
            fname = save_dir + '/trigger_' + str(i)
            saved_triggers = []
            for tr in all_triggers:
                t = tuple(attr for attr in tr.values())
                saved_triggers.append(t)

            data = np.array(saved_triggers, dtype=trigger_type)
            data['start_lag'] = win2[0]
            ftmap_not_saved = np.where(data['ftmap1'] == 'unsaved')
            data[ftmap_not_saved]['ftmap1'] == cluster_file
            np.save(fname, data, allow_pickle=False)

            del ftmap2
            del all_triggers
            gc.collect() # Call garbage collector to free some memory

def stage2_with_minilags_3det(ftmap1, ftmap2, ftmap3, ifo1, ifo2, ifo3, p):

    # Create Detector objects
    det1 = Detector(ifo1)
    det2 = Detector(ifo2)
    det3 = Detector(ifo2)

    # Cut ft-map from det2 to the cluster dimensions
    fmin = ftmap1.yspan[0]
    fmax = ftmap1.yspan[1]

    new_ftmap2 = ftmap2.crop_frequencies(fmin, fmax)
    new_ftmap3 = ftmap3.crop_frequencies(fmin, fmax)

    # Prepare minilags
    # 1 minilag consists in shifting the time axis of the second ft-map by a small amount of time.

    n_pix = int(p['MINILAG_DT'] / ftmap1.dt.value)    # Number of pixels to shift for one minilag
    n_minilags = int(p['MAP_DUR'] / p['MINILAG_DT'])
    triggers = [dict]*n_minilags

    pix_shift = np.arange(0, n_minilags, 1) *  n_pix
    # 'pix_shift' is the number of pixels by which the time axis is shifted for each mini-lag
    # e.g : 512s map / 16 s minilag / 0.25s delta t
    # -> lag = 64 pixels, n_minilags = 32, shift = [0, 64, 128, ..., (64*31)]


    # Use parallel processing to perform mini-lags more efficiently
    with ProcessPoolExecutor() as executor:
        trigger = executor.map(build_coherent_trigger_3det, repeat(ftmap1), repeat(new_ftmap2)\
                               , repeat(new_ftmap3), repeat(det1) \
                               , repeat(det2), repeat(det3), repeat(p), pix_shift)

    for i, tr in enumerate(trigger):
        triggers[i] = tr

    return triggers

def build_coherent_trigger_3det(ftmap1, ft_map2, ft_map3, det1, det2, det3, p, shift=0):

    # Shift time axis of ftmap2 by 'shift' to do a mini-lag if requested
    ftmap2 = np.roll(ft_map2, shift, axis=0)
    
    ftmap2.t0 = ftmap1.t0
    ftmap2 = ftmap2.crop(ftmap1.xspan[0], ftmap1.xspan[1])

    ftmap3 = np.roll(ft_map3, shift, axis=0)
    
    ftmap3.t0 = ftmap1.t0
    ftmap3 = ftmap3.crop(ftmap1.xspan[0], ftmap1.xspan[1])

        
    # Loop over 'N_tries' values of tau from 0 to 1 / fmax
    # Choose value that maximizes SNR_gamma
    N_tries = p.get('N_TRIES', 100)
    print('Loop over ' + str(N_tries) + ' time delays')
    
    taus = np.random.random(N_tries) * 0.05 - 0.01
    
    snr_max = np.NINF
    i=0
    TAU = np.nan
    for tau in taus:
        i+=1

        snr, pl, e1_null, e2_null = compute_coherence_allsky(ftmap1, ftmap2, det1, det2, \
                                                                   tau)
        if snr > snr_max :
            snr_max = snr
            TAU = tau


    snr_12 = compute_coherence_allsky(ftmap1, ftmap2, det1, det2, TAU, return_ftmap=True)

    snr_max = np.NINF
    i=0
    TAU = np.nan
    for tau in taus:
        i+=1

        snr, pl, e1_null, e2_null = compute_coherence_allsky(ftmap1, ftmap3, det1, det3, \
                                                                   tau)
        if snr > snr_max :
            snr_max = snr
            TAU = tau

    snr_13 = compute_coherence_allsky(ftmap1, ftmap3, det1, det3, TAU, return_ftmap=True)

    snr_max = np.NINF
    i=0
    TAU = np.nan
    for tau in taus:
        i+=1

        snr, pl, e1_null, e2_null = compute_coherence_allsky(ftmap2, ftmap3, det2, det3, \
                                                                   tau)
        if snr > snr_max :
            snr_max = snr
            TAU = tau

    snr_23 = compute_coherence_allsky(ftmap2, ftmap3, det1, det3, TAU, return_ftmap=True)


    # compute plambda
    snr_total = snr_12.value + snr_13.value + snr_23.value
    snr_gamma = np.sum(snr_total)
    y1 = ftmap1.value
    y2 = ftmap2.value
    y3 = ftmap3.value
    
    y2[y1==0] = 0
    y3[y1==0] = 0

    P1 = np.abs(y1)**2
    P2 = np.abs(y2)**2
    P3 = np.abs(y3)**2
    
    En1 = np.abs(P1 - snr_total / 3)
    En2 = np.abs(P2 - snr_total / 3)
    En3 = np.abs(P3 - snr_total / 3)

    residual = np.sum(En1) / np.sum(P1) + np.sum(En2) / np.sum(P2) + np.sum(En3) / np.sum(P3)
    
    lambd = snr_gamma / (snr_gamma + residual)
    p_lambda = - np.log10(np.abs(1 - lambd))    
    
    trigger = {'p_lambda': p_lambda,
           'snr':snr_total,
           'snr1':0,
           'snr2':0,
           'start':ftmap1.xspan[0],
           'stop':ftmap1.xspan[1],
           'fmin':ftmap1.yspan[0],
           'fmax':ftmap1.yspan[1],
           'det1':det1.name,
           'det2':det2.name,
           'tau' : TAU,
           'npix':0,
           'e1_null':0,
           'e2_null':0,
           'snrfrac1' : 0,
           'start_lag' : ftmap2.xspan[0],
           'minilag' : int(shift*ftmap1.dt.value/p.get('MINILAG_DT', 1)),
           'ftmap' : 'unsaved',
           'ftmap1' : 'unsaved',
           'ftmap2' : 'unsaved'
           }

    return trigger
    