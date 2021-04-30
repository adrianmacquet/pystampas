#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Functions related to stage2 (Cross-correlation step).
"""

import os
import sys
import re
import gc
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat
from functools import partial
import numpy as np
import pandas as pd

from pystampas.params import read_params
from pystampas.windows import compute_total_time
from pystampas.preproc import load_preproc
from pystampas.ftmap import FTmap
from pystampas.trigger import Trigger

def dag_stage2(ifos):
    """Set-up STAGE2 Condor dag for multi-detector analysis.
    
    Parameters
    ----------
    ifos : [str]
        List of detectors
    """
    print('Set-up STAGE2 dag for ' + ' '.join(ifos) + '...\n')
    
    n_ifos = len(ifos)

    # Read parameters
    p = read_params('bkg')

    # Create subdirectories
    os.makedirs(p['TRIGGERS_DIR'], exist_ok=True)
    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + p['PROJECT_NAME']
    os.makedirs(scratchPath, exist_ok=True)
    os.makedirs(scratchPath + '/logs/stage2', exist_ok=True)

    # Read windows file 
    win_file = p['WINDOWS_FILE']
    print('Read windows file ' + win_file + '...\n')
    try:
        wins = np.loadtxt(win_file)
    except OSError:
        print('Error : cannot read windows file. Check stage1 results.')
        sys.exit(1)

    N_win_tot = len(wins)
    if p['N_LAG'] + n_ifos > N_win_tot:
        print('Not enough windows to make all the lags. Maximum number of lags is '\
              + str(N_win_tot) + '.')
        sys.exit(1)

    dag_file = 'dag/BKG/pystampas_stage2' + ''.join(ifos) + '.dag'
    with open(dag_file,'w') as f:
        jobId = 1
        # Loop over reference ifo (from which clusters are extracted)
        for i in range(n_ifos):
            ifo_ref = ifos[i]
            other_ifos = ifos[:i] + ifos[i+1:]
            other_ifos.insert(0, ifo_ref)
            clusters = np.load(p['CLUSTER_LIST'][ifo_ref])    
    
            # Create and write the dag file : 1 job = N1 clusters * N2 big lags
            print('Write dag file...')
            #jobId = 1
                            
            cl_start = 0
            cl_stop = -1
            while cl_stop < len(clusters) -1:
                cl_stop = min(cl_stop + p['N_CLUSTER_JOB'], len(clusters) -1)
    
                lag_start = 0
                lag_stop = -1
    
                while lag_stop < p['N_LAG'] -1:
                    lag_stop = min(lag_stop + p['N_LAG_JOB'], p['N_LAG'] - 1)
                    f.write('JOB '+ str(jobId) + ' dag/pystampas_stage2.sub \n')
                    f.write('RETRY ' + str(jobId) + ' 1 \n')
                    f.write('VARS '+ str(jobId) + ' ')
                    f.write('CMD=\"--job_stage2\" ')
                    f.write('ifos=\"--detectors ' + ' '.join(other_ifos) + '\" ')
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
    real_lifetime = compute_total_time(wins)
    n_minilag = int(p['MAP_DUR'] / p['MINILAG_DT'])
    bkg_lifetime = real_lifetime * p['N_LAG'] * n_minilag

    with open('dag/BKG/lifetime_' + ''.join(ifos) + '.txt', 'w') as f:
        f.write(str(real_lifetime) + '\n')
        f.write(str(bkg_lifetime))

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s).\n')
    print(str(n_minilag * p['N_LAG']) + ' time-slides will be performed.')
    print('Background lifetime : ' + format(bkg_lifetime /(86400*365.25), '.2f') + ' years.')
    print('To run the dag : condor_submit_dag ' + dag_file + '.\n')


def job_stage2(ifos, cl_start, cl_stop, lag_start, lag_stop, jobId):

    # SET-UP JOB
    
    all_triggers = []
    
    # Read parameters and windows files
    p = read_params('bkg')
    win_file = p['WINDOWS_FILE']
    wins = np.loadtxt(win_file)

    clusters_ifo0 = np.load(p['CLUSTER_LIST'][ifos[0]])        
    
    # Loop over ifo 0 clusters
    for i in range(cl_start, cl_stop + 1):

        print('Stage 2 for ' + ifos[0] + ' cluster number ' + str(i) + '...\n')

        # Get cluster file and window index        
        cluster_file = clusters_ifo0[i]['file']
        snrfrac = clusters_ifo0[i]['snrfrac1']
        window_index = re.findall('[0-9]{5}', cluster_file)[0]
        
        print('DEBUG : cluster ' + cluster_file + ' has been matched with window number ' \
+ window_index + '.')
        
        window_index = int(window_index)
        win0 = wins[window_index] # Get t_start and t_end of the corresponding window
        
        # Get cluster ft-map from ifo 0
        ftmap0 = FTmap.load(cluster_file)

        # Loop over lags to perform
        for lag in range(lag_start, lag_stop + 1):

            # Get and prepare ftmaps from other detectors
            ftmaps = np.zeros(len(ifos), dtype=FTmap)
            ftmaps[0] = ftmap0

            print('Time-shift report : ')
            print(ifos[0] + ' window ' + str(window_index) + ' matched with')
            
            lag_indexes = [0]
                    
            for i, ifo in enumerate(ifos[1:]):
                lag_index = (window_index + lag + p['START_LAG'] + i) % len(wins)
                lag_indexes.append(lag_index)
                lag_window = wins[lag_index]
                print(ifo + ' window ' + str(lag_index))
                
                maps = load_preproc(ifo, lag_window[0], lag_window[1], p, jobId)
                ftmaps[i+1] = FTmap.concatenate(maps)
                ftmaps[i+1].t0 = win0[0]
                ftmaps[i+1] = ftmaps[i+1].crop_frequencies(ftmap0.yspan[0], ftmap0.yspan[1])
                #ftmaps[i+1] = ftmaps[i+1].crop(ftmap0.xspan[0], ftmap0.xspan[1])

            # Call main function
            triggers = stage2_for_one_cluster(ftmaps, ifos, p)
            for trigger in triggers:
                    
                # Keep trigger if it is significant enough (for memory)
                if trigger.p_lambda >= p.get('SAVE_THR', np.NINF):
                    trigger.lags = lag_indexes
                    trigger.original_cluster = cluster_file
                    trigger.snrfrac = snrfrac
                    trigger_characs = vars(trigger)
                else:
                    trigger_characs = {}
                # Save coherent ftmaps if requested
                if p['COHERENT_FTMAPS']['SAVE'] == True and trigger.p_lambda >= p['COHERENT_FTMAPS']['PLAMBDA_THR']:
                    os.makedirs(p['COHERENT_FTMAPS']['SAVE_DIR'], exist_ok=True)
                    filename = p['COHERENT_FTMAPS']['SAVE_DIR'] + '/ftmap_' + \
                    format(trigger.start ,'0f') + '_' + format(trigger.stop, '.0f') + '_' +\
                    ''.join(trigger.ifos) + '_lag' + format(trigger.lags[0], '.0f') + \
                    '_' + format(trigger.p_lambda, '.2f') + '.png'
                    trigger.coherent_ftmap = filename
            
                    fig, ax = np.real(trigger).plot()
                    fig.savefig(filename)
                else:
                    trigger.coherent_ftmap = 'unsaved'
                all_triggers.append(trigger_characs)
    
            # Free memory
            triggers = None
            del triggers

            ftmaps = None
            del ftmaps
            gc.collect() 
        
    # Save triggers
    if p['SAVE_TRIGGERS'] == True:
        save_dir = p['TRIGGERS_DIR'] 
        os.makedirs(save_dir, exist_ok=True)
        
        filename = save_dir + '/triggers_job' + str(jobId) + '.pickle'
    
        dataframe = pd.DataFrame(all_triggers)
        dataframe.to_pickle(filename)

    print('Job done. Triggers saved in ' + filename + '.')


def stage2_for_one_cluster(ftmaps, ifos, p):
    """Run stage 2 (coherent analysis) for one cluster..
    
    Cluster's pixels are cross-correlated with counterparts in other detectors to produce a
    coherent statistic p_lambda.
    
    Minilags consist in shifting the time axis of ftmaps to simulate more background.
    
    Parameters
    ----------
    ftmaps : [Ftmap]
        Array of FTmaps
    ifos : [str]
        List of detectors
    p : dict
        Parameters dictionary

    Return
    ------
    trigger : [Trigger]
        List of coherent Triggers (one per minilag).
    """

    print('Run stage 2 for one cluster...')

    # Get type of search (allsky or targeted)
    search = p['SEARCH']
    if search == 'allsky':
        if 'N_SKY_POSITIONS' in p:
            n_sky_positions = p['N_SKY_POSITIONS']

        # Determine number of sky position from max loss of SNR authorized
        elif 'EPSILON' in p:
            fmin = ftmaps[0].yspan[0]
            fmax = ftmaps[0].yspan[1]
            n_sky_positions = int(max(100, 2 * np.pi * fmax / (fmin * np.arccos(p['EPSILON']))))

    elif search == 'targeted':
        ra = p['RA']
        dec = p['DEC']
        t0 = p.get('FIXED_T0', None)
        if p.get('USE_POLARIZED_FILTER', False) == True:
            iota = p['IOTA']
            psi = p['PSI']
            search = 'targeted+polarized'
            
    else:
        print('Unrecognized type of search.')
        sys.exit(1)
        
    # Manage minilags
    # 1 minilag consists in shifting the time axis of the second ft-map by a small amount of time.
    if p.get('DO_MINILAGS', False) == True:
        print('Do minilags')
        n_pix = int(p['MINILAG_DT'] / ftmaps[0].dt.value)    # Number of pixels to shift for one minilag
        n_minilags = int(p['MAP_DUR'] / p['MINILAG_DT'])
        triggers = [Trigger]*n_minilags
    
        pix_shift = np.arange(0, n_minilags, 1) *  n_pix
        # 'pix_shift' is the number of pixels by which the time axis is shifted for each mini-lag
        # e.g : 512s map / 16 s minilag / 0.25s delta t
        # -> lag = 64 pixels, n_minilags = 32, shift = [0, 64, 128, ..., (64*31)]
    
        # Use parallel processing to perform mini-lags more efficiently
        with ProcessPoolExecutor() as executor:
            if search == 'allsky':
                trigger = executor.map(partial(Trigger.build_allsky, ftmaps, ifos, n_sky_positions), pix_shift)
                #DEBUG            
            elif search == 'targeted':
                trigger = executor.map(Trigger.build_targeted, repeat(ftmaps), repeat(ifos), repeat(ra), repeat(dec), pix_shift)
            elif search == 'targeted+polarized':
                trigger = executor.map(Trigger.build_targeted_polarized, repeat(ftmaps), repeat(ifos), repeat(ra), repeat(dec), repeat(iota), repeat(psi), pix_shift)

            # Get triggers from all mini-lags
        for i, tr in enumerate(trigger):
            print(tr.p_lambda)
            triggers[i] = tr

    # No minilags case
    else:

        if search == 'allsky':
            trigger = Trigger.build_allsky(ftmaps, ifos, n_sky_positions, shift=None)
    
        elif search == 'targeted':
            trigger = Trigger.build_targeted(ftmaps, ifos, ra, dec, t0=t0, shift=None)
            
        elif search == 'targeted+polarized':
            trigger = Trigger.build_targeted_polarized(ftmaps, ifos, ra, dec, iota, psi, t0=t0, shift=None)
        print(trigger.p_lambda)
        triggers = [trigger]
            
    return triggers
