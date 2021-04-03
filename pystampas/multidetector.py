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
from pystampas.trigger import Trigger
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat
import pandas as pd
from pystampas.windows import compute_total_time
from pystampas.stage1 import stage1_for_one_window
import time
trigger_type = np.dtype([('p_lambda', np.float64), ('snr', np.float64), ('snr1', np.float64),\
                         ('snr2', np.float64), ('start', np.float64), ('stop', np.float64),\
                         ('fmin', np.float64),  ('fmax', np.float64), \
                         ('ifo1', 'U2'), ('ifo2', 'U2'), ('tau', np.float64), ('npix', np.int32),\
                         ('e1_null', np.float64), ('e2_null', np.float64),\
                         ('snrfrac1', np.float64), ('start_lag', np.float64), \
                         ('minilag', np.int32), ('ftmap', 'U150'), ('ftmap1','U150'), \
                         ('ftmap2', 'U150')])


os.chdir('../../Test/Multidetector')

def dag_stage2(ifos):

    n_ifos = len(ifos)
    print('Set-up stage2 dag for 3 detectors search...\n')
    # Read parameters
    p = read_params('bkg')

    # Create subdirectories
    os.makedirs(p['TRIGGERS_DIR'], exist_ok=True)
    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + p['PROJECT_NAME']
    #os.makedirs(scratchPath, exist_ok=True)
    #os.makedirs(scratchPath + '/logs/stage2', exist_ok=True)

    # Read windows file generated at stage 1
    win_file = p['WINDOWS_FILE']
    print('Read windows file ' + win_file + ' generated at stage1...\n')
    try:
        wins = np.loadtxt(win_file)
    except OSError:
        print('Error : cannot read windows file. Check stage1 results.')
        sys.exit(1)

    N_win_tot = len(wins)
    if p['N_LAG'] + len(ifos) > N_win_tot:
        print('Not enough windows to make all the lags. Maximum number of lags is '\
              + str(N_win_tot) + '.')
        sys.exit(1)

    dag_file = 'dag/BKG/pystampas_stage2' + ''.join(ifos) + '.dag'
    with open(dag_file,'w') as f:
        # Loop over reference ifo (from which clusters are extracted)
        for i in range(n_ifos):
            ifo_ref = ifos[i]
            other_ifos = ifos[:i] + ifos[i+1:]
            other_ifos.insert(0, ifo_ref)
            clusters = np.load(p['CLUSTER_LIST'][ifo_ref])    
    
            # Create and write the dag file : 1 job = N1 clusters * N2 big lags
            print('Write dag file...')
            jobId = 1
                            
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
                    f.write('ifos=\"' + ' '.join(other_ifos) + '\" ')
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
    bkg_lifetime = real_lifetime * p['N_LAG']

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
        window_index = re.findall('[0-9]{5}', cluster_file)[0]
        
        print('DEBUG : cluster ' + cluster_file + ' has been matched with window number ' \
+ window_index + '.')
        
        window_index = int(window_index)
        win0 = wins[window_index] # Get t_start and t_end of the corresponding window
        
        # Get cluster ft-map from ifo 0
        ftmap0 = FTmap.load(cluster_file)

        # Loop over lags to perform
        for lag in range(lag_start, lag_stop + 1):

            # Get ftmaps from other detectors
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
                ftmaps[i+1] = ftmaps[i+1].crop(ftmap0.xspan[0], ftmap0.xspan[1])

            
            # Build coherent trigger
            
            # TODO : add fixed sky position
            trigger = Trigger.build_allsky(ftmaps, ifos, p['N_SKY_POSITIONS'])
            trigger.lags = lag_indexes
            trigger.original_cluster = cluster_file
            trigger_characs = vars(trigger)
            
            all_triggers.append(trigger_characs)
    
            # Free memory
            trigger = None
            del trigger

            ftmaps = None
            del ftmaps
            gc.collect() 

    # Save triggers
    save_dir = p['TRIGGERS_DIR'] 
    os.makedirs(save_dir, exist_ok=True)
    
    filename = save_dir + '/triggers_job' + str(jobId) + '.pickle'

    dataframe = pd.DataFrame(all_triggers)
    dataframe.to_pickle(filename)

    print('Job done. Triggers saved in ' + filename + '.')
    
    
    
    
    
    
    
def dumb_stage1(ifo, start_win, stop_win, jobId):

    print('Start STAGE1 job for detector ' + ifo + ' and windows ' + str(start_win) + ' to ' + \
          str(stop_win) + '...')

    p = read_params('bkg')
    folder = p['CLUSTERS_DIR'] + '/' + ifo
    os.makedirs(folder, exist_ok=True) 

    # Read windows file (generated by dag_bkg)
    win_file = p['WINDOWS_FILE']
    try:
        wins = np.loadtxt(win_file, ndmin=2)
    except OSError as error:
        print(error)
        print('Error : impossible to read windows file ' + win_file + '.')
        sys.exit(1)

    # Loop over windows to analyze
    for i in range(start_win, stop_win + 1):
        current_win = wins[i]
        ftmaps = load_preproc(ifo, current_win[0], current_win[1], p, jobId)
        clusters = stage1_for_one_window(ftmaps, ifo, current_win[0], current_win[1], p)

        if len(clusters) > 0 and p['SAVE_CLUSTERS'] == True:

            # Save clusters main characteristics in a .npy file
            win_folder = folder + '/' + format(i, '05')
            os.makedirs(win_folder, exist_ok=True)
            npy_fname = win_folder + '/recap'
            start = np.array(list(cl.start for cl in clusters))
            stop = np.array(list(cl.stop for cl in clusters))
            fmin = np.array(list(cl.fmin for cl in clusters))
            fmax = np.array(list(cl.fmax for cl in clusters))
            npix = np.array(list(cl.nb_pix for cl in clusters))
            snr = np.array(list(cl.compute_snr() for cl in clusters))
            data = np.transpose(np.array([start, stop, fmin, fmax, npix, snr]))
            if not os.path.exists(npy_fname):
                np.save(npy_fname, data)
            

            # Save cluster seeds in a ftmap
            for j, cl in enumerate(clusters):
                fname = win_folder + '/cluster_' + str(i) + '_' + str(j) + '.h5'
                if not os.path.exists(fname):
                    clustermap = cl.reconstruct_ftmap()
                    clustermap.save(fname)
            print(str(len(clusters)) + ' saved.')
            
        del ftmaps, clusters
        gc.collect()

    
    
    
    
    
    
    
    
    