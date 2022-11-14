#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
This module contains functions to manage coincident analyzes done on
time-shifted data. It has been primarily design to perform the search for
a long-duration GW counterpart around SGR 1935+2154.
"""

import os
import time
import sys
import gc 

import numpy as np

from pystampas.algorithms import burstegard
from pystampas.algorithms.seedless_multires import SeedlessMultires
from pystampas.cluster import Cluster
from pystampas.params import read_params, read_yaml
from pystampas.windows import generate_windows_from_segments, compute_total_time
from pystampas.preproc import load_preproc
from pystampas.ftmap import FTmap
from pystampas.stage1 import stage1_for_one_window
def make_dag_stage1_coincident(params_file='params/bkg.yml'):

    print('Set up STAGE1 dag...\n')

    # Read parameters
    p = read_params(params_file, analysis_type='bkg')
    ifos = p['IFOS']
    
    # Create subdirectories
    dag_dir = p.get('DAG_DIR', 'dag/BKG')
    os.makedirs(dag_dir, exist_ok=True)
    
    output_dir = p.get('CLUSTERS_DIR', 'stage1/clusters')
    
    os.makedirs(output_dir, exist_ok=True)
    project_dir = os.path.split(os.getcwd())[-1]
    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + project_dir
    
    try:
        os.makedirs(scratchPath + '/logs/stage1', exist_ok=True)
    except (PermissionError, FileNotFoundError):
        print('Cannot access /scratch directory. Logs will be written in the current directory.')
        os.makedirs('logs/stage1', exist_ok=True)
        scratchPath = '.'
        
    # Read windows file
    win_files = p['WINDOWS_FILE']
    print('Read windows files ' + win_files[0] + ' and ' + win_files[1])
    wins1 = np.loadtxt(win_files[0], usecols=(0,1), ndmin=2)
    wins2 = np.loadtxt(win_files[2], usecols=(0,1), ndmin=2)

    N_win1 = len(wins1)
    N_win2 = len(wins2)

    assert N_win2 == N_win1

    total_time = compute_total_time(wins1)
    print('Duration of data processed : ' + format(total_time / 86400, '.2f') + ' day(s).')

    with open(dag_dir + '/observing_time.txt', 'w') as f:
        f.write(str(total_time) + '\n')
        f.write(str(len(wins1)) + '\n')
        
    # Create and write the dag file : 1 job = JOB_SIZE windows to process.
    print('\nWrite dag file...')
    jobId = 1
    dag_file = dag_dir + '/' + p.get('DAG_FILE_STAGE1', 'pystampas_stage1.dag')
    with open(dag_file,'w') as f:

        for k, ifo in enumerate(ifos):
            wstart = 0
            wstop = -1
            while wstop < N_win1 - 1:
                wstop = min(wstop + p['JOB_SIZE_STAGE1'], N_win1 - 1)

                f.write('JOB '+ str(jobId) + ' dag/pystampas_stage1.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--job_stage1\" ')
                f.write('IFO= \"' + str(ifo) + '\" ')
                f.write('EVENTID= \"' + str(k) + '\" ')
                f.write('START_WIN=\"' + str(wstart) + '\" ')
                f.write('STOP_WIN=\"' + str(wstop) + '\" ')
                f.write('JOB_ID=\"' + str(jobId) + '\" ')
                f.write('PARAMS_FILE=\"' + str(params_file) + '\" ')

                f.write('scratchPath=\"' + scratchPath + '\" ')

                f.write('\n \n')
                jobId = jobId + 1
                wstart = wstop + 1
        # Add postprocessing job (merge clusters)
        f.write('JOB '+ str(jobId) + ' dag/run_stage1_postprocessing.sub \n')
        f.write('RETRY ' + str(jobId) + ' 1 \n')
        f.write('VARS '+ str(jobId) + ' ')
        f.write('JOB_ID=\"' + str(jobId) + '\" ')
        f.write('PARAMS_FILE=\"' + str(params_file) + '\" ')
        f.write('scratchPath=\"' + scratchPath + '\" ')
        f.write('\n \n')

        parents = np.arange(1, jobId, 1)
        f.write('PARENT ')
        for iD in parents:
            f.write(str(int(iD)) + ' ')
        f.write('CHILD ' + str(int(jobId)))
        
    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s).\n')
    print('To run the dag : condor_submit_dag ' + dag_file + '.\n')

def run_job_stage1_coincident(ifo, start_win, stop_win, eventId, jobId, params_file):

    print('Hostname: ' + os.uname()[1] +'\n')

    print('Run STAGE1 job for detector ' + ifo + ' and windows ' + str(start_win) + ' to ' + \
          str(stop_win) + '...\n')

    print('Parameters file: ' + params_file)
    p = read_params(params_file, analysis_type='bkg')
    folder = p['CLUSTERS_DIR'] + '/' + ifo
    os.makedirs(folder, exist_ok=True) 

    win_file = p['WINDOWS_FILE'][eventId]
    print('Windows file: ' + win_file)
    
    try:
        wins = np.loadtxt(win_file, ndmin=2)
    except OSError as error:
        print(error)
        print('Error : impossible to read windows file ' + win_file + '.')
        sys.exit(1)

    # Loop over windows to analyze
    for i in range(start_win, stop_win + 1):
        current_win = wins[i]
        
        # Load list of ft-maps (several resolutions)
        ftmaps = load_preproc(ifo, current_win[0], current_win[1], p, jobId)
        
        # Call clustering algorithm
        
        clusters = stage1_for_one_window(ftmaps, ifo, current_win[0], current_win[1], p)

        if len(clusters) > 0 and p['SAVE_CLUSTERS'] == True:

            win_folder = folder + '/' + format(i, '05')
            os.makedirs(win_folder, exist_ok=True)

            # Reconstruct corresponding ft-map for each cluster and save it
            for j, cl in enumerate(clusters):
                fname = win_folder + '/cluster_' + str(i) + '_' + str(j) + '.h5'
                if not os.path.exists(fname):
                    cl.save(fname)
            print(str(len(clusters)) + ' saved.')
            
        del ftmaps, clusters
        gc.collect()
    print('Job done.')

