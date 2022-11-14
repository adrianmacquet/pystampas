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

from itertools import permutations
import numpy as np
import matplotlib.pyplot as plt

from pystampas.algorithms import burstegard
from pystampas.algorithms.seedless_multires import SeedlessMultires
from pystampas.cluster import Cluster
from pystampas.params import read_params, read_yaml
from pystampas.windows import generate_windows_from_segments, compute_total_time
from pystampas.preproc import load_preproc
from pystampas.ftmap import FTmap
from pystampas.stage1 import stage1_for_one_window
from pystampas.trigger import Trigger, trigger_2det_type, trigger_3det_type

def make_dag_coincident(params_file='params/coincident.yml'):
    
    print('Set up dag for coincident analysis...\n')
    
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
        os.makedirs(scratchPath + '/logs/stage2', exist_ok=True)
        os.makedirs(scratchPath + '/logs/stage2_zerolag', exist_ok=True)

    except (PermissionError, FileNotFoundError):
        print('Cannot access /scratch directory. Logs will be written in the current directory.')
        os.makedirs('logs/stage2', exist_ok=True)
        os.makedirs('logs/stage2_zerolag', exist_ok=True)
        scratchPath = '.'
        
    # Read windows file 
    win_files = p['WINDOWS_FILE']
    assert len(win_files) == len(ifos)
    print('Read windows files')
    try:
        wins1 = np.loadtxt(win_files[0])
        wins2 = np.loadtxt(win_files[1])

    except OSError:
        print('Error : cannot read windows file ' + str(win_files[0]) + '.')
        sys.exit(1)

    assert len(wins1) == len(wins2)
    win_dur = wins1[:,1] - wins1[:,0]
        
    # Differenciate background from zero-lag analysis
    if p.get('DO_ZEROLAG', False) == True:
        dag_file = dag_dir + '/' + p.get('DAG_FILE_STAGE2_ZEROLAG', \
                                         'pystampas_stage2_zl.dag')
        sub_file = 'dag/pystampas_stage2_zerolag.sub'
        p['N_LAG'] = 1
        p['START_LAG'] = 0
        p['DO_MINILAGS'] = False
    else:
        dag_file = dag_dir + '/' + p.get('DAG_FILE_STAGE2_BKG', \
                                         'pystampas_stage2.dag')
        sub_file = 'dag/pystampas_stage2.sub'

        onsource_lifetime = win_dur
        bkg_lifetime = onsource_lifetime * len(wins1) * (len(wins2) - 1)
    
        with open('dag/BKG/lifetime_' + ''.join(ifos) + '.txt', 'w') as f:
            f.write(str(onsource_lifetime) + '\n')
            f.write(str(bkg_lifetime))
        print('Background lifetime : ' + format(bkg_lifetime /(86400*365.25), '.2f') + ' years.')

    # Write dag file
    print('Write dag file')

    with open(dag_file,'w') as f:
        jobId = 1
                        
        for (i, j) in permutations(range(len(wins1)), 2):
            print(i,j)

            f.write('JOB '+ str(jobId) + ' ' + sub_file + '\n')
            f.write('RETRY ' + str(jobId) + ' 1 \n')
            f.write('VARS '+ str(jobId) + ' ')
            f.write('CMD=\"--job_coincident\" ')
            f.write('WIN1=\"' + str(i) + '\" ')
            f.write('WIN2=\"' + str(j) + '\" ')
            f.write('JOB_ID=\"' + str(jobId) + '\" ')
            f.write('PARAMS_FILE=\"' + str(params_file) + '\" ')

            f.write('scratchPath=\"' + scratchPath + '\" ')

            f.write('\n \n')
            jobId = jobId + 1


    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s).\n')
    print('To run the dag : condor_submit_dag ' + dag_file + '.\n')



def run_job_coincident(win1, win2, jobId, params_file):

    print('Hostname: ' + os.uname()[1] +'\n')
    all_triggers = []

    p = read_params(params_file, analysis_type='bkg')

    ifos = p['IFOS']

    # Read windows file 
    win_files = p['WINDOWS_FILE']
    print('Read windows files')
    try:
        wins1 = np.loadtxt(win_files[0])
        wins2 = np.loadtxt(win_files[1])

    except OSError:
        print('Error : cannot read windows file ' + str(win_files[0]) + '.')
        sys.exit(1)
    
    start1 = wins1[win1, 0]
    end1 = wins1[win1, 1]
    start2 = wins2[win2, 0]
    end2 = wins2[win2, 1]
    
    # Load ft-maps
    ftmaps1 = load_preproc(ifos[0], start1, end1, p, jobId)
    ftmaps2 = load_preproc(ifos[1], start2, end2, p, jobId)
     
    # Build ft-map of coincident statistic
    ftmaps_coincident = np.zeros(len(ftmaps1), dtype=FTmap)
    
    for i in range(len(ftmaps1)):
        ftmaps_coincident = ftmaps1[i].cross_correlate(ftmaps2[i], ifos[0], ifos[1],\
        filter_function='abs', filter_params={})
    
    # Call clustering algorithm
    clusters = stage1_for_one_window(ftmaps_coincident, ifos[0], start1, end1, p)

    # Save triggers found
    if len(clusters) > 0:
        offset = start2 - start1
        for j, cl in enumerate(clusters):
            trigger = Trigger(cl)
            
            trigger.starts = [cl.t0.value, cl.t0.value + offset]        
            trigger.duration = trigger.xspan[1] - trigger.xspan[0]
            trigger.p_lambda = 0
            trigger.L_lambda = 0
            trigger.snr_gamma = np.sum(trigger.value)
            # Compute true number of pixels
            pixs = trigger.value.flatten()
            pixs = pixs[pixs!=0]
            trigger.true_npix = len(pixs)
            trigger.Lambda = trigger.compute_Lambda()
            trigger.snrs = [0, 0]
            trigger.fmin = trigger.yspan[0]
            trigger.fmax = trigger.yspan[1]
            trigger.ra = 0
            trigger.dec = 0
            trigger.snrfracs = [0,0]
            trigger.ifos = [ifos[0], ifos[1]]
            trigger.coherent_ftmap = ''
            statistic = trigger.Lambda


            # Save coherent ftmap of the trigger if requested
            if p['COHERENT_FTMAPS']['SAVE'] == True and \
                statistic >= p['COHERENT_FTMAPS']['STAT_THR']:
                os.makedirs(p['COHERENT_FTMAPS']['SAVE_DIR'], exist_ok=True)
                filename = p['COHERENT_FTMAPS']['SAVE_DIR'] + '/ftmap_' + \
                format(trigger.starts[0] ,'0f') + '_' + format(trigger.duration, '.0f') + '_' +\
                ''.join(trigger.ifos) + '_wins' + str(win1) + '_' + \
                str(win2) + '.png'
                trigger.coherent_ftmap = filename
        
                fig, ax = np.real(trigger).plot()
                fig.savefig(filename)
                plt.close()

            # Save trigger characteristics to numpy array
            trigger_characs = trigger.to_tuple(2)                 
            all_triggers.append(trigger_characs)

        save_dir = p['TRIGGERS_DIR'] 
        os.makedirs(save_dir, exist_ok=True)
        saved_triggers = np.array(all_triggers, dtype=trigger_2det_type)
        filename = save_dir + '/triggers_job' + str(jobId)
        np.save(filename, saved_triggers)


print('Job done.')

