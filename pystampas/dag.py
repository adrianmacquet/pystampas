#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Apr 11 12:15:51 2019

@author: amacquet

This module contains the functions that create dag files for PREPROC, STAGE1, BKG and INJ.
"""
import os
import sys
from itertools import permutations

import numpy as np

from pystampas.params import read_params, read_yaml
from pystampas.windows import windows_from_segments, segments_from_windows
from pystampas import injections as inj

def dag_preproc(det):
    """Generates a preproc dag from parameters for a given detector"""

    print('Creating preproc dag... \n')
    # Read and check parameters
    cfg, analysis, p = read_params('preproc')

    # Create subdirectories
    os.makedirs('dag/PREPROC', exist_ok=True)
    os.makedirs('dag/logs/preproc', exist_ok=True)
    os.makedirs(p['PREPROC_DIR'], exist_ok=True)
    os.makedirs(p['PREPROC_DIR'] + '/' + det, exist_ok=True)

    # Create windows file from segments
    win_file = 'dag/PREPROC/windows-' + det + '.txt'
    segments_file = 'segments/segments-' + det + '.txt'
    wins = windows_from_segments(segments_file, p, start = analysis['START'], stop = analysis['STOP'])
    np.savetxt(win_file, wins)
    N_win = len(wins)

    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' windows.')

    # Create and write the dag file : 1 job = JOB_SIZE windows to preprocess
    jobId = 1
    dag_file = 'dag/PREPROC/stampy_preproc_' + det + '.dag'
    with open(dag_file, 'w') as f:
        wstart = 0
        wstop = -1
        while wstop < N_win-1:
            wstop = min(wstop + p['JOB_SIZE'], N_win - 1)
            f.write('JOB '+ str(jobId) + ' dag/stampy_preproc.sub \n')
            f.write('RETRY ' + str(jobId) + ' 1 \n')
            f.write('VARS '+ str(jobId) + ' ')
            f.write('CMD=\"--job_preproc\" ')
            f.write('DET=\"' + str(det) + '\" ')
            f.write('START_WIN=\"' + str(wstart) + '\" ')
            f.write('STOP_WIN=\"' + str(wstop) + '\" ')
            f.write('\n \n')
            jobId = jobId + 1
            wstart = wstop + 1

    # Compute and save segments where there is data
    new_segments = segments_from_windows(wins)
    np.savetxt(p['PREPROC_DIR'] + '/segments_' + det + '.txt', new_segments)

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' jobs.\n')


def dag_inj(det1, det2):
    """Generates an injection dag from parameters for a given pair of detectors."""

    # Read parameters
    cfg, analysis, p = read_params('injections')
    wvf_dic = read_yaml('params/waveforms.yml')
    # Create subdirectories
    os.makedirs('dag/INJ', exist_ok=True)
    os.makedirs('dag/logs/inj', exist_ok=True)
    os.makedirs('inj/raw', exist_ok=True)
    os.makedirs('stage1/raw/' + det1 + det2, exist_ok=True)


    waveforms = list(wvf_dic.keys())
    N_inj = p['INJ']['N_INJ']
    max_duration = p['INJ']['MAX_DURATION']

    # Create windows file from segments
    segments_file = 'segments/segments-' + det1 + det2 + '.txt'
    win_file = 'dag/INJ/windows-' + det1 + det2 + '.txt'
    wins = windows_from_segments(segments_file, p, start = analysis['START'], stop = analysis['STOP'], overlap = p['OVERLAP'])
    np.savetxt(win_file, wins)

    # Generate or load injection times
    if p['INJ']['TIMES'] == 'random':
        times = inj.generate_injection_times(wins, N_inj, max_duration)
        inj_times_file = 'dag/INJ/injection_times.txt'
        np.savetxt(inj_times_file, times, fmt = "%10.0f")
    else:
        try:
            times = np.loadtxt(p['INJ']['TIMES'])
        except OSError:
            print('Error : cannot read file ' + p['INJ']['TIMES'] + '...Aborting.')
            sys.exit(1)

    # Create and write the dag file
    # 1 JOB = 1 Waveform, 1 Alpha factor and JOB_SIZE injections to perform
    jobId = 1
    dag_file = 'dag/INJ/stampy_inj_' + det1 + det2 + '.dag'
    with open(dag_file,'w') as f:
        for wvf in waveforms:
            alphas = wvf_dic[wvf]
            for alpha in alphas:
                istart = 0
                while istart < N_inj :

                    f.write('JOB '+ str(jobId) + ' dag/stampy_inj.sub \n')
                    f.write('RETRY ' + str(jobId) + ' 1 \n')
                    f.write('VARS '+ str(jobId) + ' ')
                    f.write('CMD=\"--job_inj\" ')
                    f.write('DET1=\"' + det1 + '\" ')
                    f.write('DET2=\"' + det2 + '\" ')
                    f.write('WVF=\"' + wvf + '\" ')
                    f.write('ALPHA=\"' + str(alpha) + '\" ')
                    f.write('ISTART=\"' + str(istart) + '\" ')

                    f.write('\n \n')

                    jobId = jobId + 1
                    istart = istart + p['JOB_SIZE']

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId) + ' jobs.\n')


def dag_stage1(det1, det2):

    # Read parameters
    cfg, analysis, p = read_params('stage1')

    # Create subdirectories
    os.makedirs('dag/BKG', exist_ok=True)
    os.makedirs('dag/logs/stage1', exist_ok=True)
    os.makedirs('stage1/raw', exist_ok=True)
    os.makedirs('stage1/raw/' + det1, exist_ok=True)
    os.makedirs('stage1/raw/' + det2, exist_ok=True)

    # Create windows file from segments
    win_file = 'dag/BKG/windows-' + det1 + det2 + '.txt'
    segment_file = 'segments/segments-' + det1 + det2 + '.txt'

    wins = windows_from_segments(segment_file, p, start=analysis['START'],\
                                 stop=analysis['STOP'], overlap=p['OVERLAP'])
    np.savetxt(win_file, wins)
    os.popen('cp ' + win_file + ' dag/BKG/windows-' + det1 + '.txt')
    os.popen('cp ' + win_file + ' dag/BKG/windows-' + det2 + '.txt')
    N_win = len(wins)

    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' window(s).')

    # Create and write the dag file : 1 job = JOB_SIZE windows to process.
    jobId = 1
    dag_file = 'dag/BKG/stampy_stage1_' + det1 + det2 + '.dag'
    with open(dag_file,'w') as f:

        for det in [det1, det2]:
            wstart = 0
            wstop = -1
            while wstop < N_win - 1:
                wstop = min(wstop + p['JOB_SIZE'], N_win - 1)

                f.write('JOB '+ str(jobId) + ' dag/stampy_stage1.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--job_stage1\" ')
                f.write('DET=\"' + det + '\" ')
                f.write('START_WIN=\"' + str(wstart) + '\" ')
                f.write('STOP_WIN=\"' + str(wstop) + '\" ')
                f.write('JOB_ID=\"' + str(jobId) + '\" ')

                f.write('\n \n')
                jobId = jobId + 1
                wstart = wstop + 1

    os.makedirs('dag/logs/stage1', exist_ok=True)
    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s).\n')

def dag_stage2(det1, det2):

    # Read parameters
    cfg, analysis, p = read_params('stage2')

    # Create subdirectories
    os.makedirs('dag/logs/stage2', exist_ok=True)
    os.makedirs('stage2/' + det1 + det2, exist_ok=True)
    os.makedirs('stage2/' + det1 + det2 + '/summary', exist_ok=True)

    # Read windows file from stage 1
    win_file = 'dag/BKG/windows-' + det1 + det2 + '.txt'

    try:
        wins = np.loadtxt(win_file)
    except OSError:
        print('Error : cannot read windows file')
        sys.exit(1)

    N_win_tot = len(wins)
    if p['N_LAG'] > N_win_tot:
        print('Not enough windows to make all the lags.')

    # Look for windows that contain at least one cluster
    iwins_det1 = np.array(os.listdir('stage1/raw/' + det1), dtype=np.int64)
    iwins_det2 = np.array(os.listdir('stage1/raw/' + det2), dtype=np.int64)
    wins_det1 = wins[iwins_det1]
    wins_det2 = wins[iwins_det2]
    np.savetxt('dag/BKG/goodwindows_' + det1 + '.txt', iwins_det1, fmt="%d")
    np.savetxt('dag/BKG/goodwindows_' + det2 + '.txt', iwins_det2, fmt='%d')
    N_win_cl1 = len(wins_det1)
    N_win_cl2 = len(wins_det2)

    # Create and write the dag file : 1 job = N1 cluster * N2 lags (*n_minilag)
    jobId = 1
    dag_file = 'dag/BKG/stampy_stage2_' + det1 + det2 + '.dag'
    with open(dag_file,'w') as f:
        cl_start = 0
        cl_stop = -1
        while cl_stop < N_win_cl1 -1:
            cl_stop = min(cl_stop + p['N_CLUSTER_JOB'], N_win_cl1 -1)

            lag_start = 0
            lag_stop = -1

            while lag_stop < p['N_LAG'] -1:
                lag_stop = min(lag_stop + p['N_LAG_JOB'], p['N_LAG'] - 1)
                print(lag_stop, cl_stop)
                f.write('JOB '+ str(jobId) + ' dag/stampy_stage2.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--job_stage2\" ')
                f.write('DET1=\"' + det1 + '\" ')
                f.write('DET2=\"' + det2 + '\" ')
                f.write('CL_START=\"' + str(cl_start) + '\" ')
                f.write('CL_STOP=\"' + str(cl_stop) + '\" ')
                f.write('LAG_START=\"' + str(lag_start) + '\" ')
                f.write('LAG_STOP=\"' + str(lag_stop) + '\" ')
                f.write('JOB_ID=\"' + str(jobId) + '\" ')

                f.write('\n \n')
                jobId = jobId + 1
                lag_start = lag_stop + 1

            cl_start = cl_stop + 1

        # DET2 - DET1

        cl_start = 0
        cl_stop = -1
        while cl_stop < N_win_cl2 -1:
            cl_stop = min(cl_stop + p['N_CLUSTER_JOB'], N_win_cl2 -1)

            lag_start = 0
            lag_stop = -1

            while lag_stop < p['N_LAG'] -1:
                lag_stop = min(lag_stop + p['N_LAG_JOB'], p['N_LAG'] - 1)
                print(lag_stop, cl_stop)
                f.write('JOB '+ str(jobId) + ' dag/stampy_stage2.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--job_stage2\" ')
                f.write('DET1=\"' + det2 + '\" ')
                f.write('DET2=\"' + det1 + '\" ')
                f.write('CL_START=\"' + str(cl_start) + '\" ')
                f.write('CL_STOP=\"' + str(cl_stop) + '\" ')
                f.write('LAG_START=\"' + str(lag_start) + '\" ')
                f.write('LAG_STOP=\"' + str(lag_stop) + '\" ')
                f.write('JOB_ID=\"' + str(jobId) + '\" ')

                f.write('\n \n')
                jobId = jobId + 1
                lag_start = lag_stop + 1

            cl_start = cl_stop + 1

    # Compute lifetime
    real_lifetime = p['MAP_DURATION'] * N_win_tot
    if p['OVERLAP'] > 0:
        real_lifetime /= 2
    n_minilag = int(p['MAP_DURATION'] / p['MINILAG_DT'])
    bkg_lifetime = real_lifetime * n_minilag * p['N_LAG']

    with open('dag/BKG/lifetime_' + det1 + det2 + '.txt', 'w') as f:
        f.write(str(real_lifetime) + '\n')
        f.write(str(bkg_lifetime))

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s).\n')


def dag_stage2_old(det1, det2):

    # Read parameters
    cfg, analysis, p = read_params('stage2')

    # Create subdirectories
    os.makedirs('dag/logs/stage2', exist_ok=True)
    os.makedirs('stage2/' + det1 + det2, exist_ok=True)
    os.makedirs('stage2/' + det1 + det2 + '/summary', exist_ok=True)

    # Read windows file from stage 1
    win_file = 'dag/BKG/windows-' + det1 + det2 + '.txt'

    try:
        wins = np.loadtxt(win_file)
    except OSError:
        print('Error : cannot read windows file')
        sys.exit(1)

    N_win = len(wins)

    # Look for windows that contain at least one cluster for det2
    iwins_det2 = np.array(os.listdir('stage1/raw/' + det2), dtype=np.int64)
    wins_det2 = wins[iwins_det2]
    np.savetxt('dag/BKG/goodwindows_' + det2 + '.txt', iwins_det2, fmt="%d")
    N_win2 = len(wins_det2)

    # Set up the analysis to make the right number of time-slides

    if p['N_LAGS_MIN'] % N_win2 != 0:
        N_lags = N_win2 * np.ceil(p['N_LAGS_MIN'] / N_win2)

    if N_win * (N_win - 1) < p['N_LAGS_MIN']:
        print('Not enough windows to make all the time-slides. ' + str(N_win * (N_win - 1)) + ' time-slides will be done.')
        N_lags = N_win * (N_win - 1)

    N_win1 = int(N_lags / N_win2) # Number of window to analyze in det1

    # Create and write the dag file : 1 job = N1 * N2 maps to analyze
    jobId = 1
    dag_file = 'dag/BKG/stampy_stage2_' + det1 + det2 + '.dag'
    with open(dag_file,'w') as f:
        wstart_2 = 0
        wstop_2 = -1
        while wstop_2 < N_win2 - 1:
            wstop_2 = min(wstop_2 + p['N2'], N_win2 - 1)

            wstart_1 = 0
            wstop_1 = -1

            while wstop_1 < N_win1 - 1:
                wstop_1 = min(wstop_1 + p['N1'], N_win1 - 1)


                f.write('JOB '+ str(jobId) + ' dag/stampy_stage2.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--job_stage2\" ')
                f.write('DET1=\"' + det1 + '\" ')
                f.write('DET2=\"' + det2 + '\" ')
                f.write('START_WIN_1=\"' + str(wstart_1) + '\" ')
                f.write('END_WIN_1=\"' + str(wstop_1) + '\" ')
                f.write('START_WIN_2=\"' + str(wstart_2) + '\" ')
                f.write('END_WIN_2=\"' + str(wstop_2) + '\" ')
                f.write('JOB_ID=\"' + str(jobId) + '\" ')

                f.write('\n \n')
                jobId = jobId + 1
                wstart_1 = wstop_1 + 1

            wstart_2 = wstop_2 + 1


    # Compute lifetime
    lifetime = (len(wins) + 1) * p['MAP_DUR'] * N_lags
    if p['OVERLAP'] != 0:
        lifetime /= 2.0
    fname = 'dag/BKG/lifetime_' + det1 + det2 + '.txt'
    with open(fname,'w') as f:
        f.write(str(lifetime))

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s) for a total lifetime of' + str(lifetime) + ' s.\n')














