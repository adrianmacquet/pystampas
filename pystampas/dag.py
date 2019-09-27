#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Apr 11 12:15:51 2019

@author: amacquet

This module contains the functions that create dag files for PREPROC, STAGE1, BKG and INJ.
"""
import os
import sys
import glob
import re
from itertools import permutations

import numpy as np

from pystampas.params import read_params
from pystampas.windows import windows_from_segments
from pystampas import injections as inj

def dag_preproc(det):
    """Generates a preproc dag from parameters for a given detector"""

    print('Creating preproc dag... \n')
    # Read and check parameters
    cfg, analysis, p = read_params('preproc')

    # Create windows file from segments
    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + det + '.txt'
    segments_file = os.getcwd() + '/' + cfg['DIRECTORIES']['SEGMENTS_DIR'] + '/segments-' + det + '.txt'
    wins = windows_from_segments(segments_file, win_file, p, start = analysis['START'], stop = analysis['STOP'])
    N_win = len(wins)

    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' windows.')

    # Create and write the dag file : 1 job = JOB_SIZE windows to preprocess
    jobId = 1
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stamp_as_preproc_' + det + '.dag'
    with open(dag_file, 'w') as f:
        wstart = 0
        wstop = -1
        while wstop < N_win-1:
            wstop = min(wstop + p['JOB_SIZE'], N_win - 1)
            f.write('JOB '+ str(jobId) + ' dag/stamp_as_preproc.sub \n')
            f.write('RETRY ' + str(jobId) + ' 1 \n')
            f.write('VARS '+ str(jobId) + ' ')
            f.write('CMD=\"--dag_preproc_job\" ')
            f.write('DET=\"' + str(det) + '\" ')
            f.write('START_WIN=\"' + str(wstart) + '\" ')
            f.write('STOP_WIN=\"' + str(wstop) + '\" ')
            f.write('\n \n')
            jobId = jobId + 1
            wstart = wstop + 1

    os.makedirs('dag/log/preproc', exist_ok=True)
    print('Dag file created : ' + dag_file + ' contains ' + str(jobId) + ' jobs.\n')

def dag_bkg(det1, det2):
    """Generates a background dag from parameters for a given pair of detectors."""

    # Read parameters
    cfg, analysis, p = read_params('background')

    # Create windows file from segments

    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + det1 + det2 + '.txt' # ex :dag/windows-H1L1.txt
    segment_file = os.getcwd() + '/' + cfg['DIRECTORIES']['SEGMENTS_DIR'] + '/segments-' + det1 + det2 + '.txt' # ex : segments/segments-H1L1.txt
    wins = windows_from_segments(segment_file, win_file, p, start = analysis['START'], stop = analysis['STOP'], overlap = p['OVERLAP'])
    N_win = len(wins)

    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' windows.')

    # Create and write the dag file : 1 job = JOB_SIZE windows to process.
    jobId = 1
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stamp_as_bkg_' + det1 + det2 + '.dag'
    with open(dag_file,'w') as f:
        for ifo in permutations([det1, det2]):
            wstart = 0
            wstop = -1
            while wstop < N_win - 1:
                wstop = min(wstop + p['JOB_SIZE'], N_win - 1)

                f.write('JOB '+ str(jobId) + ' dag/stamp_as_bkg.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--dag_bkg_job\" ')
                f.write('DET1=\"' + ifo[0] + '\" ')
                f.write('DET2=\"' + ifo[1] + '\" ')
                f.write('START_WIN=\"' + str(wstart) + '\" ')
                f.write('STOP_WIN=\"' + str(wstop) + '\" ')

                f.write('\n \n')
                jobId = jobId + 1
                wstart = wstop + 1

    os.makedirs('dag/log/bkg', exist_ok=True)
    print('Dag file created : ' + dag_file + ' contains ' + str(jobId) + ' jobs.\n')




def dag_inj(det1, det2):
    """Generates an injection dag from parameters for a given pair of detectors."""

    # Read parameters
    cfg, analysis, p = read_params('injections')

    waveforms = p['INJ']['WVF']
    N_inj = p['INJ']['N_INJ']
    max_duration = p['INJ']['MAX_DURATION']
    alphas = p['INJ']['ALPHAS']

    print('1')
    # Create windows file from segments
    segment_file = os.getcwd() + '/' + cfg['DIRECTORIES']['SEGMENTS_DIR'] + '/segments-' + det1 + det2 + '.txt'
    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + det1 + det2 + '.txt'
    wins = windows_from_segments(segment_file, win_file, p, start = analysis['START'], stop = analysis['STOP'], overlap = p['OVERLAP'])

    print('2')

    # Generate or load injection times
    if p['INJ']['TIMES'] == 'random':
        times = inj.generate_injection_times(wins, N_inj, max_duration)
        inj_times_file =  os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/injection_times.txt'
        np.savetxt(inj_times_file, times, fmt = "%10.0f")
    else:
        try:
            times = np.loadtxt(p['INJ']['TIMES'])
        except OSError:
            print('Error : cannot read file ' + p['INJ']['TIMES'] + '...Aborting.')
            sys.exit(1)
    print('3')
    # Create and write the dag file
    # 1 JOB = 1 Waveform, 1 Alpha factor and JOB_SIZE injections to perform
    jobId = 1
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stamp_as_inj.dag'
    with open(dag_file,'w') as f:
        for wvf in waveforms:
            for alpha in alphas:
                istart = 0
                while istart < N_inj :
                    print(jobId)
                    f.write('JOB '+ str(jobId) + ' dag/stamp_as_inj.sub \n')
                    f.write('RETRY ' + str(jobId) + ' 1 \n')
                    f.write('VARS '+ str(jobId) + ' ')
                    f.write('CMD=\"--dag_inj_job\" ')
                    f.write('DET1=\"' + det1 + '\" ')
                    f.write('DET2=\"' + det2 + '\" ')
                    f.write('WVF=\"' + wvf + '\" ')
                    f.write('ALPHA=\"' + str(alpha) + '\" ')
                    f.write('ISTART=\"' + str(istart) + '\" ')

                    f.write('\n \n')

                    jobId = jobId + 1
                    istart = istart + p['JOB_SIZE']

    os.makedirs('dag/logs/inj', exist_ok=True)
    print('Dag file created : ' + dag_file + ' contains ' + str(jobId) + ' jobs.\n')


def dag_stage1(det1, det2):

    # Read parameters
    cfg, analysis, p = read_params('stage1')

    # Create windows file from segments

    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + det1 + det2 + '.txt'
    segment_file = os.getcwd() + '/' + cfg['DIRECTORIES']['SEGMENTS_DIR'] + '/segments-' + det1 + det2 + '.txt'

    wins = windows_from_segments(segment_file, win_file, p, start=analysis['START'],\
                                 stop=analysis['STOP'], overlap=p['OVERLAP'])
    os.popen('cp ' + win_file + ' dag/windows-' + det1 + '.txt')
    os.popen('cp ' + win_file + ' dag/windows-' + det2 + '.txt')
    N_win = len(wins)

    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' window(s).')

    # Create and write the dag file : 1 job = JOB_SIZE windows to process.
    jobId = 1
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stamp_as_stage1_' + det1 + det2 + '.dag'
    with open(dag_file,'w') as f:

        for det in [det1, det2]:
            wstart = 0
            wstop = -1
            while wstop < N_win - 1:
                wstop = min(wstop + p['JOB_SIZE'], N_win - 1)

                f.write('JOB '+ str(jobId) + ' dag/stamp_as_stage1.sub \n')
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
    print('Dag files created : each dag contains ' + str(jobId - 1) + ' job(s).\n')

def dag_stage2(det1, det2):

    # Read parameters
    cfg, analysis, p = read_params('stage2')

    # Read windows file from stage 1
    win_file = 'dag/windows-' + det1 + det2 + '.txt'

    try:
        wins = np.loadtxt(win_file)
    except OSError:
        print('Error : cannot read windows file')
        sys.exit(1)

    N_win = len(wins)

    # Look for windows that contain at least one cluster for det2
    iwins_det2 = np.array(os.listdir('stage1/raw/' + det2), dtype=np.int64)
    wins_det2 = wins[iwins_det2]
    np.savetxt('dag/goodwindows_' + det2 + '.txt', iwins_det2, fmt="%d")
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
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stampas_stage2_' + det1 + det2 + '.dag'
    with open(dag_file,'w') as f:
        wstart_2 = 0
        wstop_2 = -1
        while wstop_2 < N_win2 - 1:
            wstop_2 = min(wstop_2 + p['N2'], N_win2 - 1)

            wstart_1 = 0
            wstop_1 = -1

            while wstop_1 < N_win1 - 1:
                wstop_1 = min(wstop_1 + p['N1'], N_win1 - 1)


                f.write('JOB '+ str(jobId) + ' dag/stamp_as_stage2.sub \n')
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


    os.makedirs('dag/logs/stage2', exist_ok=True)
    os.makedirs('stage2/raw', exist_ok=True)
    os.makedirs('stage2/raw/' + det1 + det2, exist_ok=True)
    # Compute lifetime
    lifetime = (len(wins) + 1) * p['MAP_DUR'] * N_lags
    if p['OVERLAP'] != 0:
        lifetime /= 2.0
    fname = 'dag/lifetime_' + det1 + det2 + '.txt'
    with open(fname,'w') as f:
        f.write(str(lifetime))

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s) for a total lifetime of' + str(lifetime) + ' s.\n')


def dag_stage22(det1, det2):

    # Read parameters
    cfg, analysis, p = read_params('stage2')

    # Create windows file from segments

    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + det1 + det2 + '.txt'
    segment_file = os.getcwd() + '/' + cfg['DIRECTORIES']['SEGMENTS_DIR'] + '/segments-' + det1 + det2+ '.txt'

    wins = windows_from_segments(segment_file, win_file, p, start=analysis['START'],\
                                 stop=analysis['STOP'], overlap=p['OVERLAP'])


    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' window(s).')

    # Create and write the dag file : 1 job = one map * all_clusters
    N_lags = p['N_LAG']
    if N_lags == 'all':
        N_lags = len(wins)
    jobId = 1
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stamp_as_stage2_' + det1 + det2 + '.dag'
    with open(dag_file,'w') as f:

        for i in range(N_lags):
            f.write('JOB '+ str(jobId) + ' dag/stamp_as_stage2.sub \n')
            f.write('RETRY ' + str(jobId) + ' 1 \n')
            f.write('VARS '+ str(jobId) + ' ')
            f.write('CMD=\"--job_stage2\" ')
            f.write('DET1=\"' + det1 + '\" ')
            f.write('DET2=\"' + det2 + '\" ')
            f.write('WIN_ID=\"' + str(i) + '\" ')
            f.write('\n \n')
            jobId = jobId + 1

    os.makedirs('dag/logs/stage2', exist_ok=True)
    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s).\n')


def dag_stage2_bkg(det1, det2):

    cfg, analysis, p = read_params('stage2')

    # Create windows file from segments

    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + det1 + det2 + '.txt'
    segment_file = os.getcwd() + '/' + cfg['DIRECTORIES']['SEGMENTS_DIR'] + '/segments-' + det1 + det2+ '.txt'

    wins = windows_from_segments(segment_file, win_file, p, start=analysis['START'],\
                                 stop=analysis['STOP'], overlap=p['OVERLAP'])


    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' window(s).')

























