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
    N_win = len(wins)

    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' window(s).')

    # Create and write the dag file : 1 job = JOB_SIZE windows to process.
    jobId = 1
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stamp_as_stage1_' + det1 + '.dag'
    with open(dag_file,'w') as f:
        wstart = 0
        wstop = -1
        while wstop < N_win - 1:
            wstop = min(wstop + p['JOB_SIZE'], N_win - 1)

            f.write('JOB '+ str(jobId) + ' dag/stamp_as_stage1.sub \n')
            f.write('RETRY ' + str(jobId) + ' 1 \n')
            f.write('VARS '+ str(jobId) + ' ')
            f.write('CMD=\"--job_stage1\" ')
            f.write('DET=\"' + det1 + '\" ')
            f.write('START_WIN=\"' + str(wstart) + '\" ')
            f.write('STOP_WIN=\"' + str(wstop) + '\" ')
            f.write('JOB_ID=\"' + str(jobId) + '\" ')


            f.write('\n \n')
            jobId = jobId + 1
            wstart = wstop + 1

        f.write('JOB '+ str(jobId) + ' dag/merge_windows.sub \n')
        f.write('RETRY ' + str(jobId) + ' 1 \n')
        f.write('VARS '+ str(jobId) + ' ')
        f.write('CMD=\"--merge_windows\" ')
        f.write('DET=\"' + det1 + '\" ')

        f.write('\n \n')
        jobId = jobId + 1


    jobId = 1
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stamp_as_stage1_' + det2 + '.dag'
    with open(dag_file,'w') as f:
        wstart = 0
        wstop = -1
        while wstop < N_win - 1:
            wstop = min(wstop + p['JOB_SIZE'], N_win - 1)

            f.write('JOB '+ str(jobId) + ' dag/stamp_as_stage1.sub \n')
            f.write('RETRY ' + str(jobId) + ' 1 \n')
            f.write('VARS '+ str(jobId) + ' ')
            f.write('CMD=\"--job_stage1\" ')
            f.write('DET=\"' + det2 + '\" ')
            f.write('START_WIN=\"' + str(wstart) + '\" ')
            f.write('STOP_WIN=\"' + str(wstop) + '\" ')
            f.write('JOB_ID=\"' + str(jobId) + '\" ')

            f.write('\n \n')
            jobId = jobId + 1
            wstart = wstop + 1

        f.write('JOB '+ str(jobId) + ' dag/merge_windows.sub \n')
        f.write('RETRY ' + str(jobId) + ' 1 \n')
        f.write('VARS '+ str(jobId) + ' ')
        f.write('CMD=\"--merge_windows\" ')
        f.write('DET=\"' + det2 + '\" ')

        f.write('\n \n')
        jobId = jobId + 1

    os.makedirs('dag/logs/stage1', exist_ok=True)
    print('Dag files created : each dag contains ' + str(jobId - 1) + ' job(s).\n')

def dag_stage2_deprec(det1, det2):

    # Read parameters
    cfg, analysis, p = read_params('stage2')

    # Read windows file from stage 1
    win_file = 'dag/windows-' + det1 + det2 + '.txt'
    goodwins_file1 = 'dag/goodwins_' + det1 + '.txt'
    goodwins_file2 = 'dag/goodwins_' + det1 + '.txt'

    try:
        wins = np.loadtxt(win_file)
        goodwins_1 = np.loadtxt(goodwins_file1)
        goodwins_2 = np.loadtxt(goodwins_file2)
    except OSError:
        print('Error : cannot read windows files')
        sys.exit(1)

    # Create and write the dag file : 1 job = JOB_SIZE maps to analyze
    jobId = 1
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stampas_stage2_' + det1 + det2 + '.dag'
    with open(dag_file,'w') as f:
        for i in goodwins_1:
            for j in goodwins_2:
                if i==j:
                    continue

                f.write('JOB '+ str(jobId) + ' dag/stamp_as_stage2.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--job_stage2\" ')
                f.write('DET1=\"' + det1 + '\" ')
                f.write('DET2=\"' + det2 + '\" ')
                f.write('WIN1=\"' + str(i) + '\" ')
                f.write('WIN2=\"' + str(j) + '\" ')

                f.write('\n \n')
                jobId = jobId + 1

    os.makedirs('dag/logs/stage2', exist_ok=True)
    os.makedirs('stage2/raw', exist_ok=True)

    # Compute lifetime
    n_lags = len(wins) * (len(wins) - 1)
    lifetime = (len(wins) + 1) * p['MAP_DUR'] * n_lags
    if p['OVERLAP'] != 0:
        lifetime /= 2.0
    fname = 'dag/lifetime_' + det1 + det2 + '.txt'
    with open(fname,'w') as f:
        f.write(str(lifetime))

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s) for a total lifetime of' + str(lifetime) + ' s.\n')


def dag_stage2(det1, det2):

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

























