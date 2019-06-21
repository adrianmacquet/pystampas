#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Apr 11 12:15:51 2019

@author: amacquet

This module contains the functions that create dag files for PREPROC, STAGE1, BKG and INJ.
"""
import yaml
import os
from itertools import permutations

import numpy as np

from pystampas.params import read_params
from pystampas.windows import windows_from_segments
from pystampas import injections as inj

def dag_preproc():
    """Sets up a preproc dag."""

    print('Creating preproc dag... \n')
    # Read and check parameters
    cfg, analysis, p = read_params('preproc')

    det = analysis['DET']

    # Create windows file from segments
    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + det + '.txt'
    segments_file = os.getcwd() + '/' + cfg['DIRECTORIES']['SEGMENTS_DIR'] + '/segments-' + det + '.txt'
    wins = windows_from_segments(segments_file, win_file, p, start = analysis['START'], stop = analysis['STOP'])
    N_win = len(wins)

    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' window(s).')

    # Create and write the dag file : 1 job = JOB_SIZE windows to preprocess
    jobId = 1
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stamp_as_preproc.dag'
    with open(dag_file,'w') as f:
        wstart = 0
        wstop = -1
        while wstop < N_win :
            wstop = min(wstop + p['JOB_SIZE'], N_win)

            print(wstop,N_win)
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

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId) + ' jobs.\n')

def dag_bkg():
    """Sets up a background dag."""

    # Read parameters
    cfg, analysis, p = read_params('background')

    dets = analysis['DET']

    # Create windows file from segments

    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + dets[0] + dets[1] + '.txt' # ex :dag/windows-H1L1.txt
    segment_file = os.getcwd() + '/' + cfg['DIRECTORIES']['SEGMENTS_DIR'] + '/segments-' + dets[0] + dets[1] + '.txt' # ex : segments/segments-H1L1.txt
    wins = windows_from_segments(segment_file, win_file, p, start = analysis['START'], stop = analysis['STOP'], overlap = p['OVERLAP'])
    N_win = len(wins)

    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' window(s).')

    # Create and write the dag file : 1 job = JOB_SIZE windows to process.
    jobId = 1
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stamp_as_bkg.dag'
    with open(dag_file,'w') as f:
        for ifo in permutations(dets):
            wstart = 0
            wstop = -1
            while wstop < N_win :
                wstop = min(wstop + p['JOB_SIZE'], N_win)

                f.write('JOB '+ str(jobId) + ' dag/stamp_as_stage1.sub \n')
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

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId) + ' jobs.\n')




def dag_inj():
    """Sets up an injection dag"""

    # Read parameters
    cfg, analysis, p = read_params('injections')


    det = analysis['DET']
    N_inj = p['INJ']['N_INJ']
    max_duration = p['INJ']['MAX_DURATION']
    alphas = p['INJ']['ALPHAS']


    # Create windows file from segments
    segment_file = os.getcwd() + '/' + cfg['DIRECTORIES']['SEGMENTS_DIR'] + '/segments-' + det[0] + det[1] + '.txt'
    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + det[0] + det[1] + '.txt'
    wins = windows_from_segments(segment_file, win_file, p, start = analysis['START'], stop = analysis['STOP'], overlap = p['OVERLAP'])


    # Generate injection times and select windows to analyze - write in file
    #TODO change this function (bias)
    times, i_good_wins = inj.generate_injection_times(wins,N_inj, max_duration)
    good_wins = wins[i_good_wins]

    good_win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + det[0] + det[1] + '-' + waveform + '.txt' # ex :dag/windows-H1L1-adiA.txt
    np.savetxt(good_win_file, good_wins, fmt = "%10.0f")

    inj_times_file =  os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/injection_times-' + waveform + '.txt' # ex :dag/injection_times-adiA.txt
    np.savetxt(inj_times_file, times, fmt = "%10.0f")


    # Create and write the dag file
    # 1 JOB = 1 Waveform, 1 Alpha factor and JOB_SIZE injections to perform
    jobId = 1
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stamp_as_inj.dag'
    with open(dag_file,'w') as f:
        for alpha in alphas:
            istart = 0
            istop = -1
            while istop < N_inj :
                istop = min(istop + p['JOB_SIZE'], N_inj)

                f.write('JOB '+ str(jobId) + ' dag/stamp_as_stage1.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--dag_inj_job\" ')
                f.write('WVF=\"' + waveform + '\" ')
                f.write('ALPHA=\"' + str(alpha) + '\" ')
                f.write('ISTART=\"' + str(istart) + '\" ')
                f.write('ISTOP=\"' + str(istop) + '\" ')

                f.write('\n \n')
                jobId = jobId + 1
                istart = istop + 1

    print('Dag file created : ' + dag_file + '.\nDag contains ' + str(jobId) + ' jobs.')








