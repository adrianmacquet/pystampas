#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Apr 11 12:15:51 2019

@author: amacquet

This module contains the functions that create dag files for PREPROC, STAGE1, BKG and INJ.
"""
import os
import sys

import numpy as np

from pystampas.params import read_params, read_yaml
from pystampas.windows import windows_from_segments, segments_from_windows, intersect_segments
from pystampas import injections as inj


def dag_preproc(det):
    """Generates a preproc dag for a given detector"""

    print('Creating preproc dag... \n')
    # Read and check parameters
    p = read_params('preproc')

    # Create subdirectories
    os.makedirs('dag/PREPROC', exist_ok=True)
    os.makedirs('dag/logs/preproc', exist_ok=True)
    os.makedirs(p['PREPROC_DIR'], exist_ok=True)
    os.makedirs(p['PREPROC_DIR'] + '/' + det, exist_ok=True)

    # Create windows file from segments
    win_file = 'dag/PREPROC/windows-' + det + '.txt'
    segments_file = 'segments/segments-' + det + '.txt'
    try:
        segments = np.loadtxt(segments_file, usecols=(1,2))
    except OSError:
        segments = np.array([[p['START'] - p['TIME_BUFFER'], p['STOP'] + p['TIME_BUFFER']]])    # If there is no segments file, assume data is continuous (eg for MC data)
    wins = windows_from_segments(segments, p, start = p['START'], stop = p['STOP'])
    np.savetxt(win_file, wins)
    N_win = len(wins)

    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' windows.')

    # Create and write the dag file : 1 job = JOB_SIZE windows to preprocess
    jobId = 1
    dag_file = 'dag/PREPROC/stampy_preproc_' + det + '.dag'
    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + p['PROJECT_NAME']
    os.makedirs(scratchPath, exist_ok=True)
    os.makedirs(scratchPath + '/dag/logs/preproc', exist_ok=True)
    with open(dag_file, 'w') as f:
        wstart = 0
        wstop = -1
        while wstop < N_win - 1:
            wstop = min(wstop + p['JOB_SIZE'], N_win - 1)
            f.write('JOB '+ str(jobId) + ' dag/stampy_preproc.sub \n')
            f.write('RETRY ' + str(jobId) + ' 1 \n')
            f.write('VARS '+ str(jobId) + ' ')
            f.write('CMD=\"--job_preproc\" ')
            f.write('DET=\"' + str(det) + '\" ')
            f.write('START_WIN=\"' + str(wstart) + '\" ')
            f.write('STOP_WIN=\"' + str(wstop) + '\" ')
            f.write('scratchPath=\"' + scratchPath + '\" ')
            f.write('JOB_ID=\"' + str(jobId) + '\" ')
            f.write('\n \n')
            jobId = jobId + 1
            wstart = wstop + 1

    # Compute and save new segments
    # (because of buffers and window slicing we lose a bit of data)
    new_segments = segments_from_windows(wins)
    np.savetxt(p['PREPROC_DIR'] + '/segments-' + det + '.txt', new_segments)

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' jobs.\n')


def dag_inj(det1, det2):
    """Generates an injection dag for a given pair of detectors."""

    # Read parameters and waveform dictionnary
    p = read_params('inj')
    wvf_dic = read_yaml('params/waveforms.yml')

    # Create subdirectories
    os.makedirs('dag/INJ', exist_ok=True)
    os.makedirs('dag/logs/inj', exist_ok=True)
    os.makedirs('inj/raw', exist_ok=True)
    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + p['PROJECT_NAME']
    os.makedirs(scratchPath, exist_ok=True)
    os.makedirs(scratchPath + '/dag/logs/inj', exist_ok=True)


    waveforms = list(wvf_dic.keys())
    N_inj = p['INJ']['N_INJ']
    max_duration = p['INJ']['MAX_DURATION']

    # Create windows file from segments
    segments_file = 'segments/segments-' + det1 + det2 + '.txt'
    win_file = 'dag/INJ/windows-' + det1 + det2 + '.txt'
    try:
        segments = np.loadtxt(segments_file)
    except OSError:
        segments = np.array([[p['START'] - p['TIME_BUFFER'], p['STOP'] + p['TIME_BUFFER']]])
    wins = windows_from_segments(segments, p, start = p['START'], stop = p['STOP'])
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
                    f.write('scratchPath=\"' + scratchPath + '\" ')
                    f.write('JOB_ID=\"' + str(jobId) + '\" ')
                    f.write('\n \n')

                    jobId = jobId + 1
                    istart = istart + p['JOB_SIZE']

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' jobs.\n')


def dag_stage1(det1, det2):
    """Generates background stage1 dag."""

    # Read parameters
    p = read_params('bkg')

    # Create subdirectories
    os.makedirs('dag/BKG', exist_ok=True)
    os.makedirs('dag/logs/stage1', exist_ok=True)
    os.makedirs('stage1/raw', exist_ok=True)
    os.makedirs('stage1/raw/' + det1, exist_ok=True)
    os.makedirs('stage1/raw/' + det2, exist_ok=True)
    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + p['PROJECT_NAME']
    os.makedirs(scratchPath, exist_ok=True)
    os.makedirs(scratchPath  + '/dag/logs/stage1', exist_ok=True)
    # Create windows file from segments
    win_file = 'dag/BKG/windows-' + det1 + det2 + '.txt'
    segment_file1 = p['PREPROC_DIR'] + '/segments-' + det1 + '.txt'
    segment_file2 = p['PREPROC_DIR'] + '/segments-' + det2 + '.txt'

    segs1 = np.loadtxt(segment_file1, ndmin=2)
    segs2 = np.loadtxt(segment_file2, ndmin=2)

    segments = intersect_segments(segs1, segs2)

    wins = windows_from_segments(segments, p, start=p['START'], stop=p['STOP'], overlap=p['OVERLAP'])
    np.savetxt(win_file, wins)
    os.popen('cp ' + win_file + ' dag/BKG/windows-' + det1 + '.txt')
    os.popen('cp ' + win_file + ' dag/BKG/windows-' + det2 + '.txt')
    os.popen('cp ' + win_file + ' dag/BKG/windows-' + det2 + det1 + '.txt')
    N_win = len(wins)

    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' window(s).')

    # Create and write the dag file : 1 job = JOB_SIZE windows to process.
    jobId = 1
    dag_file = 'dag/BKG/stampy_stage1_' + det1 + det2 + '.dag'
    with open(dag_file,'w') as f:

        for det in [det1, det2]:#, det2]:
            wstart = 0
            wstop = -1
            while wstop < N_win - 1:
                wstop = min(wstop + p['JOB_SIZE_STAGE1'], N_win - 1)

                f.write('JOB '+ str(jobId) + ' dag/stampy_stage1.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--job_stage1\" ')
                f.write('DET=\"' + det + '\" ')
                f.write('START_WIN=\"' + str(wstart) + '\" ')
                f.write('STOP_WIN=\"' + str(wstop) + '\" ')
                f.write('JOB_ID=\"' + str(jobId) + '\" ')
                f.write('scratchPath=\"' + scratchPath + '\" ')

                f.write('\n \n')
                jobId = jobId + 1
                wstart = wstop + 1

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s).\n')

def dag_stage2(det1, det2):
    """Generates background stage2 dag."""

    # Read parameters
    p = read_params('bkg')

    # Create subdirectories
    os.makedirs('dag/logs/stage2', exist_ok=True)
    os.makedirs('stage2/' + det1 + det2, exist_ok=True)
    os.makedirs('stage2/' + det1 + det2 + '/summary', exist_ok=True)
    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + p['PROJECT_NAME']
    os.makedirs(scratchPath, exist_ok=True)
    os.makedirs(scratchPath + '/dag/logs/stage2', exist_ok=True)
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

    # Create and write the dag file : 1 job = N1 clusters * N2 big lags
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
                #print(lag_stop, cl_stop)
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
                f.write('scratchPath=\"' + scratchPath + '\" ')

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
                f.write('scratchPath=\"' + scratchPath + '\" ')

                f.write('\n \n')
                jobId = jobId + 1
                lag_start = lag_stop + 1

            cl_start = cl_stop + 1

    # Compute lifetime
    real_lifetime = p['MAP_DUR'] * N_win_tot
    if p['OVERLAP'] > 0:
        real_lifetime /= 2
    n_minilag = int(p['MAP_DUR'] / p['MINILAG_DT'])
    bkg_lifetime = real_lifetime * n_minilag * p['N_LAG']

    with open('dag/BKG/lifetime_' + det1 + det2 + '.txt', 'w') as f:
        f.write(str(real_lifetime) + '\n')
        f.write(str(bkg_lifetime))

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s).\n')

def dag_bkg_onestage(det1, det2):
    """Generates BKG dag for single stage analysis."""

    # Read parameters
    p = read_params('bkg-onestage')

    # Create subdirectories
    os.makedirs('dag/BKG_ONESTAGE', exist_ok=True)
    os.makedirs('bkg_onestage/raw', exist_ok=True)
    os.makedirs('bkg_onestage/raw/' + det1 + det2, exist_ok=True)
    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + p['PROJECT_NAME']
    os.makedirs(scratchPath, exist_ok=True)
    os.makedirs(scratchPath  + '/dag/logs/bkg_onestage', exist_ok=True)

    # Create windows file from segments
    win_file = 'dag/BKG/windows-' + det1 + det2 + '.txt'
    segment_file1 = p['PREPROC_DIR'] + '/segments-' + det1 + '.txt'
    segment_file2 = p['PREPROC_DIR'] + '/segments-' + det2 + '.txt'

    segs1 = np.loadtxt(segment_file1, ndmin=2)
    segs2 = np.loadtxt(segment_file2, ndmin=2)

    segments = intersect_segments(segs1, segs2)

    wins = windows_from_segments(segments, p, start=p['START'], stop=p['STOP'], overlap=p['OVERLAP'])
    np.savetxt(win_file, wins)

    N_win = len(wins)

    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' window(s).')

    # Create and write the dag file : 1 job = JOB_SIZE windows to process.
    jobId = 1
    dag_file = 'dag/BKG_ONESTAGE/pystampas_bkg_onestage_' + det1 + det2 + '.dag'
    with open(dag_file,'w') as f:

        wstart = 0
        wstop = -1
        while wstop < N_win - 1:
            wstop = min(wstop + p['JOB_SIZE_STAGE1'], N_win - 1)

            f.write('JOB '+ str(jobId) + ' dag/stampy_stage1.sub \n')
            f.write('RETRY ' + str(jobId) + ' 1 \n')
            f.write('VARS '+ str(jobId) + ' ')
            f.write('CMD=\"--job_stage1\" ')
            f.write('DET1=\"' + det1 + '\" ')
            f.write('DET2=\"' + det1 + '\" ')
            f.write('START_WIN=\"' + str(wstart) + '\" ')
            f.write('STOP_WIN=\"' + str(wstop) + '\" ')
            f.write('JOB_ID=\"' + str(jobId) + '\" ')
            f.write('scratchPath=\"' + scratchPath + '\" ')

            f.write('\n \n')
            jobId = jobId + 1
            wstart = wstop + 1

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s).\n')



def dag_psd(det):
    """Generates psd dag."""

    # Read parameters
    p = read_params('preproc')

    # Create subdirectories
    os.makedirs('dag/PSD', exist_ok=True)
    os.makedirs('dag/logs/psd', exist_ok=True)
    os.makedirs('psd/' + det, exist_ok=True)

    # Create windows file from segments
    win_file = 'dag/PSD/windows-' + det + '.txt'
    segment_file = p['PREPROC_DIR'] + '/segments-' + det + '.txt'

    segments = np.loadtxt(segment_file, ndmin=2)
    wins = windows_from_segments(segments, p, start=p['START'], stop=p['STOP'])
    np.savetxt(win_file, wins)
    N_win = len(wins)

    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' window(s).')

    # Create and write the dag file : 1 job = JOB_SIZE windows to process.
    jobId = 1
    dag_file = 'dag/PSD/stampy_psd_' + det + '.dag'
    with open(dag_file,'w') as f:
        wstart = 0
        wstop = -1
        while wstop < N_win - 1:
            wstop = min(wstop + p['JOB_SIZE'], N_win - 1)

            f.write('JOB '+ str(jobId) + ' dag/stampy_psd.sub \n')
            f.write('RETRY ' + str(jobId) + ' 1 \n')
            f.write('VARS '+ str(jobId) + ' ')
            f.write('CMD=\"--job_psd\" ')
            f.write('DET=\"' + det + '\" ')
            f.write('START_WIN=\"' + str(wstart) + '\" ')
            f.write('STOP_WIN=\"' + str(wstop) + '\" ')

            f.write('\n \n')
            jobId = jobId + 1
            wstart = wstop + 1

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s).\n')












