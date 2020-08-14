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
    """Generates a preproc dag for a given detector."""

    print('Creating preproc dag... \n')
    # Read and check parameters
    p = read_params('preproc')

    # Create subdirectories
    os.makedirs('dag/PREPROC', exist_ok=True)
    os.makedirs(p['PREPROC_DIR'], exist_ok=True)
    os.makedirs(p['PREPROC_DIR'] + '/' + det, exist_ok=True)

    # Create windows file from segments
    print('Generate windows from segments...')
    win_file = 'dag/PREPROC/windows-' + det + '.txt'
    segments_file = 'segments/segments-' + det + '.txt'
    try:
        segments = np.loadtxt(segments_file, usecols=(1,2))
    except OSError:
        # If there is no segments file, assume data is continuous (eg for MC data)
        print('No segment file found. Will assume continuous data segment.')
        segments = np.array([[p['START'] - p['TIME_BUFFER'], p['STOP'] + p['TIME_BUFFER']]])
    wins = windows_from_segments(segments, p, start = p['START'], stop = p['STOP'])
    np.savetxt(win_file, wins, fmt='%.0f')

    N_win = len(wins)
    total_time = N_win * p['MAP_DUR']
    lost_time = p['STOP'] - p['START'] - total_time
    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' windows.')
    print('Duration of data processed : ' + format(total_time / 86400, '.2f') + ' day(s).')
    print(format(lost_time / 86400, '.2f') + ' day(s) of analysis have been lost due to buffers.\n')

    # Create and write the dag file : 1 job = JOB_SIZE windows to preprocess
    print('\n Generating dag file...')
    jobId = 1
    dag_file = 'dag/PREPROC/pystampas_preproc_' + det + '.dag'
    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + p['PROJECT_NAME']
    os.makedirs(scratchPath, exist_ok=True)
    os.makedirs(scratchPath + '/logs/preproc', exist_ok=True)
    with open(dag_file, 'w') as f:
        wstart = 0
        wstop = -1
        while wstop < N_win - 1:
            wstop = min(wstop + p['JOB_SIZE'], N_win - 1)
            f.write('JOB '+ str(jobId) + ' dag/pystampas_preproc.sub \n')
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
    np.savetxt(p['PREPROC_DIR'] + '/segments-' + det + '.txt', new_segments, fmt='%.0f')

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' jobs.')
    print('To run the dag : condor_submit_dag ' + dag_file + '.\n')


def dag_inj(det1, det2):
    """Generates an injection dag for a given pair of detectors."""

    print('Creating injections dag...')

    # Read parameters and waveform dictionnary
    p = read_params('inj')
    wvf_dic = read_yaml('params/waveforms.yml')

    # Create subdirectories
    os.makedirs('dag/INJ', exist_ok=True)
    os.makedirs('inj', exist_ok=True)
    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + p['PROJECT_NAME']
    os.makedirs(scratchPath, exist_ok=True)
    os.makedirs(scratchPath + '/logs/inj', exist_ok=True)

    waveforms = list(wvf_dic.keys())
    N_inj = p['INJ']['N_INJ']
    max_duration = p['INJ']['MAX_DURATION']

    # Create windows file from segments
    print('Generate windows from segments...')
    segments_file = 'segments/segments-' + det1 + det2 + '.txt'
    win_file = 'dag/INJ/windows-' + det1 + det2 + '.txt'
    try:
        segments = np.loadtxt(segments_file, usecols=(1,2))
    except OSError:
        segments = np.array([[p['START'] - p['TIME_BUFFER'], p['STOP'] + p['TIME_BUFFER']]])
        print('No segment file found. Will assume continuous data segment.')

    wins = windows_from_segments(segments, p, start=p['START'], stop=p['STOP'], overlap=p['OVERLAP'])
    np.savetxt(win_file, wins, fmt='%.0f')

    N_win = len(wins)
    total_time = N_win * p['MAP_DUR']
    if p['OVERLAP'] > 0:
        total_time = total_time / 2

    lost_time = p['STOP'] - p['START'] - total_time
    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' windows.')
    print('Duration of data processed : ' + format(total_time / 86400, '.2f') + ' day(s).')
    print(format(lost_time / 86400, '.2f') + ' day(s) of analysis have been lost due to buffers.\n')

    # Generate or load injection times
    if p['INJ']['TIMES'] == 'random':
        print('\nGenerating random injection times (uniform distribution over segments)...')
        times = inj.generate_injection_times(wins, N_inj, max_duration)
        inj_times_file = 'dag/INJ/injection_times.txt'
        np.savetxt(inj_times_file, times, fmt = "%10.0f")
    else:
        try:
            print('Reading injection times from ' + p['INJ']['TIMES'] + '...\n')
            times = np.loadtxt(p['INJ']['TIMES'])
        except OSError:
            print('Error : cannot read file ' + p['INJ']['TIMES'] + '...Aborting.')
            sys.exit(1)

    # Create and write the dag file
    # 1 JOB = 1 Waveform, 1 Alpha factor and JOB_SIZE injections to perform
    print('Writing dag file...')
    jobId = 1
    dag_file = 'dag/INJ/pystampas_inj_' + det1 + det2 + '.dag'
    with open(dag_file,'w') as f:
        for wvf in waveforms:
            alphas = wvf_dic[wvf]
            for alpha in alphas:
                istart = 0
                while istart < N_inj :

                    f.write('JOB '+ str(jobId) + ' dag/pystampas_inj.sub \n')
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
    print('To run the dag : condor_submit_dag ' + dag_file + '.\n')

def dag_stage1(det1, det2):
    '''Generates background stage1 dag.'''

    print('Creating stage 1 dag...\n')

    # Read parameters
    p = read_params('bkg')

    # Create subdirectories
    os.makedirs('dag/BKG', exist_ok=True)
    os.makedirs('stage1', exist_ok=True)
    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + p['PROJECT_NAME']
    os.makedirs(scratchPath, exist_ok=True)
    os.makedirs(scratchPath  + '/logs/stage1', exist_ok=True)

    # Create windows file from segments
    # Segments should have been generated during preprocessing
    print('Generate windows from segments...')
    win_file = 'dag/BKG/windows-' + det1 + det2 + '.txt'
    segment_file1 = p['PREPROC_DIR'] + '/segments-' + det1 + '.txt'
    segment_file2 = p['PREPROC_DIR'] + '/segments-' + det2 + '.txt'

    try:
        segs1 = np.loadtxt(segment_file1, ndmin=2)
    except OSError:
        print('Error : segments file ' + segment_file1 + ' not found. Check preproc files.')
    try:
        segs2 = np.loadtxt(segment_file2, ndmin=2)
    except OSError:
        print('Error : segments file ' + segment_file2 + ' not found. Check preproc files.')

    segments = intersect_segments(segs1, segs2)

    wins = windows_from_segments(segments, p, start=p['START'], stop=p['STOP'], overlap=p['OVERLAP'])
    np.savetxt(win_file, wins)
    os.popen('cp ' + win_file + ' dag/BKG/windows-' + det1 + '.txt')
    os.popen('cp ' + win_file + ' dag/BKG/windows-' + det2 + '.txt')
    os.popen('cp ' + win_file + ' dag/BKG/windows-' + det2 + det1 + '.txt')

    N_win = len(wins)
    total_time = N_win * p['MAP_DUR']
    if p['OVERLAP'] > 0:
        total_time = total_time / 2
    lost_time = p['STOP'] - p['START'] - total_time
    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' windows.')
    print('Duration of data processed : ' + format(total_time / 86400, '.2f') + ' day(s).')
    print(format(lost_time / 86400, '.2f') + ' day(s) of analysis have been lost due to buffers.\n')


    # Create and write the dag file : 1 job = JOB_SIZE windows to process.
    print('Writing dag file...')
    jobId = 1
    dag_file = 'dag/BKG/pystampas_stage1_' + det1 + det2 + '.dag'
    with open(dag_file,'w') as f:

        for det in [det1, det2]:
            wstart = 0
            wstop = -1
            while wstop < N_win - 1:
                wstop = min(wstop + p['JOB_SIZE_STAGE1'], N_win - 1)

                f.write('JOB '+ str(jobId) + ' dag/pystampas_stage1.sub \n')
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
    print('To run the dag : condor_submit_dag ' + dag_file + '.\n')

def dag_stage2(det1, det2):
    """Generates background stage2 dag."""

    print('Generating stage2 dag...\n')
    # Read parameters
    p = read_params('bkg')

    # Create subdirectories
    os.makedirs('stage2/' + det1 + det2, exist_ok=True)
    os.makedirs('stage2/' + det1 + det2 + '/summary', exist_ok=True)
    os.makedirs('stage2/' + det2 + det1, exist_ok=True)
    os.makedirs('stage2/' + det2 + det1 + '/summary', exist_ok=True)

    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + p['PROJECT_NAME']
    os.makedirs(scratchPath, exist_ok=True)
    os.makedirs(scratchPath + '/logs/stage2', exist_ok=True)

    # Read windows file generated at stage 1
    win_file = 'dag/BKG/windows-' + det1 + det2 + '.txt'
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

    # Look for windows that contain at least one cluster
    iwins_det1 = np.array(os.listdir('stage1/raw/' + det1), dtype=np.int64)
    iwins_det2 = np.array(os.listdir('stage1/raw/' + det2), dtype=np.int64)
    wins_det1 = wins[iwins_det1]
    wins_det2 = wins[iwins_det2]
    np.savetxt('dag/BKG/goodwindows_' + det1 + '.txt', iwins_det1, fmt='%d')
    np.savetxt('dag/BKG/goodwindows_' + det2 + '.txt', iwins_det2, fmt='%d')
    N_win_cl1 = len(wins_det1)
    N_win_cl2 = len(wins_det2)

    # Create and write the dag file : 1 job = N1 clusters * N2 big lags
    print('Writing dag file...')
    jobId = 1
    dag_file = 'dag/BKG/pystampas_stage2_' + det1 + det2 + '.dag'
    with open(dag_file,'w') as f:
        cl_start = 0
        cl_stop = -1
        while cl_stop < N_win_cl1 -1:
            cl_stop = min(cl_stop + p['N_CLUSTER_JOB'], N_win_cl1 -1)

            lag_start = 0
            lag_stop = -1

            while lag_stop < p['N_LAG'] -1:
                lag_stop = min(lag_stop + p['N_LAG_JOB'], p['N_LAG'] - 1)
                f.write('JOB '+ str(jobId) + ' dag/pystampas_stage2.sub \n')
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
                f.write('JOB '+ str(jobId) + ' dag/pystampas_stage2.sub \n')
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
    print('To run the dag : condor_submit_dag ' + dag_file + '.\n')


#-- END --#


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












