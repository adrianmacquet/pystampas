#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Functions related to dag management.
"""
import os
import sys

import numpy as np

from pystampas.params import read_params, read_yaml
from pystampas.windows import generate_windows_from_segments, compute_total_time, intersect_segments, exclude_segment
from pystampas import injections as inj

# Comment ok

def dag_preproc(ifo):
    """Set up preprocessing HTCondor dag for a given detector.

    Pre-processing consists in generating ft-maps from strain time-series.

    Parameters
    ----------
    ifo : str
        name of the detector [H1 / H2 / L1 / V1 / K1 / G1].
    """

    print('Set-up preproc dag... \n')
    # Read and check parameters
    p = read_params('preproc')

    # Create subdirectories
    os.makedirs('dag/PREPROC', exist_ok=True)
    os.makedirs(p['PREPROC_DIR'], exist_ok=True)
    os.makedirs(p['PREPROC_DIR'] + '/' + ifo, exist_ok=True)

    # Split analysis into windows
    print('Generate windows from segments...')
    buffer = p['TIME_BUFFER'] * np.max(p['DELTA_T'])
    win_file = 'dag/PREPROC/windows-' + ifo + '.txt'
    segments_file = 'segments/segments-' + ifo + '.txt'
    try:
        segments = np.loadtxt(segments_file, usecols=(0,1))
    except OSError:
        # If there is no segments file, assume data is continuous (eg for MC data)
        print('Warning : segments file ' + segments_file + ' could not be read. Data will be \
              considered to be continuous.')
        segments = np.array([[p['START'] - buffer, p['STOP'] + buffer]])


    wins = generate_windows_from_segments(segments, p['MAP_DUR'], start=p['START'],\
                                          stop=p['STOP'], overlap=p['OVERLAP'], buffer=buffer)
    if 'EXCLUDE_SEGMENT' in p:
        wins = exclude_segment(wins, p['EXCLUDE_SEGMENT'][0], p['EXCLUDE_SEGMENT'][1])

    np.savetxt(win_file, wins, fmt='%.0f')

    N_win = len(wins)
    total_time = N_win * p['MAP_DUR']
    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' windows.')
    print('Duration of data processed : ' + format(total_time / 86400, '.2f') + ' day(s).')

    # Create and write the dag file : 1 job = JOB_SIZE windows to preprocess
    print('Write dag file...')
    jobId = 1
    dag_file = 'dag/PREPROC/pystampas_preproc_' + ifo + '.dag'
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
            f.write('ifo=\"' + str(ifo) + '\" ')
            f.write('START_WIN=\"' + str(wstart) + '\" ')
            f.write('STOP_WIN=\"' + str(wstop) + '\" ')
            f.write('scratchPath=\"' + scratchPath + '\" ')
            f.write('JOB_ID=\"' + str(jobId) + '\" ')
            f.write('\n \n')
            jobId = jobId + 1
            wstart = wstop + 1

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' jobs.')
    print('To run the dag : condor_submit_dag ' + dag_file + '.\n')


def dag_inj(ifo1, ifo2):
    """Set up injections HTCondor dag for a given detector pair.

    Injections dag consists in injecting waveforms into the strain time-series at several
    amplitudes and try to recover the signal to estimate the pipeline sensitivity.

    Parameters
    ----------
    ifo1 : str
        name of detector 1 [H1 / H2 / L1 / V1 / K1 / G1].
    ifo2 : str
        name of detector 2 [H1 / H2 / L1 / V1 / K1 / G1].

    Notes
    -----
    Order of detector does not matter.
    """

    print('Set-up injections dag...')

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
    buffer = p['TIME_BUFFER'] * np.max(p['DELTA_T'])
    segments_file = 'segments/segments-' + ifo1 + ifo2 + '.txt'
    win_file = 'dag/INJ/windows-' + ifo1 + ifo2 + '.txt'
    try:
        segments = np.loadtxt(segments_file, usecols=(0,1))
    except OSError:
        segments = np.array([[p['START'] - buffer, p['STOP'] + buffer]])
        print('No segment file found. Will assume continuous data segment.')
    
    wins = generate_windows_from_segments(segments, p['MAP_DUR'], start=p['START'],\
                                          stop=p['STOP'], overlap=p['OVERLAP'], buffer=buffer)
    if 'EXCLUDE_SEGMENT' in p:
        wins = exclude_segment(wins, p[0], p[1])

    np.savetxt(win_file, wins, fmt='%.0f')

    total_time = compute_total_time(wins)

    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' windows.')
    print('Duration of data processed : ' + format(total_time / 86400, '.2f') + ' day(s).')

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
    dag_file = 'dag/INJ/pystampas_inj_' + ifo1 + ifo2 + '.dag'
    with open(dag_file,'w') as f:
        for wvf in waveforms:
            alphas = wvf_dic[wvf]
            for alpha in alphas:
                if os.path.exists('inj/' + ifo1 + ifo2 + '/' + wvf + '/' + str(alpha)):
                    continue # Skip if this factor is already done (sometimes you restart dag with new alphas)
                istart = 0
                while istart < N_inj :

                    f.write('JOB '+ str(jobId) + ' dag/pystampas_inj.sub \n')
                    f.write('RETRY ' + str(jobId) + ' 1 \n')
                    f.write('VARS '+ str(jobId) + ' ')
                    f.write('CMD=\"--job_inj\" ')
                    f.write('ifo1=\"' + ifo1 + '\" ')
                    f.write('ifo2=\"' + ifo2 + '\" ')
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

def dag_stage1(ifo1, ifo2):
    """Set up stage 1 HTCondor dag for a given detector.

    Parameters
    ----------
    ifo1 : str
        name of the detector 1 [H1 / L1 / V1].
    ifo2 : str
        name of the detector 2 [H1 / L1 / V1].
    """

    print('Set-up stage 1 dag...\n')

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
    win_file = 'dag/BKG/windows-' + ifo1 + ifo2 + '.txt'
    segment_file1 = 'segments/segments-' + ifo1 + '.txt'
    segment_file2 = 'segments/segments-' + ifo2 + '.txt'

    try:
        segs1 = np.loadtxt(segment_file1, ndmin=2)
    except OSError:
        print('Error : segments file ' + segment_file1 + ' not found. Check preproc files.')
        segs1 = np.array([[p['START'] - 16.0, p['STOP'] + 16.0]])
    try:
        segs2 = np.loadtxt(segment_file2, ndmin=2)
    except OSError:
        print('Error : segments file ' + segment_file2 + ' not found. Check preproc files.')
        segs2 = np.array([[p['START'] - 16.0, p['STOP'] + 16.0]])
    segments = intersect_segments(segs1, segs2)
    buffer = p['TIME_BUFFER'] * np.max(p['DELTA_T'])
    
    wins = generate_windows_from_segments(segments, p['MAP_DUR'], start=p['START'],\
                                          stop=p['STOP'], overlap=p['OVERLAP'], buffer=buffer)
    
    if 'EXCLUDE_SEGMENT' in p:
        wins = exclude_segment(wins, p[0], p[1])
    
    np.savetxt(win_file, wins, fmt='%.0f')
    os.popen('cp ' + win_file + ' dag/BKG/windows-' + ifo1 + '.txt')
    os.popen('cp ' + win_file + ' dag/BKG/windows-' + ifo2 + '.txt')
    os.popen('cp ' + win_file + ' dag/BKG/windows-' + ifo2 + ifo1 + '.txt')

    N_win = len(wins)
    total_time = compute_total_time(wins)
    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' windows.')
    print('Duration of data processed : ' + format(total_time / 86400, '.2f') + ' day(s).')

    # Create and write the dag file : 1 job = JOB_SIZE windows to process.
    print('Writing dag file...')
    jobId = 1
    dag_file = 'dag/BKG/pystampas_stage1_' + ifo1 + ifo2 + '.dag'
    with open(dag_file,'w') as f:

        for ifo in [ifo1, ifo2]:
            wstart = 0
            wstop = -1
            while wstop < N_win - 1:
                wstop = min(wstop + p['JOB_SIZE_STAGE1'], N_win - 1)

                f.write('JOB '+ str(jobId) + ' dag/pystampas_stage1.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--job_stage1\" ')
                f.write('ifo=\"' + ifo + '\" ')
                f.write('START_WIN=\"' + str(wstart) + '\" ')
                f.write('STOP_WIN=\"' + str(wstop) + '\" ')
                f.write('JOB_ID=\"' + str(jobId) + '\" ')
                f.write('scratchPath=\"' + scratchPath + '\" ')

                f.write('\n \n')
                jobId = jobId + 1
                wstart = wstop + 1

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s).\n')
    print('To run the dag : condor_submit_dag ' + dag_file + '.\n')

def dag_stage2(ifo1, ifo2):
    """Set up stage 2 HTCondor dag for a given detector.

    Parameters
    ----------
    ifo1 : str
        name of detector 1 [H1 / H2 / L1 / V1 / K1 / G1].
    ifo2 : str
        name of detector 2 [H1 / H2 / L1 / V1 / K1 / G1].
    """

    print('Set-up stage2 dag...\n')
    # Read parameters
    p = read_params('bkg')

    # Create subdirectories
    os.makedirs('stage2/' + ifo1 + ifo2, exist_ok=True)
    os.makedirs('stage2/' + ifo1 + ifo2 + '/summary', exist_ok=True)
    os.makedirs('stage2/' + ifo1 + ifo2 + '/ftmaps', exist_ok=True)
    os.makedirs('stage2/' + ifo2 + ifo1, exist_ok=True)
    os.makedirs('stage2/' + ifo2 + ifo1 + '/summary', exist_ok=True)
    os.makedirs('stage2/' + ifo2 + ifo1 + '/ftmaps', exist_ok=True)
    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + p['PROJECT_NAME']
    os.makedirs(scratchPath, exist_ok=True)
    os.makedirs(scratchPath + '/logs/stage2', exist_ok=True)

    # Read windows file generated at stage 1
    win_file = 'dag/BKG/windows-' + ifo1 + ifo2 + '.txt'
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
    iwins_ifo1 = np.array(os.listdir('stage1/raw/' + ifo1), dtype=np.int64)
    iwins_ifo2 = np.array(os.listdir('stage1/raw/' + ifo2), dtype=np.int64)
    wins_ifo1 = wins[iwins_ifo1]
    wins_ifo2 = wins[iwins_ifo2]
    np.savetxt('dag/BKG/goodwindows_' + ifo1 + '.txt', iwins_ifo1, fmt='%d')
    np.savetxt('dag/BKG/goodwindows_' + ifo2 + '.txt', iwins_ifo2, fmt='%d')
    N_win_cl1 = len(wins_ifo1)
    N_win_cl2 = len(wins_ifo2)

    # Create and write the dag file : 1 job = N1 clusters * N2 big lags
    print('Writing dag file...')
    jobId = 1
    dag_file = 'dag/BKG/pystampas_stage2_' + ifo1 + ifo2 + '.dag'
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
                f.write('ifo1=\"' + ifo1 + '\" ')
                f.write('ifo2=\"' + ifo2 + '\" ')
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

        # ifo2 - ifo1
        cl_start = 0
        cl_stop = -1
        while cl_stop < N_win_cl2 -1:
            cl_stop = min(cl_stop + p['N_CLUSTER_JOB'], N_win_cl2 -1)

            lag_start = 0
            lag_stop = -1

            while lag_stop < p['N_LAG'] -1:
                lag_stop = min(lag_stop + p['N_LAG_JOB'], p['N_LAG'] - 1)
                f.write('JOB '+ str(jobId) + ' dag/pystampas_stage2.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--job_stage2\" ')
                f.write('ifo1=\"' + ifo2 + '\" ')
                f.write('ifo2=\"' + ifo1 + '\" ')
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
    bkg_lifetime = real_lifetime * n_minilag * p['N_LAG']

    with open('dag/BKG/lifetime_' + ifo1 + ifo2 + '.txt', 'w') as f:
        f.write(str(real_lifetime) + '\n')
        f.write(str(bkg_lifetime))

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s).\n')
    print(str(n_minilag * p['N_LAG']) + ' time-slides will be performed.')
    print('Background lifetime : ' + format(bkg_lifetime /(86400*365.25), '.2f') + ' years.')
    print('To run the dag : condor_submit_dag ' + dag_file + '.\n')


def dag_zerolag(ifo1, ifo2):
    """Set up stage 2 dag for a given detector and zero-lag analysis

    Zero-lag analysis is identical to background analysis except that data is not time-shifted.

    Parameters
    ----------
    ifo1 : str
        name of the detector 1 [H1 / L1 / V1].
    ifo2 : str
        name of the detector 2 [H1 / L1 / V1].
    """

    print('Generate stage2 dag for zero-lag analysis...\n')
    # Read parameters
    p = read_params('bkg')

    # Create subdirectories
    os.makedirs('dag/ZL', exist_ok=True)
    os.makedirs('zerolag/' + ifo1 + ifo2, exist_ok=True)
    os.makedirs('zerolag/' + ifo2 + ifo1, exist_ok=True)

    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + p['PROJECT_NAME']
    os.makedirs(scratchPath, exist_ok=True)
    os.makedirs(scratchPath + '/logs/zerolag', exist_ok=True)

    # Read windows file generated at stage 1
    win_file = 'dag/BKG/windows-' + ifo1 + ifo2 + '.txt'
    print('Read windows file ' + win_file + ' generated at stage1...\n')
    try:
        wins = np.loadtxt(win_file)
    except OSError:
        print('Error : cannot read windows file. Check stage1 results.')
        sys.exit(1)

    # Look for windows that contain at least one cluster
    iwins_ifo1 = np.array(os.listdir('stage1/raw/' + ifo1), dtype=np.int64)
    iwins_ifo2 = np.array(os.listdir('stage1/raw/' + ifo2), dtype=np.int64)
    wins_ifo1 = wins[iwins_ifo1]
    wins_ifo2 = wins[iwins_ifo2]
    np.savetxt('dag/BKG/goodwindows_' + ifo1 + '.txt', iwins_ifo1, fmt='%d')
    np.savetxt('dag/BKG/goodwindows_' + ifo2 + '.txt', iwins_ifo2, fmt='%d')
    N_win_cl1 = len(wins_ifo1)
    N_win_cl2 = len(wins_ifo2)

    # Create and write the dag file : 1 job = N1 clusters to process
    print('Write dag file...')
    jobId = 1
    dag_file = 'dag/ZL/pystampas_zerolag_' + ifo1 + ifo2 + '.dag'
    with open(dag_file,'w') as f:
        cl_start = 0
        cl_stop = -1
        while cl_stop < N_win_cl1 -1:
            cl_stop = min(cl_stop + p['N_CLUSTER_JOB'], N_win_cl1 -1)

            f.write('JOB '+ str(jobId) + ' dag/pystampas_zerolag.sub \n')
            f.write('RETRY ' + str(jobId) + ' 1 \n')
            f.write('VARS '+ str(jobId) + ' ')
            f.write('CMD=\"--job_zerolag\" ')
            f.write('ifo1=\"' + ifo1 + '\" ')
            f.write('ifo2=\"' + ifo2 + '\" ')
            f.write('CL_START=\"' + str(cl_start) + '\" ')
            f.write('CL_STOP=\"' + str(cl_stop) + '\" ')
            f.write('JOB_ID=\"' + str(jobId) + '\" ')
            f.write('scratchPath=\"' + scratchPath + '\" ')

            f.write('\n \n')
            jobId = jobId + 1

            cl_start = cl_stop + 1

        # ifo2 - ifo1
        cl_start = 0
        cl_stop = -1
        while cl_stop < N_win_cl2 -1:
            cl_stop = min(cl_stop + p['N_CLUSTER_JOB'], N_win_cl2 -1)

            f.write('JOB '+ str(jobId) + ' dag/pystampas_zerolag.sub \n')
            f.write('RETRY ' + str(jobId) + ' 1 \n')
            f.write('VARS '+ str(jobId) + ' ')
            f.write('CMD=\"--job_zerolag\" ')
            f.write('ifo1=\"' + ifo2 + '\" ')
            f.write('ifo2=\"' + ifo1 + '\" ')
            f.write('CL_START=\"' + str(cl_start) + '\" ')
            f.write('CL_STOP=\"' + str(cl_stop) + '\" ')
            f.write('JOB_ID=\"' + str(jobId) + '\" ')
            f.write('scratchPath=\"' + scratchPath + '\" ')

            f.write('\n \n')
            jobId = jobId + 1

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s).\n')
    print('To run the dag : condor_submit_dag ' + dag_file + '.\n')












