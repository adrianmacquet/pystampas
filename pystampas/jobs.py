#!/usr/bin/env python3
#1;5202;0c -*- coding: utf-8 -*-
"""
Functions called by condor jobs.
They are not meant to be called by user except for debugging.
"""
import os
import sys
import gc
import time
import re

import glob
import numpy as np

from pystampas.preproc import preproc_for_one_window, build_supermap, \
save_spectrogram, apply_frequency_notch
from pystampas.loader import load_preproc, load_spectrogram
from pystampas.stage1 import stage1_for_one_window
from pystampas.stage2 import stage2_with_minilags, stage2_without_minilag
from pystampas.params import read_params, read_inj_params
from pystampas.windows import select_windows
from pystampas.injections import Injection, generate_injection_parameters


trigger_type = np.dtype([('p_lambda', np.float64), ('snr', np.float64), ('snr1', np.float64),\
                         ('snr2', np.float64), ('start', np.float64), ('stop', np.float64),\
                         ('fmin', np.float64),  ('fmax', np.float64), \
                         ('ifo1', 'U2'), ('ifo2', 'U2'), ('tau', np.float64), ('npix', np.int32),\
                         ('e1_null', np.float64), ('e2_null', np.float64),\
                         ('snrfrac1', np.float64), ('start_lag', np.float64), \
                         ('minilag', np.int32), ('ftmap', 'U150'), ('ftmap1','U150'), \
                         ('ftmap2', 'U150')])


def job_preproc(ifo, wstart, wstop):
    """Function called by PREPROC HTCondor jobs.

    One preproc job builds and saves a given number of ft-maps for a given detector.

    Parameters
    ----------
    ifo : str
        Name of the detector.
    wstart : int
        Index of the first window to process.
    wstop :  int
        Index of the last window to process.

    Notes
    -----
    Windows index refer to a windows list located in dag/PREPROC.
    """

    t0 = time.time()
    print('Start PREPROC job for detector ' + ifo + ' and windows ' + str(wstart) + ' to ' + \
          str(wstop) + '...')

    # Read parameters and windows file
    p = read_params('preproc')
    win_file = 'dag/PREPROC/windows-' + ifo + '.txt'

    try:
        wins = np.loadtxt(win_file)
    except OSError as error:
        print('Error : impossible to read windows file ' + win_file + '.')
        print(error)
        sys.exit(1)

    # Loop over windows to analyze and call main preproc function
    for start, stop in zip(wins[wstart:wstop + 1 , 0], wins[wstart:wstop + 1 , 1]):
        preproc_for_one_window(ifo, start, stop, p)

    t1 = time.time()
    print('Job done in ' + format((t1 - t0) / 60, '.0f') + ' min.')

def job_inj(ifo1, ifo2, wvf, alpha, istart):
    """Function called by INJ HTCondor jobs.

    One job performs a given number of injections for a given waveform and amplitude factor.

    Parameters
    ----------
    ifo1 : str
        Name of detector 1.
    ifo2 : str
        Name of detector 2.
    wvf : str
        Name of the waveform.
    alpha : float
        Amplitude factor.
    istart : int
        Index of the first window to process.
    Notes
    -----
    Windows index refer to a windows list located in dag/INJ.
    The detectors 'ifo1' and 'ifo2' are treated symmetrically.
    """

    t0 = time.time()
    print('Starting INJ job for waveform ' + wvf + ' and alpha = ' + str(alpha) + '...')

    # Read parameter files
    p = read_params('inj')
    p_inj = read_inj_params(wvf)
    inj_times_file = 'dag/INJ/injection_times.txt'

    try:
        times = np.loadtxt(inj_times_file, ndmin=1)
    except OSError as error:
        print('Error : impossible to read injection times file ' + inj_times_file + '.')
        print(error)
        sys.exit(1)

    win_file = 'dag/INJ/windows-' + ifo1 + ifo2 + '.txt'
    try:
        wins = np.loadtxt(win_file)
    except OSError as error:
        print('Error : impossible to read windows file ' + win_file + '.')
        print(error)
        sys.exit(1)

    p['INJ']['WVF'] = wvf
    p['INJ']['ALPHA'] = alpha

    # Restrict frequency band to the boundaries of the injection to gain time
    if p.get('RESTRICT_BAND', False) == True:
        fmin = p_inj['FMIN'] - 20 - p['FREQUENCY_BUFFER']
        fmax = p_inj['FMAX'] + 20 + p['FREQUENCY_BUFFER']

        fmin = (fmin // 100) * 100
        fmax = (fmax// 100) * 100 + 100
        
        p['FMIN'] = max(fmin, p['FMIN'])
        p['FMAX'] = min(fmax, p['FMAX'])
    # Loop over injections to perform
    for i_inj in range(istart, min(istart + p['JOB_SIZE'], p['INJ']['N_INJ'])):
        print('Performing injection number ' + str(i_inj) + ' ...')

        start = times[i_inj]
        p['INJ']['START'] = start

        # Generate injection parameters (position and polarization)
        inj_params = generate_injection_parameters(p)

        # Instanciante Injection object
        inj = Injection(inj_params)
        # Select window(s) that overlap the injection (between 2 and 3)
        i_good_wins = select_windows(wins, start, start + p_inj['DURATION'])
        good_wins = wins[i_good_wins]

        if len(good_wins) == 0:
            print('Warning : no window has been found for an injection at time ' + str(start) + '.')
        else:
            print(str(len(good_wins)) + ' window(s) overlap the injection.')

        triggers = []

        # Perform analysis on these windows only
        for i, current_win in enumerate(good_wins):
            start = current_win[0]
            stop = current_win[1]

            # PREPROC
            ftmaps1 = preproc_for_one_window(ifo1, start, stop, p, inj)
            ftmaps2 = preproc_for_one_window(ifo2, start, stop, p, inj)
            
            # Do frequency notch
            if p['DO_FREQUENCY_NOTCH'] == True:
                for i, ft_map in enumerate(ftmaps1):
                    freqnotch_file = 'frequencies/' + ifo1 + '_RES-' + str(p['DELTA_T'][i]) + \
                    's-' + str(p['DELTA_F'][i]) + 'Hz.txt'
                    suspicious_freqs = np.loadtxt(freqnotch_file, ndmin=2)
                    if len(suspicious_freqs) > 0:
                        apply_frequency_notch(ft_map, suspicious_freqs[:, 1])

                for i, ft_map in enumerate(ftmaps2):
                    freqnotch_file = 'frequencies/' + ifo2 + '_RES-' + str(p['DELTA_T'][i]) + \
                    's-' + str(p['DELTA_F'][i]) + 'Hz.txt'
                    suspicious_freqs = np.loadtxt(freqnotch_file, ndmin=2)
                    if len(suspicious_freqs) > 0:
                        apply_frequency_notch(ft_map, suspicious_freqs[:, 1])


            # STAGE 1
            clusters1 = stage1_for_one_window(ftmaps1, ifo1, start, stop, p)
            clusters2 = stage1_for_one_window(ftmaps2, ifo2, start, stop, p)

            # STAGE 2 (for both order in ifo pair)
            if len(clusters1) > 0:
                
                supermap = build_supermap(ftmaps2)
                
                # Save map if requested
                if p.get('SAVE_FTMAPS_SAMPLE', False) == True and i_inj==0:
                    os.makedirs('inj/ftmaps', exist_ok=True)
                    filename = 'inj/ftmaps/ftmap_' + wvf + '_' + str(alpha) + '_' + ifo2 + '_' + str(i) + '.h5'
                    try:
                        supermap.write(filename, path='ABSOLUTE')
                    except:
                        pass
                for cl in clusters1:
                    clustermap = cl.reconstruct_ftmap()
                    trigger1 = stage2_without_minilag(clustermap, supermap, ifo1, ifo2, p)

                    triggers = np.append(triggers, trigger1)
                del clustermap
                del supermap
                gc.collect()

            if len(clusters2) > 0:
                supermap = build_supermap(ftmaps1)
                
                # Save map if requested
                if p.get('SAVE_FTMAPS_SAMPLE', False) == True and i_inj==0:
                    os.makedirs('inj/ftmaps', exist_ok=True)
                    filename = 'inj/ftmaps/ftmap_' + wvf + '_' + str(alpha) + '_' + ifo1 + '_' + str(i) + '.h5'
                    try:
                        supermap.write(filename, path='ABSOLUTE')
                    except:
                        pass
                for cl in clusters2:
                    clustermap = cl.reconstruct_ftmap()
                    trigger2 = stage2_without_minilag(clustermap, supermap, ifo2, ifo1, p)
                    triggers = np.append(triggers, trigger2)
                del clustermap
                del supermap
            del ftmaps1, ftmaps2, clusters1, clusters2
            gc.collect()

        # Save triggers and injection parameters
        if p['SAVE_TRIGGERS'] == True:
            folder = 'inj/' + ifo1 + ifo2 + '/' + p['INJ']['WVF'] + '/' + str(p['INJ']['ALPHA'])
            os.makedirs(folder, exist_ok=True)
            fname_trig = folder + '/triggers_' + str(i_inj)
            fname_inj = folder + '/inj_' + str(i_inj) + '.yml'

            inj.save(fname_inj)

            saved_triggers = []
            for tr in triggers:
                t = tuple(attr for attr in tr.values())
                saved_triggers.append(t)
            data = np.array(saved_triggers, dtype=trigger_type)
            np.save(fname_trig, data, allow_pickle=False)

    t1 = time.time()
    print('Job done in ' + format((t1 - t0) / 60, '.0f') +' min.')

def job_stage1(ifo, start_win, stop_win, jobId):
    """Function called by STAGE1 HTCondor jobs.

    One job analyzes a given number of windows for a given detector.

    Parameters
    ----------
    ifo : str
        Name of the detector.
    start_win : int
        Index of the first window to process.
    stop_win : int
        Index of the last window to process.
    jobId : int
        Index of the job in the dag.
    Notes
    -----
    Windows index refer to a windows list located in dag/BKG.
    """

    t0 = time.time()
    print('Start STAGE1 job for detector ' + ifo + ' and windows ' + str(start_win) + ' to ' + \
          str(stop_win) + '...')

    p = read_params('bkg')
    folder = p['CLUSTERS_DIR'] + '/' + ifo
    os.makedirs(folder, exist_ok=True) 

    # Read windows file (generated by dag_bkg)
    win_file = 'dag/BKG/windows-' + ifo + '.txt'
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
                    save_spectrogram(clustermap, fname)
            print(str(len(clusters)) + ' saved.')
            
        del ftmaps, clusters
        gc.collect()

    t1 = time.time()
    print('Job done in ' + str((t1 - t0) / 60) +' min.')

def job_stage2(ifo1, ifo2, cl_start, cl_stop, lag_start, lag_stop, jobId):
    """Function called by STAGE2 HTCondor jobs.

    Clusters from 'ifo1' are cross-correlated with ft-maps from 'ifo2' to produce coherent triggers.
    One job analyzes a given number of clusters and performs a given number of time-shifts.

    Parameters
    ----------
    ifo1 : str
        Name of detector 1.
    ifo2 : str
        Name of detector 2.
    cl_start : int
        Index of the first cluster to process.
    cl_stop : int
        Index of the last cluster to process.
    lag_start : int
        Index of the first lag to perform.
    lag_stop : int
        Index of the last lag to perform.
    jobId : int
        Index of the job in the dag.

    Notes
    -----
    Windows and clusters index refer to a windows list located in dag/BKG.
    'ifo1' and 'ifo2' are NOT treated symmetrically.
    """

    t0 = time.time()
    print('Beginning stage 2 job for ' + ifo1 + ' windows ' + str(cl_start) + ' to ' + str(cl_stop)\
          + ' and lags ' + str(lag_start) + ' to ' + str(lag_stop) + '...')

    # Read parameters and windows files
    p = read_params('bkg')
    win_file = 'dag/BKG/windows-' + ifo1 + ifo2 + '.txt'
    wins = np.loadtxt(win_file)

    clusters_ifo1 = np.load(p['CLUSTER_LIST'][ifo1])        

    # Loop over ifo1 windows that have clusters
    for i in range(cl_start, cl_stop + 1):

        print('Stage 2 for ' + ifo1 + ' cluster number ' + str(i) + '...\n')

        # Get cluster file and window index        
        cluster_file = clusters_ifo1[i]['file']
        window_index = re.findall('[0-9]{5}', cluster_file)[0]
        print('DEBUG : cluster ' + cluster_file + ' has been matched with window number ' \
+ window_index + '.')
        window_index = int(window_index)
        win1 = wins[window_index]
        # Loop over lags to perform
        for lag in range(lag_start, lag_stop + 1):

            # Get lag window
            lag_index = (window_index + lag + p['START_LAG']) % len(wins)
            
            all_triggers = []
            print('Lag ' + str(lag) + ' for ' + ifo1 + ' window ' + str(window_index) + ' : '\
+ ifo2 + ' window ' + str(lag_index) + '.')
            win2 = wins[lag_index]
            
            ftmaps2 = load_preproc(ifo2, win2[0], win2[1], p, jobId)
        
            ftmap2 = build_supermap(ftmaps2)
            ftmap2.t0 = win1[0]

            # Compute coherence 
            ftmap1 = load_spectrogram(cluster_file)
            if len(ftmap1.frequencies) == 1 or len(ftmap1.times) == 1:
                continue
            triggers = stage2_with_minilags(ftmap1, ftmap2, ifo1, ifo2, p)
            all_triggers = np.append(all_triggers, triggers)
            ftmap1 = None
            del ftmap1
            ftmap2 = None

            # Save triggers
            save_dir = p['TRIGGERS_DIR'] + '/' + ifo1 + ifo2 + '/lag' + str(lag)
            os.makedirs(save_dir, exist_ok=True)
            fname = save_dir + '/trigger_' + str(i)
            saved_triggers = []
            for tr in all_triggers:
                t = tuple(attr for attr in tr.values())
                saved_triggers.append(t)

            data = np.array(saved_triggers, dtype=trigger_type)
            data['start_lag'] = win2[0]
            ftmap_not_saved = np.where(data['ftmap1'] == 'unsaved')
            data[ftmap_not_saved]['ftmap1'] == cluster_file
            np.save(fname, data, allow_pickle=False)

            del ftmap2
            del all_triggers
            gc.collect() # Call garbage collector to free some memory

    t1 = time.time()
    print('Job done in ' + str((t1 - t0) / 60) +' min.')

def job_zerolag(ifo1, ifo2, cl_start, cl_stop, jobId):
    """Function called by STAGE2 HTCondor jobs for zero-lag analysis.

    Clusters from 'ifo1' are cross-correlated with ft-maps from 'ifo2' to produce coherent triggers.

    Parameters
    ----------
    ifo1 : str
        Name of detector 1.
    ifo2 : str
        Name of detector 2.
    cl_start : int
        Index of the first cluster to process.
    cl_stop : int
        Index of the last cluster to process.
    jobId : int
        Index of the job in the dag.

    Notes
    -----
    Windows and clusters index refer to a windows list located in dag/BKG.
    'ifo1' and 'ifo2' are NOT treated symmetrically.
    """

    t0 = time.time()
    print('Begin zero-lag job for ' + ifo1 + ' windows ' + str(cl_start) + ' to ' + str(cl_stop)\
          + '...')

    # Read parameters and windows files
    p = read_params('bkg')
    win_file = 'dag/BKG/windows-' + ifo1 + ifo2 + '.txt'
    wins = np.loadtxt(win_file, ndmin=2)

    clusters_ifo1 = np.load(p['CLUSTER_LIST'][ifo1])        

    # Loop over ifo1 windows that have clusters
        # Get cluster file and window index        
        # Loop over lags to perform

    save_folder = 'zerolag/' + ifo1 + ifo2
    os.makedirs(save_folder, exist_ok=True)
    all_triggers = []
    # Loop over ifo1 windows that have clusters
    for i in range(cl_start, cl_stop + 1):
        
        cluster_file = clusters_ifo1[i]['file']
        window_index = re.findall('[0-9]{5}', cluster_file)[0]
        print('DEBUG : cluster ' + cluster_file + ' has been matched with window number ' \
+ window_index + '.')
        window_index = int(window_index)
        win1 = wins[window_index]


        print('Stage 2 for window ' + str(window_index) + '...')

        # Load ft-map from ifo2
        print('Window ' + str(window_index) + ' : ')
        ftmaps2 = load_preproc(ifo2, win1[0], win1[1], p, jobId)

        ftmap2 = build_supermap(ftmaps2)
        ftmap2.t0 = win1[0]

        ftmap1 = load_spectrogram(cluster_file)
        trigger = stage2_without_minilag(ftmap1, ftmap2, ifo1, ifo2, p)
        all_triggers = np.append(all_triggers, trigger)
        ftmap1 = None
        del ftmap1
        ftmap2 = None
        del ftmap2
        gc.collect() # Call garbage collector to free some memory

        # Save triggers
    fname = save_folder + '/triggers_window' + str(window_index)
    saved_triggers = []
    for tr in all_triggers:
        t = tuple(attr for attr in tr.values())
        saved_triggers.append(t)
            
    data = np.array(saved_triggers, dtype=trigger_type)
    print(len(data))
    print('data type : ' + str(type(data)))
    np.save(fname, data, allow_pickle=False)


    t1 = time.time()
    print('Job done in ' + str((t1 - t0) / 60) +' min.')







