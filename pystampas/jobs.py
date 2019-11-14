#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 17 16:13:56 2019

@author: amacquet

Functions called by condor jobs.
"""
import os
import sys
import gc
import time

import glob
import numpy as np

from pystampas.cluster import Cluster
from pystampas.preproc import preproc_for_one_window, concatenate_ftmaps, notch_frequency_segment, crop_frequencies_multi
from pystampas.loader import load_preproc
from pystampas.stage1 import stage1_for_one_window
from pystampas.stage2 import stage2_with_minilags, stage2_without_minilag
from pystampas.params import read_params, read_inj_params
from pystampas.windows import select_windows
from pystampas import injections as inj

trigger_type = np.dtype([('p_lambda', np.float64), ('snr', np.float64), ('snr1', np.float64),\
                         ('snr2', np.float64), ('start', np.float64), ('stop', np.float64),\
                         ('fmin', np.float64),  ('fmax', np.float64), ('ra', np.float64),\
                         ('dec', np.float64), ('det1', 'U2'), ('det2', 'U2')])

def job_preproc(det, wstart, wstop):
    """PREPROC job.
    One preproc job consists in computing and saving a given number of ft-maps from a given detector.
    Parameters
    ----------
    det : `str`
        detector
    wstart : `int`
        index of the first window to process
    wstop : 'int'
        index of the last window to process (+1)
    """
    t0 = time.time()
    print('Starting PREPROC job for detector ' + det + ' and windows ' + str(wstart) + ' to ' + \
          str(wstop) + '...')

    # Read and set parameters
    p = read_params('preproc')

    # Read windows file
    win_file = 'dag/PREPROC/windows-' + det + '.txt'
    wins = np.loadtxt(win_file)

    # Loop over windows to analyze and call main preproc function
    for start, stop in zip(wins[wstart:wstop + 1 , 0], wins[wstart:wstop + 1 , 1]):
        preproc_for_one_window(det, start, stop, p)

    t1 = time.time()
    print('Job done in ' + str((t1 - t0) / 60) +' min.')

def job_inj(det1, det2, wvf, alpha, istart):
    """Injection job.
    One injection job consists in performing several injections for a given waveform, amplitude
    factor and ifo pair.

    Parameters
    ----------
    det 1 : 'str'
        detector 1
    det 2 : 'str'
        detector 2
    wvf : 'str'
        waveform
    alpha : 'float'
        amplitude factor
    istart : 'int'
        index of first injection to perform in the injections list
    """

    t0 = time.time()
    print('Starting INJ job for waveform ' + wvf + ' and alpha = ' + str(alpha) + '...')

    # Read parameters, times, windows...
    p = read_params('inj')
    p_inj = read_inj_params(wvf)
    inj_times_file = 'dag/INJ/injection_times.txt'
    times = np.loadtxt(inj_times_file)

    win_file = 'dag/INJ/windows-' + det1 + det2 + '.txt'
    wins = np.loadtxt(win_file)

    p['INJ']['WVF'] = wvf
    p['INJ']['ALPHA'] = alpha

    # Loop over injections to perform
    for i_inj in range(istart, min(istart + p['JOB_SIZE'], p['INJ']['N_INJ'])):
        print('Performing injection number ' + str(i_inj) + ' ...')

        start = times[i_inj]
        p['INJ']['START'] = start

        # Generate injection parameters (position and polarization)
        inj_params = inj.generate_injection_parameters(p)

        # Select window(s) that overlap the injection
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

            # Manage offset
            if p['DO_OFFSET'] == True:
                lag_win = wins[(i + 1) % len(wins)]
                offset = lag_win[0] - start
            else:
                offset = 0.0

            # PREPROC
            ftmaps1 = preproc_for_one_window(det1, start, stop, p, inj_params=inj_params)
            #ftmaps1[4].write('/home/adrian.macquet/public_html/ftmap.h5', path='ABSOLUTE')
            inj_params['START'] += offset
            ftmaps2 = preproc_for_one_window(det2, start + offset, stop + offset, p, \
                                              inj_params=inj_params)

            # Set fake GPS time
            for ft_map in ftmaps2:
                ft_map.t0 = start
            inj_params['START'] -= offset

            # Do frequency notch
            if p['DO_FREQUENCY_NOTCH'] == True:
                f1 = p['FREQ_NOTCH_FILES'][det1]
                f2 = p['FREQ_NOTCH_FILES'][det2]
                print('notch')
                freqs1 = np.loadtxt(f1)
                freqs2 = np.loadtxt(f2)
                for seg1 in freqs1:
                    for ftmap1 in ftmaps1:
                        notch_frequency_segment(ftmap1, seg1)
                for seg2 in freqs2:
                    for ftmap2 in ftmaps2:
                        notch_frequency_segment(ftmap2, seg2)
            # STAGE 1
            clusters1 = stage1_for_one_window(ftmaps1, det1, start, stop, p)
            #print(clusters1[0].fmin, clusters1[0].duration)
            clusters2 = stage1_for_one_window(ftmaps2, det2, start, stop, p)

            # STAGE 2 (for both order in ifo pair)
            if len(clusters1) > 0:
                supermap = concatenate_ftmaps(ftmaps2)
                for cl in clusters1:
                    clustermap = cl.reconstruct_ftmap()
                    trigger1 = stage2_without_minilag(clustermap, supermap, det1, det2, p)
                    triggers = np.append(triggers, trigger1)
                del clustermap
                del supermap
                gc.collect()

            if len(clusters2) > 0:
                supermap = concatenate_ftmaps(ftmaps1)
                for cl in clusters2:
                    clustermap = cl.reconstruct_ftmap()
                    trigger2 = stage2_without_minilag(clustermap, supermap, det2, det1, p)
                    triggers = np.append(triggers, trigger2)
                del clustermap
                del supermap
            del ftmaps1, ftmaps2, clusters1, clusters2
            gc.collect()

        # Save triggers and injection parameters
        if p['SAVE_TRIGGER'] == True:
            folder = 'inj/raw/' + p['INJ']['WVF'] + '/' + str(p['INJ']['ALPHA'])
            os.makedirs(folder, exist_ok=True)
            fname_trig = folder + '/triggers_' + str(i_inj)
            fname_inj = folder + '/inj_' + str(i_inj)
            stop = inj_params['START'] + p_inj['DURATION']
            injection = np.array([inj_params['ALPHA'], inj_params['START'], stop, p_inj['FMIN'], \
                                  p_inj['FMAX'], inj_params['RA'], inj_params['DEC'], \
                                  inj_params['IOTA'], inj_params['PSI']])

            np.save(fname_inj, injection)

            saved_triggers = []
            for tr in triggers:
                t = tuple(attr for attr in tr.values())
                saved_triggers.append(t)
            data = np.array(saved_triggers, dtype=trigger_type)
            np.save(fname_trig, data)

    t1 = time.time()
    print('Job done in ' + str((t1 - t0) / 60) +' min.')

def job_stage1(det, start_win, stop_win, jobId):
    """STAGE 1 job.
    One job consists in running the chosen clustering algorithm over a given number of windows.
    Parameters
    ----------
    det : `str`
        detector
    start_win : `int`
        index of the first window to process
    stop_win : 'int'
        index of the last window to process (+1)

    Windows indexes work with a windows file generated previously.
    """

    t0 = time.time()
    print('Starting STAGE1 job for detector ' + det + ' and windows ' + str(start_win) + ' to ' + \
          str(stop_win) + '...')


    folder = 'stage1/raw/' + det
    os.makedirs(folder, exist_ok=True) # Just a backstop

    # Read parameters
    p = read_params('bkg')
    # Read windows file (generated by dag_bkg)
    win_file = 'dag/BKG/windows-' + det + '.txt'
    try:
        wins = np.loadtxt(win_file)
    except OSError:
        print('Failed to read windows file (' + win_file + ')... Aborting')
        sys.exit(1)

    # Loop over windows to analyze
    for i in range(start_win, stop_win + 1):
        current_win = wins[i]
        ftmaps = load_preproc(det, current_win[0], current_win[1], p, jobId)
        clusters = stage1_for_one_window(ftmaps, det, current_win[0], current_win[1], p)

        # Save clusters
        # Main characteristics in a .npy file
        if len(clusters) > 0 and p['SAVE_CLUSTER'] == True:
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
            print("clusters saved")

            # Seeds in a hdf5 file
            for j, cl in enumerate(clusters):
                fname = win_folder + '/cluster_' + str(i) + '_' + str(j) + '.h5'
                if not os.path.exists(fname):
                    cl.save(fname)
        del ftmaps, clusters
        gc.collect()

    t1 = time.time()
    print('Job done in ' + str((t1 - t0) / 60) +' min.')

#@profile
def job_stage2(det1, det2, cl_start, cl_stop, lag_start, lag_stop, jobId):
    """
    STAGE 2 job.
    One job consists in building coherent triggers by matching a given number of clusters from
    det1 with a given number of ftmaps from det2.
    Parameters
    ----------
    det1 : 'str'
        Detector 1 name - From which clusters are taken
    det2 : 'str'
        Detector 2 name - From which ft-maps are taken
    cl_start, cl_stop : 'int'
        indexes of the first and last windows from det1
    lag_start, lag_stop : 'int'
        indexes of the first and last windows from det2
    """

    t0 = time.time()
    print('Beginning stage 2 job for ' + det1 + ' windows ' + str(cl_start) + ' to ' + str(cl_stop)\
          + ' and lags ' + str(lag_start) + ' to ' + str(lag_stop) + '...')
    p = read_params('bkg')

    win_file = 'dag/BKG/windows-' + det1 + det2 + '.txt'
    win_file1 = 'dag/BKG/goodwindows_' + det1 + '.txt'
    try:
        wins = np.loadtxt(win_file)
        iwins_det1 = np.loadtxt(win_file1, dtype=np.int64)
    except OSError:
        print('Failed to read windows files... Aborting')
        sys.exit(1)


    # Loop over det1 windows that have clusters
    for i in range(cl_start, cl_stop + 1):
        i_win = iwins_det1[i]

        print('Stage 2 for window ' + str(i_win) + '...')
        win1 = wins[i_win]
        folder = 'stage1/raw/' + det1 + '/' + format(i_win, '05')
        cl_files = glob.glob(folder + '/cluster*')

        save_folder = 'stage2/' + det1 + det2 + '/summary/' + str(i_win)
        os.makedirs(save_folder, exist_ok=True)
        # Loop over lags to perform
        for lag in range(lag_start, lag_stop + 1):

            all_triggers = []
            # Load ft-map from det2
            i_lag = (i_win + lag + p['START_LAG']) % len(wins)
            print('Lag ' + str(lag) + ' for ' + det1 + ' window ' + str(i_win) + ' : ' + det2 + \
                  ' window ' + str(i_lag) + '.')
            win2 = wins[i_lag]
            ftmaps2 = load_preproc(det2, win2[0], win2[1], p, jobId)
            ftmap2 = concatenate_ftmaps(ftmaps2)
            ftmap2.t0 = win1[0]

            # Compute coherence for all clusters in win1 (most of the time only one cluster)
            for f in cl_files:
                cluster = Cluster.load(f)
                ftmap1 = cluster.reconstruct_ftmap()
                crop_ftmaps2 = crop_frequencies_multi(ftmaps2, cluster.fmin, cluster.fmax)
                ftmap2 = concatenate_ftmaps(crop_ftmaps2)
                triggers = stage2_with_minilags(ftmap1, ftmap2, det1, det2, p)
                #for tr in triggers:
                    #tr.realwin = i_win
                    #tr.lagwin = i_lag
                all_triggers = np.append(all_triggers, triggers)
                ftmap1 = None
                del ftmap1
            ftmap2 = None

            # Save triggers
            fname = save_folder + '/triggers_lag' + str(lag)
            saved_triggers = []
            for tr in all_triggers:
                t = tuple(attr for attr in tr.values())
                saved_triggers.append(t)
            #print(saved_triggers)
            data = np.array(saved_triggers, dtype=trigger_type)
            np.save(fname, data)

            del ftmap2
            del all_triggers
            gc.collect()



    t1 = time.time()
    print('Job done in ' + str((t1 - t0) / 60) +' min.')


def job_psd(det, start_win, stop_win):

    t0 = time.time()
    print('Starting PSD job for detector ' + det + ' and windows ' + str(start_win) + ' to ' + \
          str(stop_win) + '...')


    folder = 'psd/' + det

    # Read parameters
    p = read_params('preproc')
    # Read windows file (generated by dag_bkg)
    win_file = 'dag/PSD/windows-' + det + '.txt'
    try:
        wins = np.loadtxt(win_file)
    except OSError:
        print('Failed to read windows file (' + win_file + ')... Aborting')
        sys.exit(1)

    # Loop over windows to analyze
    for i in range(start_win, stop_win + 1):
        current_win = wins[i]
        ftmaps = load_preproc(det, current_win[0], current_win[1], p, jobId)

        for ftmap in ftmaps:
            dt = ftmap.dt.value * 2
            df = ftmap.df.value
            freqs = ftmap.frequencies.value
            psd = np.mean(ftmap.abs().value, axis=0)
            path = folder + '/RES-' + str(dt) + 's-' + str(df) + 'Hz'
            os.makedirs(path, exist_ok=True)
            fname = path + '/psd_' + format(i, '05')
            data = np.column_stack((freqs, psd))
            np.save(fname, data)

        del ftmaps
        gc.collect()

    t1 = time.time()
    print('Job done in ' + str((t1 - t0) / 60) +' min.')







