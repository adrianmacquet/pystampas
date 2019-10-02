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

import glob
import hickle
import numpy as np

from pystampas.cluster import Cluster
from pystampas.preproc import preproc_for_one_window, concatenate_ftmaps
from pystampas.loader import load_preproc
from pystampas.stage1 import stage1_for_one_window
from pystampas.stage2 import stage2_with_minilags, stage2_without_minilag
from pystampas.params import read_params
from pystampas.windows import select_windows
from pystampas import injections as inj

trigger_type = np.dtype([('snr', np.float64), ('lambda', np.float64),  ('start', np.float64), \
                         ('stop', np.float64),  ('fmin', np.float64),  ('fmax', np.float64), \
                         ('ra', np.float64), ('dec', np.float64), ('det1', 'U2'), \
                         ('det2', 'U2'), ('realwin', np.int64), ('fakewin', np.int32)])

def job_preproc(det, wstart, wstop):
    """Preproc job.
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

    print('Starting PREPROC job for detector ' + det + ' and windows ' + str(wstart) + ' to ' + str(wstop) + '...')

    # Read and set parameters
    cfg, analysis, p = read_params('preproc')
    p['RUN'] = analysis['RUN']

    # Read windows file
    win_file = 'dag/PREPROC/windows-' + det + '.txt'
    wins = np.loadtxt(win_file)

    # Loop over windows to analyze and call main preproc function
    for start, stop in zip(wins[wstart:wstop + 1 , 0], wins[wstart:wstop + 1 , 1]):
        preproc_for_one_window(det, start, stop, p)

    print('Job done.')

def job_inj(det1, det2, wvf, alpha, istart):
    """Injection job.
    One injection job consists in performing several injections for a given waveform and amplitude
    factor.

    Parameters
    ----------
    wvf : 'str'
        waveform
    alpha : 'float'
        amplitude factor
    istart : 'int'
        index of first injection to perform in the injections list
    """

    print('Starting INJ job for waveform ' + wvf + ' and alpha = ' + str(alpha) + '...')

    # Read parameters
    cfg, analysis, p, p_inj = read_params('injections', waveform=wvf)

    # Read injection times file
    inj_times_file = 'dag/INJ/injection_times.txt'
    times = np.loadtxt(inj_times_file)

    # Read windows file
    win_file = 'dag/INJ/windows-' + det1 + det2 + '.txt'
    wins = np.loadtxt(win_file)

    p['INJ']['WVF'] = wvf
    p['INJ']['ALPHA'] = alpha

    # Loop over injections to perform
    for i_inj in range(istart, min(istart + p['JOB_SIZE'], p['INJ']['N_INJ'])):
        print('Performing injection number ' + str(i_inj) + ' for waveform ' + wvf + ' and alpha = ' + str(alpha) + '...')

        start = times[i_inj]
        p['INJ']['START'] = start

        # Generate injection parameters (position and polarization)
        inj_params = inj.generate_injection_parameters(p)

        # Select window(s) that overlap the injection
        i_good_wins = select_windows(wins, start, start + p_inj['DURATION'])
        good_wins = wins[i_good_wins]

        if len(good_wins) == 0:
            print('Warning : no window has been found for an injection at time ' + str(start) + '.')

        triggers = []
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
            ft_maps1 = preproc_for_one_window(det1, start, stop, p, inj_params=inj_params)

            inj_params['START'] += offset
            ft_maps2 = preproc_for_one_window(det2, start + offset, stop + offset, p, inj_params=inj_params)

            # Set fake GPS time
            for ft_map in ft_maps2:
                ft_map.t0 = start
            inj_params['START'] -= offset

            # STAGE 1
            clusters1 = stage1_for_one_window(ft_maps1, det1, start, stop, p)
            clusters2 = stage1_for_one_window(ft_maps2, det2, start, stop, p)

            # STAGE 2
            if len(clusters1) > 0:
                ftmap2 = concatenate_ftmaps(ft_maps2)
                for cl in clusters1:
                    triggers1 = stage2_without_minilag(ftmap2, cl, det1, det2, p)
                    triggers = np.append(triggers, triggers1)
            if len(clusters2) > 0:
                ftmap1 = concatenate_ftmaps(ft_maps1)
                for cl in clusters1:
                    triggers2 = stage2_without_minilag(ftmap1, cl, det1, det2, p)
                    triggers = np.append(triggers, triggers2)

        # Save triggers and injection parameters
        if p['SAVE_TRIGGER'] == True:
            folder = 'inj/raw/' + p['INJ']['WVF'] + '/' + str(p['INJ']['ALPHA'])
            os.makedirs(folder, exist_ok=True)
            fname_trig = folder + '/triggers_' + str(i_inj) + '.txt'
            fname_inj = folder + '/inj_' + str(i_inj) + '.txt'
            stop = inj_params['START'] + p_inj['DURATION']
            injection = np.array([inj_params['ALPHA'], inj_params['START'], stop, p_inj['FMIN'], p_inj['FMAX'], inj_params['RA'], inj_params['DEC'], inj_params['IOTA'], inj_params['PSI']])

            np.savetxt(fname_inj, injection)

            snrs = list(t.snr for t in triggers)
            lambdas = list(t.Lambda for t in triggers)
            starts = list(t.start for t in triggers)
            stops = list(t.stop for t in triggers)
            fmin = list(t.fmin for t in triggers)
            fmax = list(t.fmax for t in triggers)
            ras = list(t.ra for t in triggers)
            decs = list(t.dec for t in triggers)
            ifo1 = list(t.det1 for t in triggers)
            ifo2 = list(t.det2 for t in triggers)
            ilag = list('INJ' for t in triggers)
            ids = list(i_inj for t in triggers)


            data = np.array([snrs, lambdas, starts, stops, fmin, fmax, ras, decs, ifo1, ifo2, ilag, ids])
            data = np.transpose(data)
            np.savetxt(fname_trig, data, fmt='%s')

    print('Job done.')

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

    print('Starting STAGE1 job for detector ' + det + ' and windows ' + str(start_win) + ' to ' + str(stop_win) + '...')


    folder = 'stage1/raw/' + det
    os.makedirs(folder, exist_ok=True) # Just a backstop

    # Read parameters
    cfg, analysis, p = read_params('stage1')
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
        ftmaps = load_preproc(det, current_win[0], current_win[1], p)
        clusters = stage1_for_one_window(ftmaps, det, current_win[0], current_win[1], p)

        if len(clusters) > 0 and p['SAVE_CLUSTER'] == True:
            win_folder = folder + '/' + format(i, '05')
            os.makedirs(win_folder, exist_ok=True)
            for j, cl in enumerate(clusters):
                fname = win_folder + '/cluster_' + str(i) + '_' + str(j) + '.h5'
                cl.save(fname)

    print('Job done.')

#@profile
def job_stage2(det1, det2, cl_start, cl_stop, lag_start, lag_stop, jobId):
    """
    STAGE 2 job.
    One job consists in building coherent triggers by matching a given number of clusters from
    det2 with a given number of triggers from det1.
    Parameters
    """

    # -- INPUTS -- #
    print('Beginning stage 2 job for ' + det1 + ' windows ' + str(cl_start) + ' to ' + str(cl_stop) + ' and lags ' + str(lag_start) + ' to ' + str(lag_stop) + '...')
    cfg, analysis, p = read_params('stage2')

    win_file = 'dag/BKG/windows-' + det1 + det2 + '.txt'
    win_file1 = 'dag/BKG/goodwindows_' + det1 + '.txt'
    try:
        wins = np.loadtxt(win_file)
        iwins_det1 = np.loadtxt(win_file1, dtype=np.int64)
    except OSError:
        print('Failed to read windows files... Aborting')
        sys.exit(1)


    all_triggers = []

    # Loop over det1 windows that have clusters
    for i in range(cl_start, cl_stop + 1):
        i_win = iwins_det1[i]
        print('Stage 2 for window ' + str(i_win) + '...')
        win1 = wins[i_win]
        folder = 'stage1/raw/' + det2 + '/' + format(i_win, '05')
        cl_files = glob.glob(folder + '/cluster*')

        # Loop over lags to perform
        for lag in range(lag_start, lag_stop + 1):
            
            # Load ft-map from det2
            i_lag = (i_win + lag + p['START_LAG']) % len(wins)
            print('Lag' + str(lag) + 'for ' + det1 + ' window ' + str(i_win) + ' : ' + det2 + ' window ' + str(i_lag) + '.')
            win2 = wins[i_lag]
            ftmaps2 = load_preproc(det2, win2[0], win2[1], p)
            ftmap2 = concatenate_ftmaps(ftmaps2)
            ftmaps2 = None
            ftmap2.t0 = win1[0]

            # Compute coherence for all clusters in win1 (most of the time only one cluster)
            for f in cl_files:
                ftmap1 = Cluster.load(f)
                triggers = stage2_with_minilags(ftmap1, ftmap2, det1, det2, p)
                for tr in triggers:
                    tr.realwin = i_win
                    tr.lagwin = i_lag
                all_triggers = np.append(all_triggers, triggers)
                del ftmap1 
            del ftmap2
            gc.collect()

    # -- OUTPUTS -- #

    if p['SAVE_TRIGGER_PIXELS'] == True:
        folder = 'stage2/' + det1 + det2 +'/triggers/job_' + str(jobId)
        os.makedirs(folder, exist_ok=True)
        for i, tr in enumerate(all_triggers):
            fname = folder +'/trigger_' + format(i, '05') + '.h5'
            hickle.dump(tr, fname, mode='w')

    # Save triggers properties in npy file
    if p['SAVE_TRIGGER_PROPERTIES'] == True:
        fname = 'stage2/' + det1 + det2 + '/summary/triggers_job_' + str(jobId)

        saved_triggers = []
        for tr in all_triggers:
            t = (tr.snr, tr.Lambda, tr.start, tr.stop, tr.fmin, tr.fmax, tr.ra, tr.dec, tr.det1, tr.det2, tr.realwin, tr.lagwin)
            saved_triggers.append(t)
        data = np.array(saved_triggers, dtype=trigger_type)
        np.save(fname, data)


    print('Job done.')

#job_stage2('H1', 'L1', 0, 0, 1, 2, 1)

def job_stage2_old(det1, det2, s1, e1, s2, e2, jobId):
    """
    STAGE 2 job.
    One job consists in building coherent triggers by matching a given number of clusters from
    det2 with a given number of triggers from det1.
    Parameters
    ----------
    det1 : 'str'
        detector 1 (where ft-maps come from)
    det2 : 'str'
        detector 2 (where clusters come from)
    s1 : 'int'
        index of first window to process for det1
    e1 : 'int'
        index of last window to process for det1
    s2 : 'int'
        index of first window to process for det2
    e2 : 'int'
        index of last window to process for det2
    JobId : 'int'
        index of the job (used for output numerotation)
    """

    print('Starting STAGE2 job for detector pair ' + det1 + det2 + ' and windows respectively from '\
          + str(s1) + ' to ' + str(e1) + ' and ' + str(s2) + ' to ' + str(e2) + '...')

    # -- INPUTS -- #

    cfg, analysis, p = read_params('stage2')

    win_file = 'dag/BKG/windows-' + det1 + det2 + '.txt'
    win_file2 = 'dag/BKG/goodwindows_' + det2 + '.txt'
    try:
        wins = np.loadtxt(win_file)
        iwins_det2 = np.loadtxt(win_file2, dtype=np.int64)
    except OSError:
        print('Failed to read windows files... Aborting')
        sys.exit(1)

    wins_det2 = wins[iwins_det2]

    triggers = []

    # Loop over det1 windows
    for i in range(s1, e1 + 1):
        win1 = wins[i]
        ftmaps1 = load_preproc(det1, win1[0], win1[1], p)
        ftmap1 = concatenate_ftmaps(ftmaps1)

        for j in range(s2, e2 + 1):
            win2 = wins_det2[j]
            iwin2 = iwins_det2[j]
            ftmap1.t0 = win2[0]     # Set fake GPS time
            if win2[0] == win1[0]:  # Exclude zero-lag
                continue
            # Load clusters for this window
            folder = 'stage1/raw/' + det2 + '/' + format(iwin2, '05')
            files = glob.glob(folder + '/cluster*')
            print('cluster files :')
            print(files)
            if len(files) == 0:
                print('Warning : window ' + str(iwin2) + ' for ' + det2 + 'does not contain any cluster.')
            for f in files:
                ftmap2 = Cluster.load(f)
                trigger = stage2_for_one_window(ftmap1, ftmap2, det1, det2, p)
                trigger.realwin = iwin2
                trigger.fakewin = i
                triggers = np.append(triggers, trigger)

    # -- OUTPUTS -- #

    if p['SAVE_TRIGGER_PIXELS'] == True:
        folder = 'stage2/' + det1 + det2 +'/triggers/job_' + str(jobId)
        os.makedirs(folder, exist_ok=True)
        for i, tr in enumerate(triggers):
            fname = folder +'/trigger_' + format(i, '05') + '.h5'
            hickle.dump(tr, fname, mode='w')

    # Save triggers properties in npy file

    if p['SAVE_TRIGGER_PROPERTIES'] == True:
        fname = 'stage2/' + det1 + det2 + '/summary/triggers_job_' + str(jobId)

        all_triggers = []
        for tr in triggers:
            t = (tr.snr, tr.Lambda, tr.start, tr.stop, tr.fmin, tr.fmax, tr.ra, tr.dec, tr.det1, tr.det2, tr.realwin, tr.fakewin)
            all_triggers.append(t)
        data = np.array(all_triggers, dtype=trigger_type)
        np.save(fname, data)
#        snrs = list(t.snr for t in triggers)
#        lambdas = list(t.Lambda for t in triggers)
#        starts = list(t.start for t in triggers)
#        stops = list(t.stop for t in triggers)
#        fmins = list(t.fmin for t in triggers)
#        fmaxs = list(t.fmax for t in triggers)
#        ras = list(t.ra for t in triggers)
#        decs = list(t.dec for t in triggers)
#        d1 = list(t.det1 for t in triggers)
#        d2 = list(t.det2 for t in triggers)
#        data = np.array([snrs, lambdas, starts, stops, fmins, fmaxs, ras, decs, d1, d2])
#        data = np.transpose(data)
#        np.save(fname, data)

    print('Job done.')









