#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Functions related to stage2 (Cross-correlation step).
"""

import os
import sys
import re
import gc
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat

import numpy as np
import pandas as pd

from pystampas.detectors import Detector
from pystampas.params import read_params
from pystampas.windows import compute_total_time
from pystampas.preproc import load_preproc
from pystampas.ftmap import FTmap
from pystampas.trigger import Trigger
# Comment ok

def dag_stage2(ifos):

    print('Set-up STAGE2 dag for ' + ' '.join(ifos) + '...\n')
    
    n_ifos = len(ifos)

    # Read parameters
    p = read_params('bkg')

    # Create subdirectories
    os.makedirs(p['TRIGGERS_DIR'], exist_ok=True)
    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + p['PROJECT_NAME']
    os.makedirs(scratchPath, exist_ok=True)
    os.makedirs(scratchPath + '/logs/stage2', exist_ok=True)

    # Read windows file 
    win_file = p['WINDOWS_FILE']
    print('Read windows file ' + win_file + '...\n')
    try:
        wins = np.loadtxt(win_file)
    except OSError:
        print('Error : cannot read windows file. Check stage1 results.')
        sys.exit(1)

    N_win_tot = len(wins)
    if p['N_LAG'] + n_ifos > N_win_tot:
        print('Not enough windows to make all the lags. Maximum number of lags is '\
              + str(N_win_tot) + '.')
        sys.exit(1)

    dag_file = 'dag/BKG/pystampas_stage2' + ''.join(ifos) + '.dag'
    with open(dag_file,'w') as f:
        # Loop over reference ifo (from which clusters are extracted)
        for i in range(n_ifos):
            ifo_ref = ifos[i]
            other_ifos = ifos[:i] + ifos[i+1:]
            other_ifos.insert(0, ifo_ref)
            clusters = np.load(p['CLUSTER_LIST'][ifo_ref])    
    
            # Create and write the dag file : 1 job = N1 clusters * N2 big lags
            print('Write dag file...')
            jobId = 1
                            
            cl_start = 0
            cl_stop = -1
            while cl_stop < len(clusters) -1:
                cl_stop = min(cl_stop + p['N_CLUSTER_JOB'], len(clusters) -1)
    
                lag_start = 0
                lag_stop = -1
    
                while lag_stop < p['N_LAG'] -1:
                    lag_stop = min(lag_stop + p['N_LAG_JOB'], p['N_LAG'] - 1)
                    f.write('JOB '+ str(jobId) + ' dag/pystampas_stage2.sub \n')
                    f.write('RETRY ' + str(jobId) + ' 1 \n')
                    f.write('VARS '+ str(jobId) + ' ')
                    f.write('CMD=\"--job_stage2\" ')
                    f.write('ifos=\"' + ' '.join(other_ifos) + '\" ')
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
    bkg_lifetime = real_lifetime * p['N_LAG']

    with open('dag/BKG/lifetime_' + ''.join(ifos) + '.txt', 'w') as f:
        f.write(str(real_lifetime) + '\n')
        f.write(str(bkg_lifetime))

    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' job(s).\n')
    print(str(n_minilag * p['N_LAG']) + ' time-slides will be performed.')
    print('Background lifetime : ' + format(bkg_lifetime /(86400*365.25), '.2f') + ' years.')
    print('To run the dag : condor_submit_dag ' + dag_file + '.\n')


def job_stage2(ifos, cl_start, cl_stop, lag_start, lag_stop, jobId):

    # SET-UP JOB
    
    all_triggers = []
    
    # Read parameters and windows files
    p = read_params('bkg')
    win_file = p['WINDOWS_FILE']
    wins = np.loadtxt(win_file)

    clusters_ifo0 = np.load(p['CLUSTER_LIST'][ifos[0]])        
    
    # Loop over ifo 0 clusters
    for i in range(cl_start, cl_stop + 1):

        print('Stage 2 for ' + ifos[0] + ' cluster number ' + str(i) + '...\n')

        # Get cluster file and window index        
        cluster_file = clusters_ifo0[i]['file']
        window_index = re.findall('[0-9]{5}', cluster_file)[0]
        
        print('DEBUG : cluster ' + cluster_file + ' has been matched with window number ' \
+ window_index + '.')
        
        window_index = int(window_index)
        win0 = wins[window_index] # Get t_start and t_end of the corresponding window
        
        # Get cluster ft-map from ifo 0
        ftmap0 = FTmap.load(cluster_file)

        # Loop over lags to perform
        for lag in range(lag_start, lag_stop + 1):

            # Get and prepare ftmaps from other detectors
            ftmaps = np.zeros(len(ifos), dtype=FTmap)
            ftmaps[0] = ftmap0

            print('Time-shift report : ')
            print(ifos[0] + ' window ' + str(window_index) + ' matched with')
            
            lag_indexes = [0]
                    
            for i, ifo in enumerate(ifos[1:]):
                lag_index = (window_index + lag + p['START_LAG'] + i) % len(wins)
                lag_indexes.append(lag_index)
                lag_window = wins[lag_index]
                print(ifo + ' window ' + str(lag_index))
                
                maps = load_preproc(ifo, lag_window[0], lag_window[1], p, jobId)
                ftmaps[i+1] = FTmap.concatenate(maps)
                ftmaps[i+1].t0 = win0[0]
                ftmaps[i+1] = ftmaps[i+1].crop_frequencies(ftmap0.yspan[0], ftmap0.yspan[1])
                ftmaps[i+1] = ftmaps[i+1].crop(ftmap0.xspan[0], ftmap0.xspan[1])

            # Call main function
            triggers = stage2_for_one_cluster(ftmaps, ifos, p, lag_indexes)
                        
            for trigger in triggers:
                trigger.lags = lag_indexes
                trigger.original_cluster = cluster_file
                trigger_characs = vars(trigger)
            
            all_triggers.append(trigger_characs)
    
            # Free memory
            triggers = None
            del triggers

            ftmaps = None
            del ftmaps
            gc.collect() 

    # Save triggers
    save_dir = p['TRIGGERS_DIR'] 
    os.makedirs(save_dir, exist_ok=True)
    
    filename = save_dir + '/triggers_job' + str(jobId) + '.pickle'

    dataframe = pd.DataFrame(all_triggers)
    dataframe.to_pickle(filename)

    print('Job done. Triggers saved in ' + filename + '.')


def stage2_for_one_cluster(ftmaps, ifos, p):
    """Run stage 2 (coherent analysis) for one cluster and and do minilags.
    
    Cluster's pixels are cross-correlated with counterparts in the other detector to produce a
    coherent statistic p_lambda.
    
    Minilags consist in shifting the time axis of the second ftmap to simulate more background.
    
    Parameters
    ----------
    ftmap1 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 1 which contains the cluster
    ftmap2 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 2
    ifo1 : str
        Name of detector 1
    ifo2 : str
        Name of detector 2
    p : dict
        Parameters dictionary

    Return
    ------
    trigger : [dict]
        List of dictionnaries containing triggers characteristics.

    Notes
    -----
    Mini-lags are performed by shifting 'ftmap2' circularly over its time axis.
    """

    print('Run stage 2 with minilags...')

    if p.get('DO_MINILAGS', False) == True:
        # Prepare minilags
        # 1 minilag consists in shifting the time axis of the second ft-map by a small amount of time.
    
        n_pix = int(p['MINILAG_DT'] / ftmaps[0].dt.value)    # Number of pixels to shift for one minilag
        n_minilags = int(p['MAP_DUR'] / p['MINILAG_DT'])
        triggers = [Trigger]*n_minilags
    
        pix_shift = np.arange(0, n_minilags, 1) *  n_pix
        # 'pix_shift' is the number of pixels by which the time axis is shifted for each mini-lag
        # e.g : 512s map / 16 s minilag / 0.25s delta t
        # -> lag = 64 pixels, n_minilags = 32, shift = [0, 64, 128, ..., (64*31)]
    
        # Use parallel processing to perform mini-lags more efficiently
        with ProcessPoolExecutor() as executor:
            if p['SEARCH'] == 'allsky':
                n_sky_positions = p['N_SKY_POSITION']

                trigger = executor.map(Trigger.build_allsky, repeat(ftmaps), repeat(ifos), repeat(n_sky_positions), pix_shift)
    
            elif p['SEARCH'] == 'targeted':
                ra = p['RA']
                dec = p['DEC']
                if p.get('APPLY_POLARIZED_FILTER', False) == False:
                    trigger = executor.map(Trigger.build_targeted, repeat(ftmaps), repeat(ifos), repeat(ra), repeat(dec), pix_shift)

                else
                    iota = p['IOTA']
                    psi = p['PSI']
                    trigger = executor.map(Trigger.build_targeted_polarized, repeat(ftmaps), repeat(ifos), repeat(ra), repeat(dec), repeat(iota), repeat(psi), pix_shift)

    
        for i, tr in enumerate(trigger):
            triggers[i] = tr

    else:
        trigger = Trigger.build_allsky(ftmaps, ifos, n_sky_positions)
        triggers = [trigger]
            
            
            
    return triggers

def stage2_without_minilag(ftmap1, ftmap2, ifo1, ifo2, p):
    """Run stage 2 (coherent analysis) for one cluster.
    
    Same function than 'stage2_with_minilags' but returns only one trigger.
    
    Parameters
    ----------
    ftmap1 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 1 which contains the cluster
    ftmap2 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 2
    ifo1 : str
        Name of detector 1
    ifo2 : str
        Name of detector 2
    p : dict
        Parameters dictionary

    Return
    ------
    trigger : dict
        Dictionnary containing trigger characteristics.
    """

    print('Run stage 2...')

    # Create Detector objects
    det1 = Detector(ifo1)
    det2 = Detector(ifo2)

    # Cut ft-map from det2 to the cluster dimensions

    fmin = ftmap1.yspan[0]
    fmax = ftmap1.yspan[1]
    t_start = ftmap1.xspan[0]
    t_end = ftmap1.xspan[1]
    
    ftmap2_cut = ftmap2.crop_frequencies(fmin, fmax)
    ftmap2_cut = ftmap2_cut.crop(t_start, t_end)
    
    
    if len(ftmap2_cut.frequencies) == len(ftmap1.frequencies) - 1:
        nf = len(ftmap2_cut.frequencies)
        ftmap2_cut = ftmap2_cut.insert(nf, 0, axis=1)
        
    if len(ftmap2_cut.times) == len(ftmap1.times) - 1:
        nt = len(ftmap2_cut.times)
        ftmap2_cut = ftmap2_cut.insert(nt, 0, axis=0)
   
    # Compute coherence
    trigger = build_coherent_trigger(ftmap1, ftmap2_cut, det1, det2, p)

    print('Stage 2 done. Coherent trigger has statistic ' + format(trigger['p_lambda'], '.2f') + '.')

    return trigger

def build_coherent_trigger(ftmap1, ft_map2, det1, det2, p, shift=0):
    """Build a coherent trigger from single-detector pixels.

    Compute the pixels' coherent SNR and global detection statistics using a filter
    function 'Q' that takes accounts of antenna patterns, time delay between detectors and
    (optionally) polarization state of the source.
    Two types of search are implemented : 
        all-sky : loop over phase factors (sky positions) to maximize SNR_gamma.
        targeted : fix the values of the filter so they  correspond to a given source. It is also 
        possible to fix the polarization state of the source.

    Parameters
    ----------
    ftmap1 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 1 which contains the cluster
    ft_map2 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 2 - cropped to the frequency range of 'ftmap1'
    det1 : pystampas.detectors.Detector
        Detector 1
    det2 : pystampas.detectors.Detector
        Detector 2
    p : dict
        Parameters dictionnary
    Return
    ----------
    trigger : 'dict'
        Dictionnary containing coherent trigger informations
    """

    # Shift time axis of ftmap2 by 'shift' to do a mini-lag if requested
    ftmap2 = np.roll(ft_map2, shift, axis=0)
    
    ftmap2.t0 = ftmap1.t0
    ftmap2 = ftmap2.crop(ftmap1.xspan[0], ftmap1.xspan[1])

    Y1 = ftmap1.value 
    Y2 = ftmap2.value
    if Y2.shape != Y1.shape:
        # Can happen for clusters that spread over only one frequency or time bin
        print('Reshaping ft-map 2 ' + str(Y2.shape) + ' to match ft-map 1 ' + str(Y1.shape))
        Y2 = Y2.reshape(Y1.shape)
    
    # Set value of pixels to 0 when there is no coincident data (pixel notched or outside the cluster)
    Y2[Y1==0] = 0
    Y1[Y2==0] = 0
    npix = len(Y1[Y1 !=0].flatten())
    snr1 = np.sum(np.abs(Y1)**2)
    snr2 = np.sum(np.abs(Y2)**2)

    if snr2 == 0:
        print('Data from det2 has been completely notched (most probably because of frequency \
notch or gating. A null trigger is generated instead')
        trigger = null_trigger
        trigger['lag_start'] = ftmap2.xspan[0]
        trigger['minilag'] = int(shift*ftmap1.dt.value)
        trigger['ftmap'] = 'unsaved'
        trigger['ftmap1'] = 'unsaved'
        trigger['ftmap2'] = 'unsaved'

        return trigger

    # Compute single-detector SNRfracs
    energy_per_dt1 = np.sort(np.sum(np.abs(Y1), axis=1) / np.sum(np.abs(Y1)))
    n_bins = int(1 / ftmap1.dt.value)
    snrfrac1 = np.sum(energy_per_dt1[-n_bins:])

    # Select search method - all sky or targeted (fixed sky position)

    # Note : 'ALL_SKY_SEARCH' takes precedence over 'FIXED_SKY_POSITION' if both are set to True     
    if p.get('ALL_SKY_SEARCH', False) == True:
        
        # Loop over 'N_tries' values of tau from 0 to 1 / fmax
        # Choose value that maximizes SNR_gamma
        N_tries = p.get('N_TRIES', 100)
        print('Loop over ' + str(N_tries) + ' time delays')
        
        # TODO : set range of delays according to detectors' location (+/- Distance / c)
        taus = np.random.random(N_tries) * 0.02 - 0.01
        
        snr_max = np.NINF
        p_Lambda = np.NINF
        i=0
        e1_0 = 0
        e2_0 = 0
        TAU = np.nan
        e1_0 = np.nan
        e2_0 = np.nan
        for tau in taus:
            i+=1
    
            snr, pl, e1_null, e2_null = compute_coherence_allsky(ftmap1, ftmap2, det1, det2, \
                                                                       tau)
            if snr > snr_max :
                snr_max = snr
                p_Lambda = pl
                TAU = tau
                e1_0 = e1_null
                e2_0 = e2_null

        if snr_max == np.NINF:
            trigger['p_lambda'] = np.NINF

        coherent_ftmap = compute_coherence_allsky(ftmap1, ftmap2, det1, det2, TAU, return_ftmap=True)


    elif p.get('FIXED_SKY_POSITION', False) == True:
        # Test only one sky position
        ra = p['RA']
        dec = p['DEC']
        t0 = p['T0']
        TAU = 0 # Not used in targeted searches
        if p.get('USE_POLARIZED_FILTER', False) == True:
            iota = p['IOTA']
            psi = p['PSI']
            
            snr_max, p_Lambda, e1_0, e2_0 = apply_polarized_filter(ftmap1, ftmap2, det1, det2, t0,\
                                                           ra, dec, iota, psi)
            coherent_ftmap = apply_polarized_filter(ftmap1, ftmap2, det1, det2, t0, \
                                               ra, dec, iota, psi, return_ftmap=True)

        else:
            
            snr_max, p_Lambda, e1_0, e2_0 = apply_unpolarized_filter(ftmap1, ftmap2, det1, det2, t0,\
                                               ra, dec)
            coherent_ftmap = apply_unpolarized_filter(ftmap1, ftmap2, det1, det2, t0, \
                                   ra, dec, return_ftmap=True)


    # Save coherent trigger characteristics        
    trigger = {'p_lambda': p_Lambda,
               'snr':snr_max,
               'snr1':snr1,
               'snr2':snr2,
               'start':ftmap1.xspan[0],
               'stop':ftmap1.xspan[1],
               'fmin':ftmap1.yspan[0],
               'fmax':ftmap1.yspan[1],
               'det1':det1.name,
               'det2':det2.name,
               'tau' : TAU,
               'npix':npix,
               'e1_null':e1_0,
               'e2_null':e2_0,
               'snrfrac1' : snrfrac1,
               'start_lag' : ftmap2.xspan[0],
               'minilag' : int(shift*ftmap1.dt.value/p.get('MINILAG_DT', 1)),
               'ftmap' : 'unsaved',
               'ftmap1' : 'unsaved',
               'ftmap2' : 'unsaved'
               }


    # Plot coherent and single-ifo ftmaps if requested
    if p.get('SAVE_COHERENT_FTMAPS', False) == True and trigger['p_lambda'] >= p.get('SAVE_THR', 2.9):

        filename = 'trigger_' + det1.name + '_' + str(ftmap1.t0.value) + '_' + det2.name + \
        '_minilag' + str(trigger['minilag']) + '_' + format(trigger['p_lambda'], '.2f')

        filename1 = 'trigger_ifo1_' + det1.name + '_' + str(ftmap1.t0.value) + '_' + det2.name + \
        '_minilag' + str(trigger['minilag']) + '_' + format(trigger['p_lambda'], '.2f')

        filename2 = 'trigger_ifo2_' + det1.name + '_' + str(ftmap1.t0.value) + '_' + det2.name + \
        '_minilag' + str(trigger['minilag']) + '_' + format(trigger['p_lambda'], '.2f')

        savepath = p['FTMAPS_DIR']
        os.makedirs(savepath, exist_ok=True)
        trigger['ftmap'] = savepath + '/' + filename
        trigger['ftmap1'] = savepath + '/' + filename1
        trigger['ftmap2'] = savepath + '/' + filename2

        save_spectrogram(coherent_ftmap, savepath + '/' + filename)
        save_spectrogram(ftmap1, savepath + '/' + filename1)
        save_spectrogram(ftmap2, savepath + '/' + filename2)

    return trigger

def compute_coherence_allsky(ftmap1, ftmap2, det1, det2, tau, return_ftmap=False):
    """Computes the coherent statistics for a trigger and a given time delay 'tau'.

    Parameters
    ----------
    ftmap1 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 1 - contains the cluster's pixels.
    ft_map2 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 2.
    det1 : pystampas.detectors.Detector
        Detector 1.
    det2 : pystampas.detectors.Detector
        Detector 2.
    tau : float
        Time delay between detectors. 
    return_ftmap : bool, optional
        Wether return the coherent ft-map or just the trigger caracteristics.

    Returns
    -------
    snr_gamma : float
        SNR_Gamma of the trigger
    p_Lambda : float
        p_lambda statistic of the trigger.
    e1_null : float
        Normalized residual energy in detector 1.
    e1_null : float
        Nomalized residual energy in detector 2.
    """

    Y1 = ftmap1.value
    Y2 = ftmap2.value
    if Y2.shape != Y1.shape:
        # Can happen for clusters that spread over only one frequency or time bin
        # Shape (n,) instead of (n,1)
        print('Reshaping ft-map 2 ' + str(Y2.shape) + ' to match ft-map 1 ' + str(Y1.shape))
        Y2 = Y2.reshape(Y1.shape)
    
    # Set value of pixels to 0 when there is no coincident data (pixel notched or outside the cluster)
    Y2[Y1==0] = 0
    Y1[Y2==0] = 0
    t = ftmap1.times.value
    f = ftmap1.frequencies.value

    freqs = np.repeat(f[np.newaxis, :], len(t), axis=0)
    phase = freqs * tau
    Q = np.exp(2  * np.pi * phase * 1j)
    snr = np.real(Q * np.conj(Y1) * Y2)

    if return_ftmap == True:
        trigger = Spectrogram(snr, times = ftmap1.times, frequencies = ftmap1.frequencies)
        return trigger

    P1 = np.abs(Y1)**2
    P2 = np.abs(Y2)**2

    En1 = np.abs(P1 - snr)
    En2 = np.abs(P2 - snr)
    snr_gamma = np.sum(snr)
    remaining_power = np.sum(En1) / np.sum(P1) + np.sum(En2) / np.sum(P2)
    Lambda = snr_gamma / (snr_gamma + remaining_power)
    p_Lambda = -np.log10(np.abs(1-Lambda))

    e1_null = np.sum(En1) / np.sum(P1)
    e2_null = np.sum(En2) / np.sum(P2)

    return snr_gamma, p_Lambda, e1_null, e2_null

def apply_polarized_filter(ftmap1, ftmap2, det1, det2, t0, ra, dec, iota, psi, return_ftmap=False):
    """Computes coherent statistics for a trigger and a given sky position and polarization.

    Parameters
    ----------
    ftmap1 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 1 - contains the cluster's pixels.
    ft_map2 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 2.
    det1 : pystampas.detectors.Detector
        Detector 1.
    det2 : pystampas.detectors.Detector
        Detector 2.
    ra : float
        Source's right ascension [hr]
    dec : float
        Source's declination [deg]
    iota : float
        Source's inclination [rad] 
    dec : float
        Polarization angle [rad] 
    return_ftmap : bool, optional
        Wether return the coherent ft-map or just the trigger caracteristics.

    Returns
    -------
    snr_gamma : float
        SNR_Gamma of the trigger
    p_Lambda : float
        p_lambda statistic of the trigger.
    e1_null : float
        Normalized residual energy in detector 1.
    e1_null : float
        Nomalized residual energy in detector 2.
    """
        
    Y1 = ftmap1.value
    Y2 = ftmap2.value
    
    Y1 = ftmap1.value
    Y2 = ftmap2.value
    if Y2.shape != Y1.shape:
        # Can happen for clusters that spread over only one frequency or time bin
        # Shape (n,) instead of (n,1)
        print('Reshaping ft-map 2 ' + str(Y2.shape) + ' to match ft-map 1 ' + str(Y1.shape))
        Y2 = Y2.reshape(Y1.shape)
    
    # Set value of pixels to 0 when there is no coincident data (pixel notched or outside the cluster)
    Y2[Y1==0] = 0
    Y1[Y2==0] = 0
    
    t = ftmap1.times.value
    f = ftmap1.frequencies.value
    
    # Compute the polarized filter function Q
    ap = 0.5 * (1 + np.cos(iota)**2)
    ax = np.cos(iota)
    
    cpsi = np.cos(2 * psi)
    spsi = np.sin(2 * psi)
    
    F1p, F1x = det1.compute_antenna_factor(t0, ra, dec)
    F2p, F2x = det2.compute_antenna_factor(t0, ra, dec)

    epsilon_IJ = F1p * F2p * (ap**2 * cpsi**2 + ax**2 * spsi**2) + \
                 F1x * F2x * (ap**2 * spsi**2 + ax**2 * cpsi**2) + \
                 (F1p * F2x + F1x * F2p) * (ap**2 - ax**2) * (cpsi * spsi) + \
                 (F1x * F2p - F1p * F2x) * ap * ax * 1j
    #epsilon_IJ = np.repeat(epsilon_IJ, len(t))
    epsilon_IJ = epsilon_IJ / (ap**2 + ax**2)
    epsilon_IJ = np.repeat(epsilon_IJ, len(t))
    epsilon_II = F1p * F1p * (ap**2 * cpsi**2 + ax**2 * spsi**2) + \
             F1x * F1x * (ap**2 * spsi**2 + ax**2 * cpsi**2) + \
             (F1p * F1x + F1x * F1p) * (ap**2 - ax**2) * (cpsi * spsi) + \
             (F1x * F1p - F1p * F1x) * ap * ax * 1j
    epsilon_II = epsilon_II / (ap**2 + ax**2)

    epsilon_JJ = F2p * F2p * (ap**2 * cpsi**2 + ax**2 * spsi**2) + \
         F2x * F2x * (ap**2 * spsi**2 + ax**2 * cpsi**2) + \
         (F2p * F2x + F2x * F2p) * (ap**2 - ax**2) * (cpsi * spsi) + \
         (F2x * F2p - F2p * F2x) * ap * ax * 1j
    epsilon_JJ = epsilon_JJ / (ap**2 + ax**2)

    
    Tau = det2.compute_delay(t0, ra, dec) - det1.compute_delay(t0, ra,dec)
    Tau = np.repeat(Tau, len(t))
    eta = -np.angle(epsilon_IJ)
    rho = np.diag(np.abs(epsilon_IJ))
    
    phase_delay = np.outer(Tau , f) #2d array
    phase_pol = np.repeat(eta[:, np.newaxis], len(f), axis=1)
    
    Q = np.dot(rho, np.exp(2  * np.pi * phase_delay * 1j + phase_pol * 1j))

    # GW power estimator
    Y = np.real(Q * np.conj(Y1) * Y2)
    sigma = np.abs(Q)
    sigma[Y==0] = 1 # Avoid dividing by zero

    snr = Y / sigma
    if return_ftmap == True:
        trigger = Spectrogram(snr, times = ftmap1.times, frequencies = ftmap1.frequencies)
        return trigger

    P1 = np.abs(Y1)**2
    P2 = np.abs(Y2)**2

    En1 = np.abs(P1 - snr)
    En2 = np.abs(P2 - snr)
    snr_gamma = np.sum(snr)
    remaining_power = np.sum(En1) / np.sum(P1) + np.sum(En2) / np.sum(P2)
    Lambda = snr_gamma / (snr_gamma + remaining_power)
    p_Lambda = -np.log10(np.abs(1-Lambda))

    e1_null = np.sum(En1) / np.sum(P1)
    e2_null = np.sum(En2) / np.sum(P2)

    return snr_gamma, p_Lambda, e1_null, e2_null


def apply_unpolarized_filter(ftmap1, ftmap2, det1, det2, t0, ra, dec, return_ftmap=False):
    """Computes coherent statistics for a trigger and a given sky position, assuming the signal is
    unpolarized.

    Parameters
    ----------
    ftmap1 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 1 - contains the cluster's pixels.
    ft_map2 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 2.
    det1 : pystampas.detectors.Detector
        Detector 1.
    det2 : pystampas.detectors.Detector
        Detector 2.
    ra : float
        Source's right ascension [hr]
    dec : float
        Source's declination [deg]
    return_ftmap : bool, optional
        Wether return the coherent ft-map or just the trigger caracteristics.

    Returns
    -------
    snr_gamma : float
        SNR_Gamma of the trigger
    p_Lambda : float
        p_lambda statistic of the trigger.
    e1_null : float
        Normalized residual energy in detector 1.
    e1_null : float
        Nomalized residual energy in detector 2.
    """
    
    Y1 = ftmap1.value
    Y2 = ftmap2.value
    if Y2.shape != Y1.shape:
        # Can happen for clusters that spread over only one frequency or time bin
        # Shape (n,) instead of (n,1)
        print('Reshaping ft-map 2 ' + str(Y2.shape) + ' to match ft-map 1 ' + str(Y1.shape))
        Y2 = Y2.reshape(Y1.shape)
    
    # Set value of pixels to 0 when there is no coincident data (pixel notched or outside the cluster)
    Y2[Y1==0] = 0
    Y1[Y2==0] = 0
    
    t = ftmap1.times.value
    f = ftmap1.frequencies.value
    
    # Compute the polarized filter function Q
    
    F1p, F1x = det1.compute_antenna_factor(t0, ra, dec)
    F2p, F2x = det2.compute_antenna_factor(t0, ra, dec)

    Epsilon = (0.5 * (F1p * F2p + F1x * F2x))
    Epsilon = np.repeat(Epsilon, len(t))
    Epsilon = np.diag(1 / Epsilon)
    
    Tau = det2.compute_delay(t0, ra, dec) - det1.compute_delay(t0,ra,dec)
    Tau = np.repeat(Tau, len(t))

    phase_delay = np.outer(Tau , f) #2d array
    
    Q = np.dot(Epsilon, np.exp(2  * np.pi * phase_delay))
    # GW power estimator
    Y = np.real(Q * np.conj(Y1) * Y2)
    sigma = np.abs(Q)
    sigma[Y==0] = 1 # Avoid dividing by zero

    snr = Y / sigma
    if return_ftmap == True:
        trigger = Spectrogram(snr, times = ftmap1.times, frequencies = ftmap1.frequencies)
        return trigger

    P1 = np.abs(Y1)**2
    P2 = np.abs(Y2)**2

    En1 = np.abs(P1 - snr)
    En2 = np.abs(P2 - snr)
    snr_gamma = np.sum(snr)
    remaining_power = np.sum(En1) / np.sum(P1) + np.sum(En2) / np.sum(P2)
    Lambda = snr_gamma / (snr_gamma + remaining_power)
    p_Lambda = -np.log10(np.abs(1-Lambda))

    e1_null = np.sum(En1) / np.sum(P1)
    e2_null = np.sum(En2) / np.sum(P2)

    return snr_gamma, p_Lambda, e1_null, e2_null


def compute_coherence(ftmap1, ftmap2, det1, det2, ra, dec, p, return_ftmap=False):
    """Computes the coherent statistic for a trigger and a given sky position.

    ----------
    ftmap1 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 1 - contains the cluster.
    ft_map2 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 2.
    det1 : pystampas.detectors.Detector
        Detector 1.
    det2 : pystampas.detectors.Detector
        Detector 2.
    ra : float
        Right ascension [Hr].
    dec : float
        Declination [deg].
    return_ftmap : bool, optional
        Wether return the coherent ft-map or just the trigger caracteristics.
    p : dict
        Dictionary of parameters.

    Return
    ------
    snr : float
        SNR_Gamma of the trigger
    Lambda : float
        lambda statistic of the trigger.
    e1_null : float
        Residual energy in detector 1.
    e1_null : float
        Residual energy in detector 2.
    """

    Y1 = ftmap1.value
    Y2 = ftmap2.value
    Y2[Y1==0] = 0
    Y1[Y2==0] = 0
    t = ftmap1.times.value
    f = ftmap1.frequencies.value

    # Compute the filter function Q
    if p.get('FIXED_ANTENNA_PATTERN', False) == True:
        t0 = p['T0']
        Tau = det2.compute_delay(t0, ra, dec) - det1.compute_delay(t0,ra,dec)
        F1_p, F1_x = det1.compute_antenna_factor(t0, ra, dec)
        F2_p, F2_x = det2.compute_antenna_factor(t0, ra, dec)

    else:
        Tau = det2.compute_delay(t, ra, dec) - det1.compute_delay(t,ra,dec)
        F1_p, F1_x = det1.compute_antenna_factor(t, ra, dec)
        F2_p, F2_x = det2.compute_antenna_factor(t, ra, dec)

    
    Epsilon = (0.5 * (F1_p * F2_p + F1_x * F2_x))
    if isinstance(Epsilon, float) == True:
        Epsilon = np.repeat(Epsilon, len(t))
    Epsilon = np.diag(1/Epsilon)

    if isinstance(Tau, float) == True:
        Tau = np.repeat(Tau, len(t))
    phase = np.outer(Tau , f) #2d array
    Q = np.dot(Epsilon, np.exp(-2  * np.pi * phase * 1j))
    Y = np.real(Q*Y1*np.conj(Y2))

    sigma = np.abs(Q)
    sigma[Y==0] = 1 # Avoid dividing by zero
    if return_ftmap == True:
        trigger = Spectrogram( Y / sigma, times = ftmap1.times, frequencies = ftmap1.frequencies)
        return trigger

    P1 = np.abs(Y1)**2
    P2 = np.abs(Y2)**2

    En1 = np.abs(P1 - Y/sigma)
    En2 = np.abs(P2 - Y/sigma)
    snr = np.sum(Y/sigma)
    remaining_power = np.sum(En1) / np.sum(P1) + np.sum(En2) / np.sum(P2)
    #test = (1/np.sqrt(2*np.pi*0.5**2))* np.exp(-(remaining_power / 0.5)**2)
    Lambda = snr / (snr + remaining_power)

    e1_null = np.sum(En1) / np.sum(P1)
    e2_null = np.sum(En2) / np.sum(P2)

    return snr, Lambda, e1_null, e2_null
