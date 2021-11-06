#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr  6 12:25:17 2021

@author: amacquet
"""
import os
import glob

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from scipy.interpolate import interp1d

from pystampas.ftmap import FTmap
from pystampas.trigger import trigger_2det_type, trigger_3det_type
cluster_type = np.dtype([('t_start', np.float64), ('t_end', np.float64), ('fmin', np.float64),\
                         ('fmax', np.float64), ('npix', np.int32), ('energy', np.float64),\
                         ('snrfrac1', np.float64), ('tf_ratio', np.float64) , \
                         ('halfduration', np.float64), ('file', 'U60')])

null_trigger = pd.DataFrame()
null_trigger['p_lambda'] = [0]
null_trigger['start'] = [0]
null_trigger['stop'] = [0]
null_trigger['fmin'] = [0]
null_trigger['fmax'] = [0]
null_trigger['snrfrac1'] = [0]
null_trigger['snrs'] = [[0,0]]
null_trigger['snr_gamma'] = 0
def merge_stage1_clusters(stage1_dir, ifo):
        
    cluster_dir = stage1_dir + '/clusters/' + ifo
    all_clusters = np.empty(0, dtype=cluster_type)

    # Loop over all reconstructed clusters
    windows = os.listdir(cluster_dir)
    print(str(len(windows)) + ' windows contain at least one cluster.')
    
    for i, w in enumerate(windows):
        print('Window ' + str(i) + '/' + str(len(windows)), end='\r')

        cluster_files = glob.glob(cluster_dir + '/' + w + '/cluster*')

        for f in cluster_files:
            try:
                cluster = FTmap.load(f)
                seeds = cluster.abs().value.flatten()
                npix = len(seeds[seeds > 0])
                energy = np.sum(seeds**2)
                frac = np.sum(cluster.abs().value, axis=1) / np.sum(cluster.abs().value)
                frac = np.sort(frac)
                snrfrac = np.sum(frac[-4:])
                
                # Compute half duration
                frac = np.sum(cluster.abs().value, axis=1) / np.sum(cluster.abs().value)
                pix50 = np.argmin(0.5 - np.cumsum(frac))
                pix50 = len(cluster.times.value) - pix50
                t50 = pix50 * cluster.dt.value
                
                tf_ratio = (cluster.yspan[1] - cluster.yspan[0]) / (cluster.xspan[1] - cluster.xspan[0])
                cluster_descr = (cluster.xspan[0], cluster.xspan[1], cluster.yspan[0], \
                             cluster.yspan[1], npix, energy, snrfrac, tf_ratio, t50, f)
                cl = np.array([cluster_descr], dtype=cluster_type)

                all_clusters = np.append(all_clusters, cl)
            except Exception as e:
                print('error when reading file ' + f)
                print(e)
                continue

    return all_clusters

def remove_double_clusters(clusters):
    """Remove clusters that appear twice or more (because of windows overlap)."""
    
    times = np.column_stack((clusters['t_start'], clusters['t_end']))
    _, u = np.unique(times, axis=0, return_index=True)
    
    clusters = clusters[u]
    return clusters
#def associate_injection(triggers, inj):
#    """Try to associate a trigger to an injection.
#    
#    Parameters
#    ----------
#    inj : [inj_type]
#        Custom array containing injections caracteristics.
#    triggers : [trigger_type]
#        Custom array containing triggers caracteristics.
#    duration : float
#        Duration of the waveform injected.
#    fmin : float
#        Minimal frequency of the waveform injected.
#    fmax : float
#        Maximal frequency of the waveform injected.
#
#    Returns
#    -------
#    good_trigger : [trigger_type] 
#        Trigger that matches the injection.
#        
#    Notes
#    -----
#    In case there are several triggers that match the injection, the function returns the most
#    significant one.
#    If there is no trigger matching the injection, it returns a 'null_trigger' which has statistic
#    0.    
#    """
#    inj_start = inj.start
#    inj_stop = inj.start + inj.duration
#    inj_fmin = inj.fmin
#    inj_fmax = inj.fmax
#
#    stops = triggers['start1'] + triggers['duration']
#    # Select triggers that overlap the injection in time and frequency range
#    overlap = (triggers['start1'] < inj_stop)&(stops > inj_start)&\
#    (triggers['fmin'] < inj_fmax)&(triggers['fmax'] > inj_fmin)
#
#    matching_triggers = triggers[overlap]
#    if len(matching_triggers) == 0:
#        return np.zeros(1, dtype=triggers.dtype)
#    elif len(matching_triggers) == 1:
#        return matching_triggers[0]
#    else:
#        i = np.nanargmax(matching_triggers['p_lambda'])
#        return matching_triggers[i]

def merge_triggers(triggers_dir, n_dets=2, thr=np.NINF):
    """Merge all trigger files in a directory into a single trigger array.
    
    Triggers are represented by a panda DataFrame which contains relevant informations
    (p_lambda, snr, time, duration, frequency, etc).
    
    Parameters
    ----------
    triggers_dir : str
        Path to triggers directory
    thr : float, optional
        Threshold on p_lambda to save triggers
    Returns
    -------
    all_triggers : [trigger_type]
        Array containing triggers caracteristics.
    """
    
    if n_dets == 2:
        trigger_dtype = trigger_2det_type
    elif n_dets == 3:
        trigger_dtype = trigger_3det_type
    
    all_triggers = np.empty(0, dtype=trigger_dtype)
    trigger_files = glob.glob(triggers_dir + '/trigger*')

    i = 0
    n = len(trigger_files)
    for f in trigger_files:
        i = i + 1
        print('File ' + str(i) + '/' + str(n), end='\r')
        try:
            triggers = np.load(f)
        except Exception as e:
            print('Error occured when reading file ' + f + ' :')
            print(e)
    
        # Select only triggers with p_lambda above threshold
        if type(thr) == int or type(thr) == float:
            #print('Threshold : ' + str(thr))
            pl = triggers['p_lambda']
            mask = (pl >= thr)
            triggers = triggers[mask]
            
        
        all_triggers = np.append(all_triggers, triggers)
    return all_triggers

#def compute_efficiency(triggers, injections, threshold=0.1):
#    """Compute detection efficiency for a given waveform.
#    
#    Parameters
#    ----------
#    triggers : [trigger_type]
#        Custom array containing triggers caracteristics.
#    injs : [inj_type]
#        Custom array containing injections caracteristics.
#    threshold : float
#        Detection threshold over which injections are considered recovered.
#        
#    Returns
#    -------
#    alphas : [float]
#        Amplitude factors
#    efficiency : [float]
#        Detection efficiency
#    errors : [float]
#        Error over detection efficiency
#    """
#    alphas = pd.unique(injections['alpha'])
#    efficiency = np.zeros(len(alphas))
#    errors = np.zeros(len(alphas))
#
#    # Loop over alpha factors
#    for j, alpha in enumerate(alphas):
#
#        index = injections.index[injections.alpha==float(alpha)]
#
#        good_triggers = triggers[index]
#        l_lambda = np.log10(good_triggers['snr_gamma']) / good_triggers['residual']
#
#        n_recovered = len(good_triggers[l_lambda >= threshold])
#        efficiency[j] = n_recovered / len(good_triggers)
#        errors[j] = np.sqrt(efficiency[j] * (1 - efficiency[j]) / len(good_triggers))
#
#    order = np.argsort(alphas)
#    alphas = np.sort(alphas)
#    efficiency = efficiency[order]
#    errors = errors[order]
#
#    return alphas, efficiency, errors

#def compute_hrss50(hrss, eff, err):
#    """Compute hrss@50%
#    
#    Parameters
#    ----------
#    hrss : [float]
#        Array containing hrss.
#    eff : [float]
#        Array containing efficiencies.
#    err : [float]
#        Array containing error over efficiencies.
#    
#    Returns
#    -------
#    hrss_50 : float
#        Estimated value of hrss for which detection efficiency is 0.5.
#        
#    Notes
#    -----
#    Two methods are used to modelize eff(hrss). The first one tries to fit a sigmoid to the
#    data while the second one uses an interpolation.
#    """
#    
#    def logistic_curve(x, k , x0):
#        return 1 / (1 + np.exp(-k * (x - x0)))
#    try:
#        popt, pcov = curve_fit(logistic_curve, np.log10(hrss), eff, p0=[5, np.mean(np.log10(hrss))])
#        hrss_50 = 10**popt[1]
#    except:
#        hrss_50 = -1
#        print('Warning : fit for efficiency curve did not converge. Using interpolate instead.')
#        
#    # Compute hrss@50% with interpolation
#    x = np.log10(hrss)
#    f = interp1d(x, eff)
#    xx = np.linspace(np.min(x), np.max(x), 1000)
#    yy = np.abs(f(xx) - 0.5)
#    i_min = np.argmin(yy)
#    
#    hrss_50_2 = 10**xx[i_min]
#        
#    if hrss_50 == -1:
#        return hrss_50_2
#    else:
#        if not np.isclose(np.log10(hrss_50), np.log10(hrss_50_2), atol=0.2):
#            print('Warning : curve fit and interpolation give different values for hrss50 :')
#            print('Curve fit : ' + format(hrss_50), '.2e')
#            print('Interpolation : ' + format(hrss_50_2), '.2e')
#            print('You should check efficiency plot.')
#            
#    return hrss_50

def compute_far(statistic, lifetime=1):
    """Compute a false alarm rate histogram from a list of triggers and a lifetime.

    Parameters
    ----------
    statistic : [float]
        Array containing the detection statistic of triggers from which to compute FAR.
    lifetime : float, optional
        Duration of simulated background [s].
    
    Returns
    -------
    bins : [float]
        bins of p_lambda
    far : [float]
        False-alarm rate corresponding to each bin
    """
    statistic[np.where(np.isnan(statistic))] = 0.0
    n = len(statistic)
    sorted_stat = np.sort(statistic)
    cumulative_dist = np.array(range(n))
    inverse_cumulative_dist = np.max(cumulative_dist) - cumulative_dist + 1

    far = inverse_cumulative_dist / lifetime

    return sorted_stat, far

def compute_fap(triggers, far_of_plambda, lifetime, statistic='p_lambda'):
    """Compute the false-alarm probability for each trigger (assuming Poissonian distribution).
    
    Parameters
    ----------
    triggers : numpy structured array
        Array containing triggers properties
    far_of_plambda : function
        Function returning the false-alarm rate for a given p_lambda
    lifetime : float
        Physical duration of the analysis

    Returns
    -------
    false_alarms : numpy array
        Array containing false-alarm rate and false-alarm probability of triggers
    """

    triggers_far = far_of_plambda(triggers[statistic])
    triggers_fap = 1 - np.exp(-triggers_far * lifetime)

    false_alarms = np.column_stack((triggers_far, triggers_fap))

    return false_alarms


def get_loudest_triggers(triggers, n, statistic):
    """Return the n loudest triggers from a list of triggers.

    Parameters
    ----------
    triggers : numpy structured array
        Array containing triggers properties
    n : int
        Number of loudest triggers to return

    Returns
    -------
    loudest_triggers : numpy structured arrray
        Array containing the 'n' loudest triggers
    """

    # Select loudest triggers and sort them in decreasing order
    #triggers.reset_index(drop=True, inplace=True)
    if len(triggers) > n:
        idx = (-statistic).argsort()[:n]
        loudest_triggers = triggers[idx]
    else:
        idx = (-statistic).argsort()
        loudest_triggers = triggers

    idx2 = np.argsort(-statistic)
    #loudest_triggers.reset_index(drop=True, inplace=True)
#    loudest_triggers = loudest_triggers.loc[idx2]
    return loudest_triggers


def plot_loudest_triggers(triggers, save_dir):
    """Plot ft-maps for a list of triggers.

    Parameters
    ----------
    triggers : [trigger_type]
        Array containing triggers.
    ftmap_name : str
        Type of ftmap to plot [ftmap / ftmap1 / ftmap2].
    """
    
    some_not_found = False
    
    try:
        ftmap_files = triggers['ftmap']
    except Exception as e:
        print(e)
        return
    for i, filename in enumerate(ftmap_files):
        
        if filename == 'unsaved':
            continue
        try:
            os.popen('cp ' + filename + ' ' + save_dir + '/trigger_' + str(i) + '.png')
        except Exception as e:
            print(e)
            some_not_found = True
            continue
                    
    if some_not_found == True:
        print('Warning : Some triggers have not been plotted because their significance was not high \
enough to be saved (see params/bkg.yml).')
                
