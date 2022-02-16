#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Feb 16 12:09:53 2022

@author: amacquet
"""
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

def make_timefrequency_plots(triggers1, triggers2, label1, label2, save_dir, p):
    """
    Make comparitive plots of distributions between 2 sets of triggers,
    corresponding to e.g two different cuts.

    Parameters
    ----------
    triggers1 : TYPE
        DESCRIPTION.
    triggers2 : TYPE
        DESCRIPTION.
    label1 : TYPE
        DESCRIPTION.
    label2 : TYPE
        DESCRIPTION.
    save_dir : TYPE
        DESCRIPTION.

    Returns
    -------
    None.

    """
    
    mf1 = 0.5 * (triggers1['fmin'] + triggers1['fmax'])
    mf2 = 0.5 * (triggers2['fmin'] + triggers2['fmax'])
    stat = p['DETECTION_STATISTIC']
    
    plt.figure(figsize=(16,9))
    ax = plt.gca()
    
    ax.scatter(triggers1['start1'], mf1, label=label1, marker='x', s=0.5, c='b')
    ax.scatter(triggers2['start1'], mf2, label=label2, marker='x', s=0.5, c='r')
    
    ax.set_xlabel('GPS start time of cluster')
    ax.set_ylabel('Mean frequency [Hz]')
    ax.set_title('Time-frequency distribution of clusters')
    ax.legend()

    filename = save_dir + '/tf_distribution_compare.png'
    plt.savefig(filename)
    plt.close()
    
    plt.figure(figsize=(16,9))
    ax = plt.gca()
    
    ax.scatter(triggers1['start2'], mf1, label=label1, marker='x', s=0.5, c='b')
    ax.scatter(triggers2['start2'], mf2, label=label2, marker='x', s=0.5, c='r')
    
    ax.set_xlabel('GPS start time in second detector')
    ax.set_ylabel('Mean frequency [Hz]')
    ax.set_title('Time-frequency distribution of clusters with time shifts')
    ax.legend()
    
    filename = save_dir + '/tf_distribution_compare_ts.png'
    plt.savefig(filename)
    plt.close()   
    
    plt.figure(figsize=(16,9))
    ax = plt.gca()
    
    ax.scatter(triggers1['start1'], mf1, label=label1, marker='.', s=0.5, \
               c=triggers1[stat])
    ax.colorbar(label=stat)

    ax.set_xlabel('GPS start time of cluster')
    ax.set_ylabel('Mean frequency [Hz]')
    ax.set_title('Time-frequency distribution for ' + label1)
    ax.legend()

    filename = save_dir + '/tf_distribution_' + label1 + '.png'
    plt.savefig(filename)
    plt.close()       
    
    plt.figure(figsize=(16,9))
    ax = plt.gca()
    
    ax.scatter(triggers2['start1'], mf2, label=label2, marker='.', s=0.5, \
               c=triggers2[stat])
    ax.colorbar(label=stat)

    ax.set_xlabel('GPS start time of cluster')
    ax.set_ylabel('Mean frequency [Hz]')
    ax.set_title('Time-frequency distribution for ' + label2)
    ax.legend()

    filename = save_dir + '/tf_distribution_' + label2 + '.png'
    plt.savefig(filename)
    plt.close()       

    
def make_plots_vs_main_stat(triggers1, triggers2, label1, label2, save_dir, p):

    stat = p['DETECTION_STATISTIC']
    stat1 = triggers1[stat]
    stat2 = triggers2[stat]
    
    mf1 = 0.5 * (triggers1['fmin'] + triggers1['fmax'])
    mf2 = 0.5 * (triggers2['fmin'] + triggers2['fmax'])

    df1 = - (triggers1['fmin'] - triggers1['fmax'])
    df2 = - (triggers2['fmin'] - triggers2['fmax'])

    
    plt.figure(figsize=(10,6))
    ax = plt.gca()
    
    ax.scatter(triggers1['start1'], stat1, label=label1, marker='.', s=0.5, c='b')
    ax.scatter(triggers2['start1'], stat2,  label=label2, marker='.', s=0.5, c='r')

    ax.set_xlabel('GPS start time of trigger')
    ax.set_ylabel('Detection statistic ' + stat)
    ax.legend()
    ax.set_title('Starting time vs ' + stat)
    filename = save_dir + 'GPSstart_vs_' + stat + '.png'
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(10,6))
    ax = plt.gca()
    
    ax.scatter(triggers1['start2'], stat1, label=label1, marker='.', s=0.5, c='b')
    ax.scatter(triggers2['start2'], stat2,  label=label2, marker='.', s=0.5, c='r')

    ax.set_xlabel('GPS start time in second detector')
    ax.set_ylabel('Detection statistic ' + stat)
    ax.legend()
    ax.set_title('Shifted starting time vs ' + stat)
    filename = save_dir + 'GPSstart2_vs_' + stat + '.png'
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(10,6))
    ax = plt.gca()
    
    ax.scatter(mf1, stat1, label=label1, marker='.', s=0.5, c='b')
    ax.scatter(mf2, stat2,  label=label2, marker='.', s=0.5, c='r')

    ax.set_xlabel('Mean frequency [Hz]')
    ax.set_ylabel('Detection statistic ' + stat)
    ax.legend()
    ax.set_title('Mean frequency vs ' + stat)
    filename = save_dir + 'mfvs_' + stat + '.png'
    plt.savefig(filename)
    plt.close()


    plt.figure(figsize=(10,6))
    ax = plt.gca()
    
    ax.scatter(triggers1['duration'], stat1, label=label1, marker='.', s=0.5, c='b')
    ax.scatter(triggers2['duration'], stat2,  label=label2, marker='.', s=0.5, c='r')

    ax.set_xlabel('Duration [s]')
    ax.set_ylabel('Detection statistic ' + stat)
    ax.legend()
    ax.set_title('Duration vs ' + stat)
    filename = save_dir + 'dur_vs_' + stat + '.png'
    plt.savefig(filename)
    plt.close()

    # Incoherent energies in single detectors
    plt.figure(figsize=(10,6))
    ax = plt.gca()
    
    ax.scatter(triggers1['snr1'], stat1, label=label1, marker='.', s=0.5, c='b')
    ax.scatter(triggers2['snr1'], stat2,  label=label2, marker='.', s=0.5, c='r')

    ax.set_xlabel(r'$E_1$')
    ax.set_ylabel('Detection statistic ' + stat)
    ax.legend()
    ax.set_title('Energy in detector 1 vs ' + stat)
    filename = save_dir + 'snr1_vs_' + stat + '.png'
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(10,6))
    ax = plt.gca()
    
    ax.scatter(triggers1['snr2'], stat1, label=label1, marker='.', s=0.5, c='b')
    ax.scatter(triggers2['snr2'], stat2,  label=label2, marker='.', s=0.5, c='r')

    ax.set_xlabel(r'$E_2$')
    ax.set_ylabel('Detection statistic ' + stat)
    ax.legend()
    ax.set_title('Energy in detector 2 vs ' + stat)
    filename = save_dir + 'snr2_vs_' + stat + '.png'
    plt.savefig(filename)
    plt.close()

    # Residual energy
    
    plt.figure(figsize=(10,6))
    ax = plt.gca()
    
    ax.scatter(triggers1['residual'], stat1, label=label1, marker='.', s=0.5, c='b')
    ax.scatter(triggers2['residual'], stat2,  label=label2, marker='.', s=0.5, c='r')

    ax.set_xlabel('Normalized residual energy')
    ax.set_ylabel('Detection statistic ' + stat)
    ax.legend()
    ax.set_title('Residual energy vs ' + stat)
    filename = save_dir + 'residual_vs_' + stat + '.png'
    plt.savefig(filename)
    plt.close()
    
def make_distribution_plots(triggers, save_dir):
    
    # Distributions to show:
    # Detection statistics, start1, start2-start1, mf, df, ra, dec, residual
    
    plt.figure(figsize=(16,9))
    ax = plt.gca()
    sns.histplot(triggers['p_lambda'], ax=ax)
    sns.rugplot(triggers['p_lambda'], ax=ax)
    ax.set_xlabel(r'$p_{\Lambda}$')
    plt.title(r'Distribution of $p_{\Lambda}$')
    filename = save_dir + '/plambda.png'
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(16,9))
    ax = plt.gca()
    sns.histplot(triggers['snr_gamma'], ax=ax)
    sns.rugplot(triggers['snr_gamma'], ax=ax)
    ax.set_xlabel(r'$\rm{SNR}_{\Gamma}$')
    plt.title(r'Distribution of $\rm{SNR}_{\Gamma}$')
    filename = save_dir + '/snrgamma.png'
    plt.savefig(filename)
    plt.close()

    # Flat distributions
    plt.figure(figsize=(16,9))
    ax = plt.gca()
    bins = ax.hist(triggers['ra'], range=(0,24))    
    mean = np.mean(bins[0])
    std = np.std(bins[0])
    
    ax.axhline(mean, 0, 1, label='Mean')
    ax.axhline(mean + std, 0, 1, label='Sigma', ls=':', color='black')
    ax.axhline(mean - std, 0, 1, label='Sigma', ls=':', color='black')
    ax.legend()
    ax.set_xlabel('Right ascension [hrs]')
    ax.set_title('Distribution of right ascension')
    filename = save_dir + '/ra.png'
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(16,9))
    ax = plt.gca()
    bins = ax.hist(np.cos(triggers['dec']), range=(-1,1))    
    mean = np.mean(bins[0])
    std = np.std(bins[0])
    
    ax.axhline(mean, 0, 1, label='Mean')
    ax.axhline(mean + std, 0, 1, label='Sigma', ls=':', color='black')
    ax.axhline(mean - std, 0, 1, label='Sigma', ls=':', color='black')

    ax.legend()
    ax.set_xlabel('Cosinus of declination')
    ax.set_title('Distribution of cosinus of declination')
    filename = save_dir + '/dec.png'
    plt.savefig(filename)
    plt.close()

        
