#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jul 10 11:29:50 2019

@author: amacquet
"""

import os
import warnings



import yaml
import numpy as np
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt
plt.style.use('seaborn')

warnings.filterwarnings("ignore")

trigger_type = np.dtype([('snr', np.float64), ('lambda', np.float64),  ('start', np.float64), \
                         ('stop', np.float64),  ('fmin', np.float64),  ('fmax', np.float64), \
                         ('ra', np.float64), ('dec', np.float64), ('det1', str), \
                         ('det2', str),('lag', np.int32), ('id', np.int32)])

inj_type  = np.dtype([('alpha', np.float64),  ('start', np.float64), \
                         ('stop', np.float64),  ('fmin', np.float64),  ('fmax', np.float64), \
                         ('ra', np.float64), ('dec', np.float64), ('iota', np.float64), \
                         ('psi', np.float64)])


wdir = '/home/amacquet/PyStampas/dev/one_day/inj_195/adiA'
null_trigger = np.zeros(1, dtype=trigger_type)



def compute_efficiency(triggers, injs, threshold=0.1):

    alphas = np.unique(injs[:,0])
    efficiency = np.zeros(len(alphas))
    errors = np.zeros(len(alphas))

    # Loop over alpha factors
    for j, alpha in enumerate(alphas):

        i_triggers = np.where(injs[:,0] == alpha)
        good_triggers = triggers[i_triggers]
        n_recovered = len(good_triggers[good_triggers['p_lambda'] >= threshold])
        efficiency[j] = n_recovered / len(good_triggers)
        errors[j] = np.sqrt(efficiency[j] * (1 - efficiency[j]) / len(good_triggers))

    order = np.argsort(alphas)
    alphas = np.sort(alphas)
    efficiency = efficiency[order]

    return alphas, efficiency, errors

def associate_injection2(inj, triggers, bkg_triggers):
    """Tries to associate a trigger to an injection.
    Parameters
    ----------
    inj : injection parameters
    triggers : list of triggers
    bkg_triggers : list of triggers detected without injection

    Returns
    ----------
    good_trigger : the trigger which matches the injection with the highest statistic (if there is
    none, it is a dummy null trigger).
    """
    inj_start = inj[1]
    inj_stop = inj[2]
    inj_fmin = inj[3]
    inj_fmax = inj[4]


    # Step 1 : Select triggers that overlap the injection in time and frequency range
    overlap = np.where((triggers['start'] < inj_stop)&(triggers['stop'] > inj_start)&(triggers['fmin'] < inj_fmax)&(triggers['fmax'] > inj_fmin))
    overlap_bkg = np.where((bkg_triggers['start'] < inj_stop)&(bkg_triggers['stop'] > inj_start)&(bkg_triggers['fmin'] < inj_fmax)&(bkg_triggers['fmax'] > inj_fmin))

    if len(overlap[0]) == 0:
        return null_trigger

    triggers = triggers[overlap]
    print(triggers)
    bkg_triggers = bkg_triggers[overlap_bkg]

    # Step 2 : remove triggers that are also found without injection
    wrong_triggers_id = np.empty(0)
    for i, t1 in enumerate(triggers):
        for t2 in bkg_triggers:
            if compare_triggers(t1,t2) == True:
                wrong_triggers_id = np.append(wrong_triggers_id, i)
    #triggers = np.delete(triggers, wrong_triggers_id)
    if len(triggers) == 0:
        return null_trigger
    elif len(triggers) == 1:
        return triggers[0]
    else:
        i = np.argmax(triggers['lambda'])
        return triggers[i]

def compare_triggers(t1, t2):

    if not np.isclose(t1['start'], t2['start'], rtol=1):
        return False
    if not np.isclose(t1['fmin'], t2['fmin'], rtol=1):
        return False
    return True


def plot_efficiency(ax, alphas, eff, errors, title, params):

    hrss_0 = params['HRSS']
    hrss = hrss_0*np.sqrt(alphas)
    #hrss_50 = compute_hrss50(hrss, eff, errors)
    distance_0 = params['DISTANCE']
    distance = distance_0 / np.sqrt(alphas)

    ax[0].errorbar(hrss, eff, errors, marker='o')
    ax[0].minorticks_on()
    ax[0].semilogx()
    ax[0].set_xlim([np.min(hrss), np.max(hrss)])
    ax[0].set_ylabel(r'Efficiency')
    ax[0].set_xlabel(r'hrss [$1 / \sqrt{Hz}$]')
    ax[0].set_title(title + '_hrss')

    ax[1].errorbar(distance, eff, errors, marker='x')
    ax[1].legend()
    ax[1].minorticks_on()
    ax[1].semilogx()
    ax[1].set_xlim([np.min(distance), np.max(distance)])
    ax[1].set_ylabel(r'Efficiency')
    ax[1].set_xlabel(r'Distance [Mpc]')
    ax[1].set_title(title + '_distance')


def compute_hrss50(hrss, eff, err):

    def logistic_curve(x, L, k , x0):
        return L / (1 + np.exp(-k * (x - x0)))

    popt, pcov = curve_fit(logistic_curve, np.log10(hrss), eff, sigma=err)
    hrss_50 = 10**popt[1]
    return hrss_50



def bezier(p0, p1, p2):

    t = np.arange(0, 1, 0.01)
    x = (1 - t**2) * p0[0] + 2 * (1 - t) * t * p1[0] + t**2 * p2[0]
    y = (1 - t**2) * p0[1] + 2 * (1 - t) * t * p1[1] + t**2 * p2[1]

    plt.plot(x,y)




