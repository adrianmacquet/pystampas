#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Functions used by BKG and ZL post-processing."""

import glob
import os

import numpy as np
from loguru import logger
from tqdm import tqdm

from pystampas.ftmap import FTmap
from pystampas.trigger import trigger_2det_type, trigger_3det_type

cluster_type = np.dtype(
    [
        ("t_start", np.float64),
        ("t_end", np.float64),
        ("fmin", np.float64),
        ("fmax", np.float64),
        ("npix", np.int32),
        ("energy", np.float64),
        ("snrfrac1", np.float64),
        ("tf_ratio", np.float64),
        ("halfduration", np.float64),
        ("file", "U120"),
        ("SNR", np.float64),
    ]
)


def merge_triggers(triggers_dir, thr=np.NINF, statistic="p_lambda"):
    """Merge all trigger files in a directory into a single trigger array.

    Triggers are represented by a numpy structured array which contains relevant informations
    (p_lambda, snr, time, duration, frequency, etc).

    Parameters
    ----------
    triggers_dir : str
        Path to triggers directory (output of STAGE2 dag).

    thr : float, optional
        Threshold on ranking statistic to save .

    statistic: str, optional
        Ranking statistic to use. Default is p_lambda.

    Returns
    -------
    all_triggers : [trigger_type]
        Array containing triggers caracteristics.
    """

    trigger_files = glob.glob(triggers_dir + "/trigger*")
    logger.info(str(len(trigger_files)) + "files to read")

    trigger_example = np.load(trigger_files[0])
    estimated_n_triggers = len(trigger_example) * len(trigger_files)
    logger.info("Estimated " + str(estimated_n_triggers) + " triggers to read")
    if estimated_n_triggers > 1e6:
        logger.warning(
            "High number of background triggers to read. This could take time or even saturate the RAM. \
                       Consider setting a minimal threshold on the ranking statistic to read triggers with the --threshold argument."
        )

    trigger_dtype = (
        trigger_example.dtype
    )  # Assume that all trigger files has the same dtype, which should be the case

    all_triggers = np.empty(0, dtype=trigger_dtype)

    # TODO: improve that loop with something more memory-efficient
    for f in tqdm(trigger_files):
        try:
            triggers = np.load(f)
        except Exception as e:
            logger.error("Error occured when reading file " + f + " :")
            print(e)

        # Select only triggers with p_lambda above threshold
        if type(thr) == int or type(thr) == float:
            stat = triggers[statistic]
            mask = stat >= thr
            triggers = triggers[mask]

        all_triggers = np.append(all_triggers, triggers)
    return all_triggers


def merge_stage1_clusters(stage1_dir, ifo):
    """
    Locate clusters extracted during STAGE 1 for a given detector
    and compute their main characteristics.

    Parameters
    ----------
    stage1_dir : str
        Path to directory containing the output of the STAGE1 dag.
    ifo : str
        Name of the detector.

    Returns
    -------
    all_clusters : numpy structured array
        Array containing the characteristics of each cluster extracted.
    """

    cluster_dir = stage1_dir + "/" + ifo
    all_clusters = np.empty(0, dtype=cluster_type)

    # Loop over all reconstructed clusters
    windows = os.listdir(cluster_dir)
    logger.info(str(len(windows)) + " windows contain at least one cluster.")

    for i, w in tqdm(enumerate(windows)):
        cluster_files = glob.glob(cluster_dir + "/" + w + "/cluster*")

        for f in cluster_files:
            try:
                cluster = FTmap.load(f)
                seeds = cluster.abs().value.flatten()

                npix = max(len(seeds[seeds > 0]), 1)
                energy = np.sum(seeds**2)
                Lambda = energy / np.sqrt(npix)

                # Compute SNRfrac
                frac = np.sum(cluster.abs().value, axis=1) / np.sum(cluster.abs().value)
                frac = np.sort(frac)
                snrfrac = np.sum(frac[-1:])

                # Compute half duration (duration that contains 50% of the total energy)
                frac = np.sum(cluster.abs().value, axis=1) / np.sum(cluster.abs().value)
                pix50 = np.argmin(0.5 - np.cumsum(frac))
                pix50 = len(cluster.times.value) - pix50
                t50 = pix50 * cluster.dt.value

                tf_ratio = (cluster.yspan[1] - cluster.yspan[0]) / (
                    cluster.xspan[1] - cluster.xspan[0]
                )
                cluster_descr = (
                    cluster.xspan[0],
                    cluster.xspan[1],
                    cluster.yspan[0],
                    cluster.yspan[1],
                    npix,
                    energy,
                    snrfrac,
                    tf_ratio,
                    t50,
                    f,
                    Lambda,
                )
                cl = np.array([cluster_descr], dtype=cluster_type)

                all_clusters = np.append(all_clusters, cl)
            except Exception as e:
                logger.error("error when reading file " + f)
                print(e)
                continue

    return all_clusters


def remove_double_clusters(clusters):
    """Remove clusters that appear twice or more (because of windows overlap)."""

    times = np.column_stack((clusters["t_start"], clusters["t_end"]))
    _, u = np.unique(times, axis=0, return_index=True)

    clusters = clusters[u]
    return clusters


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


def compute_fap(triggers, far_of_plambda, lifetime, statistic="p_lambda"):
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
    # triggers.reset_index(drop=True, inplace=True)
    if len(triggers) > n:
        idx = (-statistic).argsort()[:n]
        loudest_triggers = triggers[idx]
    else:
        idx = (-statistic).argsort()
        loudest_triggers = triggers[idx]

    idx2 = np.argsort(-statistic)
    # loudest_triggers.reset_index(drop=True, inplace=True)
    #    loudest_triggers = loudest_triggers.loc[idx2]
    return loudest_triggers
