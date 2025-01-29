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

    Triggers are represented by a numpy structured array which contains relevant information
    (p_lambda, snr, time, duration, frequency, etc).

    Parameters
    ----------
    triggers_dir : str
        Path to triggers directory (output of STAGE2 dag).
    thr : float, optional
        Threshold on ranking statistic to save. Default is -inf (no threshold).
    statistic : str, optional
        Ranking statistic to use for filtering. Default is p_lambda.

    Returns
    -------
    all_triggers : numpy.ndarray
        Structured array containing trigger characteristics.

    Raises
    ------
    ValueError
        If the specified statistic is not found in the trigger data.
    """
    trigger_files = glob.glob(triggers_dir + "/trigger*")
    logger.info(f"{len(trigger_files)} files to read")

    # Load an example file to determine the dtype and validate the statistic
    trigger_example = np.load(trigger_files[0])
    if statistic not in trigger_example.dtype.names:
        raise ValueError(f"Statistic '{statistic}' not found in trigger data.")


    # Use a list for intermediate storage to improve memory efficiency
    all_triggers_list = []

    for f in tqdm(trigger_files):
        try:
            triggers = np.load(f)
            if isinstance(thr, (int, float)):
                stat = triggers[statistic]
                mask = stat >= thr
                triggers = triggers[mask]
            all_triggers_list.append(triggers)
        except Exception as e:
            logger.error(f"Error occurred when reading file {f}: {e}")

    # Concatenate all triggers into a single array
    all_triggers = (
        np.concatenate(all_triggers_list)
        if all_triggers_list
        else np.empty(0, dtype=trigger_example.dtype)
    )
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


def remove_double_clusters(
    clusters, time_overlap_threshold=0.9, freq_overlap_threshold=0.9
):
    """
    Remove clusters that appear twice or more based on significant overlap in time and frequency,
    keeping the most energetic/most significant trigger.

    Clusters may appear in double because consecutive windows can overlap.

    Function by Hugo Einsle.

    Parameters
    ----------
    clusters : numpy structured array
        List of clusters
    time_overlap_treshold : float
        Remove triggers that overlap by more than this fraction in time. Default is 0.9.
    freq_overlap_treshold : float
            Remove triggers that overlap by more than this fraction in frequency. Default is 0.9.

    Note
    ----
    This function is meant to be used during stage 1 post-processing.
    """
    times = np.column_stack((clusters["t_start"], clusters["t_end"]))
    freqs = np.column_stack((clusters["fmin"], clusters["fmax"]))
    energies = clusters["energy"]

    # Create an array to mark clusters to keep
    keep = np.ones(len(clusters), dtype=bool)

    for i in range(len(clusters)):
        if not keep[i]:
            continue
        for j in range(i + 1, len(clusters)):
            # Check for time overlap
            time_overlap_start = max(times[i, 0], times[j, 0])
            time_overlap_end = min(times[i, 1], times[j, 1])
            time_overlap_duration = time_overlap_end - time_overlap_start

            # Check for frequency overlap
            freq_overlap_start = max(freqs[i, 0], freqs[j, 0])
            freq_overlap_end = min(freqs[i, 1], freqs[j, 1])
            freq_overlap_duration = freq_overlap_end - freq_overlap_start

            # Determine the shorter time duration of the two clusters
            shorter_time_duration = min(
                times[i, 1] - times[i, 0], times[j, 1] - times[j, 0]
            )
            # Determine the shorter frequency range of the two clusters
            shorter_freq_range = min(
                freqs[i, 1] - freqs[i, 0], freqs[j, 1] - freqs[j, 0]
            )

            # If there's significant overlap in both time and frequency, compare the energy to decide which cluster to remove
            if (
                time_overlap_duration > time_overlap_threshold * shorter_time_duration
                and freq_overlap_duration > freq_overlap_threshold * shorter_freq_range
            ):
                if energies[i] < energies[j]:
                    keep[i] = False
                    break  # Exit the inner loop since the current cluster i is marked for removal
                else:
                    keep[j] = False

    return clusters[keep]


def remove_double_triggers(
    triggers,
    time_overlap_threshold=0.9,
    freq_overlap_threshold=0.9,
    statistic="p_lambda",
):
    """
    Remove triggers that appear twice or more based on significant overlap in time and frequency,
    keeping the most energetic/most significant trigger.

    Several triggers may overlap for example when the same signal has generated a cluster in different detectors.

    Function by Hugo Einsle.

    Parameters
    ----------
    triggers : numpy structured array
        List of triggers
    time_overlap_treshold : float
        Remove triggers that overlap by more than this fraction in time. Default is 0.9.
    freq_overlap_treshold : float
            Remove triggers that overlap by more than this fraction in frequency. Default is 0.9.
    statistic : str
        Detection statistic to select the loudest trigger. Default is p_lambda.

    Note
    ----
    This function is meant to be used during stage 2 post-processing
    """

    times = np.column_stack(
        (triggers["start1"], triggers["start1"] + triggers["duration"])
    )
    freqs = np.column_stack((triggers["fmin"], triggers["fmax"]))
    energies = triggers[statistic]

    # Create an array to mark clusters to keep
    keep = np.ones(len(triggers), dtype=bool)

    for i in tqdm(range(len(triggers))):
        if not keep[i]:
            continue
        for j in range(i + 1, len(triggers)):
            # Check for time overlap
            time_overlap_start = max(times[i, 0], times[j, 0])
            time_overlap_end = min(times[i, 1], times[j, 1])
            time_overlap_duration = time_overlap_end - time_overlap_start

            # Check for frequency overlap
            freq_overlap_start = max(freqs[i, 0], freqs[j, 0])
            freq_overlap_end = min(freqs[i, 1], freqs[j, 1])
            freq_overlap_duration = freq_overlap_end - freq_overlap_start

            # Determine the shorter time duration of the two clusters
            shorter_time_duration = min(
                times[i, 1] - times[i, 0], times[j, 1] - times[j, 0]
            )
            # Determine the shorter frequency range of the two clusters
            shorter_freq_range = min(
                freqs[i, 1] - freqs[i, 0], freqs[j, 1] - freqs[j, 0]
            )

            # If there's significant overlap in both time and frequency, compare the energy to decide which cluster to remove
            if (
                time_overlap_duration > time_overlap_threshold * shorter_time_duration
                and freq_overlap_duration > freq_overlap_threshold * shorter_freq_range
            ):
                if energies[i] < energies[j]:
                    keep[i] = False
                    break  # Exit the inner loop since the current cluster i is marked for removal
                else:
                    keep[j] = False

    return triggers[keep]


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


def compute_far_with_errorbar(statistic, lifetime=1):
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
    error: [float]
        Error bar on the FAR estimation assuming a Poisson distribution
    """
    statistic[np.where(np.isnan(statistic))] = 0.0
    n = len(statistic)
    sorted_stat = np.sort(statistic)
    cumulative_dist = np.array(range(n))
    inverse_cumulative_dist = np.max(cumulative_dist) - cumulative_dist + 1

    far = inverse_cumulative_dist / lifetime
    error = far / np.sqrt(inverse_cumulative_dist)

    return sorted_stat, far, error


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

def get_loudest_unique_triggers(triggers, n, statistic='p_lambda'):
    """Return the n loudest triggers from a list of triggers, considering only
    the most significant trigger from a time-shifted family originating from one cluster.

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

    stat = triggers[statistic]
    unique_triggers, unique_indices, inverse_indices = np.unique(triggers["start1"], return_index=True, return_inverse=True)
    max_stat = np.zeros_like(unique_triggers, dtype=stat.dtype)
    np.maximum.at(max_stat, inverse_indices, stat)
    final_indices = np.zeros(len(unique_triggers), dtype=int)
    for i, ux in enumerate(unique_triggers):
        mask = triggers['start1'] == ux
        final_indices[i] = np.where(mask)[0][np.argmax(stat[mask])]

    triggers_unique = triggers[final_indices]
    stat_unique = triggers_unique[statistic]

    # Select loudest triggers and sort them in decreasing order
    # triggers.reset_index(drop=True, inplace=True)
    if len(triggers_unique) > n:
        idx = (-stat_unique).argsort()[:n]
        loudest_triggers = triggers_unique[idx]
    else:
        idx = (-stat_unique).argsort()
        loudest_triggers = triggers_unique[idx]

    # loudest_triggers.reset_index(drop=True, inplace=True)
    #    loudest_triggers = loudest_triggers.loc[idx2]
    return loudest_triggers