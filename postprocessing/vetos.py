#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Definition of post-processing vetos."""

import numpy as np
from gwpy.segments import Segment, SegmentList
from loguru import logger


def rescale_low_frequency_triggers(triggers, freq, value, statistic="p_lambda"):
    """
    Rescale the detection statistic of low frequency triggers.

    Parameters
    ----------
    triggers : numpy structured array
        List of triggers.
    freq : float
        Frequency boundary.
    statistic : str, optional
        Detection statistic to rescale. The default is "p_lambda".

    Returns
    -------
    None.

    """
    f_central = (triggers["fmin"] + triggers["fmax"]) / 2
    mask_lowfreq = f_central < freq

    stat_max_lowfreq = np.max(triggers[statistic][mask_lowfreq])
    logger.debug(
        "Max " + statistic + " below " + str(freq) + " Hz = " + str(stat_max_lowfreq)
    )

    stat_max_highfreq = np.max(triggers[statistic][~mask_lowfreq])
    logger.debug(
        "Max " + statistic + " above " + str(freq) + " Hz = " + str(stat_max_highfreq)
    )

    logger.debug(
        "Rescale statistic of triggers below " + str(freq) + " Hz by " + str(value)
    )
    triggers[statistic][mask_lowfreq] -= value
    new_stat_max_lowfreq = np.max(triggers[statistic][mask_lowfreq])

    logger.debug(
        "New max "
        + statistic
        + " below "
        + str(freq)
        + " Hz = "
        + str(new_stat_max_lowfreq)
    )


def remove_bkg_triggers(triggers, bkg_triggers):
    """
    Remove triggers from the 'triggers' list that are also found in the 'bkg_triggers' list.

    Used in injections post-processing to remove triggers that have also been
    found in the 'dry run'.

    Parameters
    ----------
    triggers : numpy structured array
        List of triggers to analyze.
    bkg_triggers : numpy structured array
        List of background triggers to be compared with the other list.

    Returns
    -------
    surviving_triggers : numpy structured array
        List of triggers that are not found in the list of background triggers.
    """
    t_start = triggers["start1"]
    dur = triggers["duration"]
    fmin = triggers["fmin"]
    fmax = triggers["fmax"]

    t_start2 = bkg_triggers["start1"]
    dur2 = bkg_triggers["duration"]
    fmin2 = bkg_triggers["fmin"]
    fmax2 = bkg_triggers["fmax"]

    list1 = np.column_stack((t_start, dur, fmin, fmax))
    list2 = np.column_stack((t_start2, dur2, fmin2, fmax2))

    good_triggers_index = []

    for i, l1 in enumerate(list1):
        if l1.tolist() not in list2.tolist():
            good_triggers_index.append(i)

    good_triggers_index = np.array(good_triggers_index)
    if len(good_triggers_index) > 0:
        surviving_triggers = triggers[good_triggers_index]
    else:
        surviving_triggers = np.zeros(0, dtype=triggers.dtype)
    #    surviving_triggers = triggers[good_triggers_index]

    # DEBUG:
    print("Number of triggers in dry run: " + str(len(bkg_triggers)))
    print("Number of triggers in inj run: " + str(len(triggers)))
    print("Number of trigger surviving; " + str(len(surviving_triggers)))
    return surviving_triggers


def apply_minDuration(triggers, thr):
    """
    Apply veto based on the minimal duration of triggers

    Parameters
    ----------
    triggers : numpy structured array
        List of triggers.
    thr : float
        Threshold on R to remove triggers.

    Returns
    -------
    surviving_triggers : numpy structured array
        List of triggers with R and 1 / R lower than threshold.

    """

    pass_veto = triggers["duration"] >= thr
    surviving_triggers = triggers[pass_veto]

    return surviving_triggers


def apply_maxAutopower(triggers, thr):
    """
    Apply veto based on the maximal autopower in each detector.


    Parameters
    ----------
    triggers : numpy structured array
        List of triggers.
    thr : float
        Threshold on R to remove triggers.

    Returns
    -------
    surviving_triggers : numpy structured array
        List of triggers with R and 1 / R lower than threshold.
    """

    pass_veto = (triggers["snr1"] <= thr) & (triggers["snr2"] <= thr)
    surviving_triggers = triggers[pass_veto]

    return surviving_triggers


def apply_Rveto(triggers, thr):
    """
    Apply veto based on energy balance between detectors.

    The quantity R = snr1 / snr2 compares the incoherent SNR of the trigger in the two detectors.
    A value R >> 1 or R << 1 is characteristic of a noise event happening in only one detector.

    Parameters
    ----------
    triggers : numpy structured array
        List of triggers.
    thr : float
        Threshold on R to remove triggers.

    Returns
    -------
    surviving_triggers : numpy structured array
        List of triggers with R and 1 / R lower than threshold.
    """
    # Rveto only works for 2 detectors for now

    ratio = triggers["snr1"] / triggers["snr2"]
    pass_veto = (ratio <= thr) & (ratio >= 1 / thr)

    surviving_triggers = triggers[pass_veto]

    return surviving_triggers


def remove_frequency(triggers, freq, df=5):
    """
    Remove triggers with a given mean frequency.

    The mean frequency is defined as (fmin + fmax) / 2. A tolerance of +/- 5 Hz is taken, e.g if
    freq = 500, a trigger with mean frequency of 495 will be removed.

    Parameters
    ----------
    triggers : numpy structured array
        List of triggers.
    freq : float
        Frequency to remove.
    df : float, optional
        Remove triggers with central freqbetween (freq - df) and (freq + df).

    Returns
    -------
    surviving_triggers : numpy structured array
        List of surviving triggers.
    """
    fmean = 0.5 * (triggers["fmin"] + triggers["fmax"])
    mask = (fmean <= freq - df) | (fmean >= freq + df)
    surviving_triggers = triggers[mask]

    return surviving_triggers


def remove_time_segment(triggers, seg_start, seg_end):
    """
    Remove triggers which overlap with a given time segment.
    """

    t_start_ifo1 = triggers["start1"]
    t_start_ifo2 = triggers["start2"]
    t_end_ifo1 = triggers["start1"] + triggers["duration"]
    t_end_ifo2 = triggers["start2"] + triggers["duration"]

    mask1 = (t_start_ifo1 < seg_start) | (t_end_ifo1 > seg_end)
    mask2 = (t_start_ifo2 < seg_start) | (t_end_ifo2 > seg_end)
    mask = mask1 & mask2
    surviving_triggers = triggers[mask]
    return surviving_triggers


def apply_SNRfrac(triggers, thr):
    """
    Remove triggers with SNRfrac higher than a given threshold .

    The quantity SNRfrac is the fraction of the total SNR contained in a single time bin.
    A high value of SNRfrac is characteristic of the morphology of a glitch

    Parameters
    ----------
    triggers : numpy structured array
        List of triggers.
    thr : float
        Threshold on SNRfrac to remove triggers.

    Returns
    -------
    surviving_triggers : numpy structured array
        List of triggers with SNRfrac lower than threshold in every detector.

    Note
    ----
    SNRfrac is computed from single-dector statistic, so there is one different value for each
    detector (snrfrac1, snrfrac2...).
    """
    # if "snrfrac3" in triggers.dtype.fields:
    #    pass_veto = (
    #        (triggers["snrfrac1"] <= thr)
    #        & (triggers["snrfrac2"] <= thr)
    #        & (triggers["snrfrac3"] <= thr)
    #    )
    # elif "snrfrac2" in triggers.dtype.fields:
    #    pass_veto = (triggers["snrfrac1"] <= thr) & (triggers["snrfrac2"] <= thr)
    # else:
    pass_veto = triggers["snrfrac1"] <= thr
    surviving_triggers = triggers[pass_veto]

    return surviving_triggers


def apply_DQveto(triggers, ifo, DQ_file):
    """
    Remove triggers that are coincident with segments flagged by data quality vetos.

    Parameters
    ----------
    triggers : numpy structured array
        List of triggers.
    ifo : str
        Detector from which the initial cluster has been extracted.
    DQ_file : str
        Path to file containing the list of vetoed segments.

    Returns
    -------
    surviving_triggers : numpy structured array
        List of triggers that do not overlap a vetoed segment.

    Note
    ----
    The files containing the list of vetoed segments should be generated beforehand by the user.
    """
    bad_segments = SegmentList.read(DQ_file)
    index_bad_triggers = []
    index_good_triggers = []
    for i, tr in enumerate(triggers):
        if ifo == tr["ifo1"]:
            start = tr["start1"]
        elif ifo == tr["ifo2"]:
            start = tr["start2"]
        elif ifo == tr["ifo3"]:
            start = tr["start3"]

        seg = Segment(start, start + tr["duration"])

        if bad_segments.intersects_segment(seg):
            index_bad_triggers.append(i)
        else:
            index_good_triggers.append(i)

    surviving_triggers = triggers[index_good_triggers]
    return surviving_triggers


def apply_CutLowFreq(triggers, fmin):
    """
    Remove triggers with mean frequency lower than a given threshold.

    Parameters
    ----------
    triggers : numpy structured array
        List of triggers.
    fmin : float
        Minimal mean frequency of triggers.

    Returns
    -------
    surviving_triggers : numpy structured array
        List of triggers with mean frequency higher than fmin.
    """
    mean_frequency = 0.5 * (triggers["fmin"] + triggers["fmax"])
    pass_veto = mean_frequency > fmin
    surviving_triggers = triggers[pass_veto]
    return surviving_triggers
