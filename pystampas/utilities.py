#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""This module contains small utility functions to be called by command-line, to generate quick ftmaps or psds for example"""

import os

import numpy as np
from loguru import logger
from scipy.interpolate import interp1d

from pystampas.ftmap import FTmap
from pystampas.injections import Injection, generate_injection_parameters
from pystampas.params import read_params
from pystampas.preproc import preproc_for_one_window
from pystampas.timedata import get_tsd


def build_ftmap(
    ifo,
    t_start,
    t_end,
    params_file,
    wvf=None,
    alpha=None,
    plot=True,
    output=None,
    freqs=None,
):
    """Build and plot a single-detector multi-resolution ft-map.

    A valid parameter file must be used. A waveform can be injected in the data.

    Parameters
    ----------
    ifo : str
        Detector name
    t_start : float
        GPS start time
    t_end : float
        GPS end time
    params_file : str
        Path to parameter file
    wvf : str, optional
        Waveform to inject. Default is None.
    alpha : float, optional
        Amplitude factor to rescale the waveform. Default is None.
    plot : bool, optional
        Save image of the ft-map in addition to npz. Default is True
    output : str, optional
        Path to output files. Default is 'ftmap/ifo_tstart_tend...'
    """
    logger.info(
        "Build ft-map for detector "
        + ifo
        + " and times "
        + str(t_start)
        + " to "
        + str(t_end)
        + "..."
    )
    params = read_params(params_file, check=False)
    params["SAVE_FTMAPS"] = False

    if wvf != None:
        params["DO_INJ"] = True
        params["INJ"]["START"] = t_start + 10
        params["INJ"]["WVF"] = wvf
        if alpha != None:
            params["INJ"]["ALPHA"] = alpha
        else:
            params["INJ"]["ALPHA"] = 1
        logger.info("Requested injection: " + wvf)
        inj_params = generate_injection_parameters(params)
        inj = Injection(inj_params)

    else:
        inj = None
        params["DO_INJ"] = False
    ftmaps = preproc_for_one_window(ifo, t_start, t_end, params, inj=inj)
    ftmap = FTmap.concatenate(ftmaps)

    # Manage output
    if output == None:
        os.makedirs("ftmaps", exist_ok=True)
        filename = "ftmaps/ftmap_" + ifo + "_" + str(t_start) + "_" + str(t_end)

    else:
        filename = output

    if plot == True:
        if freqs != None:
            ftmap = ftmap.crop_frequencies(freqs[0], freqs[1])
        plot_ftmap(ftmap, filename + ".png")

    # Save in npz format
    ftmap.save(filename)
    logger.success("Done building ft-map. Saved ft-map in " + filename + ".npz.")

    # Copy png file to public_html/
    if os.path.exists(params.get("HTML_DIR", None)):
        output_dir = params["HTML_DIR"] + "/ftmaps"
        os.makedirs(output_dir, exist_ok=True)
        os.popen("cp " + filename + ".png " + output_dir)
        logger.info("FT-map png saved in " + output_dir)

    return ftmaps


def build_coherent_ftmap(
    ifo1,
    ifo2,
    t_start,
    t_end,
    ra,
    dec,
    params_file,
    do_polar=False,
    iota=None,
    psi=None,
    wvf=None,
    alpha=None,
    plot=True,
    output=None,
    freqs=None,
):
    """Build and plot a coherent multi-resolution ft-map.

    A valid parameter file must be used. A waveform can be injected in the data.

    Parameters
    ----------
    ifo : str
        Detector name
    t_start : float
        GPS start time
    t_end : float
        GPS end time
    params_file : str
        Path to parameter file
    wvf : str, optional
        Waveform to inject. Default is None.
    alpha : float, optional
        Amplitude factor to rescale the waveform. Default is None.
    plot : bool, optional
        Save image of the ft-map in addition to npz. Default is True
    output : str, optional
        Path to output files. Default is 'ftmap/ifo_tstart_tend...'
    """
    logger.info(
        "Build ft-map for detectors "
        + ifo1
        + " "
        + ifo2
        + " and times "
        + str(t_start)
        + " to "
        + str(t_end)
        + "..."
    )
    params = read_params(params_file, check=False)
    params["SAVE_FTMAPS"] = False

    if wvf != None:
        params["DO_INJ"] = True
        params["INJ"]["START"] = t_start + 10
        params["INJ"]["WVF"] = wvf
        if alpha != None:
            params["INJ"]["ALPHA"] = alpha
        logger.info("Requested injection: " + wvf)
        inj_params = generate_injection_parameters(params)
        inj = Injection(inj_params)

    else:
        inj = None
        params["DO_INJ"] = False
    ftmaps1 = preproc_for_one_window(ifo1, t_start, t_end, params, inj=inj)
    ftmap1 = FTmap.concatenate(ftmaps1)
    ftmaps2 = preproc_for_one_window(ifo2, t_start, t_end, params, inj=inj)
    ftmap2 = FTmap.concatenate(ftmaps2)

    # Build coherent ftmap
    filter_params = {"RA": ra, "DEC": dec}
    filter_function = "unpolarized"
    if do_polar == True:
        logger.debug("Use poloarized filter.")
        filter_function = "polarized"
        filter_params["IOTA"] = iota
        filter_params["PSI"] = psi
    coherent_ftmap = ftmap1.cross_correlate(
        ftmap2, ifo1, ifo2, filter_function=filter_function, filter_params=filter_params
    )
    if output == None:
        os.makedirs("ftmaps", exist_ok=True)
        filename = "ftmaps/ftmap_" + ifo1 + ifo2 + "_" + str(t_start) + "_" + str(t_end)

    else:
        filename = output

    if plot == True:
        if freqs != None:
            coherent_ftmap = coherent_ftmap.crop_frequencies(freqs[0], freqs[1])
        plot_ftmap(coherent_ftmap, filename + ".png")
        logger.info("Saved ft-map png in " + filename + ".png.")

    # Save in npz format
    coherent_ftmap.save(filename)
    logger.success("Done building coherent ft-map.Saved ft-map in " + filename + ".h5.")

    # Copy png file to public_html/
    if os.path.exists(params.get("HTML_DIR", None)):
        output_dir = params["HTML_DIR"] + "/ftmaps"
        os.makedirs(output_dir, exist_ok=True)
        os.popen("cp " + filename + ".png " + output_dir)
        logger.info("FT-map png saved in " + output_dir)

    return coherent_ftmap


def plot_ftmap(ftmap, filename):
    """Plot a ftmap."""
    # fig1, ax = ftmap.abs().plot(norm='log')

    if ftmap.dtype == complex:
        fig, ax = ftmap.abs().plot(vmin=0, vmax=3)
    else:
        fig, ax = ftmap.plot(vmin=-2, vmax=2)
    # fig.colorbar()
    fig.savefig(filename)


def estimate_psd(ifo, t_start, t_end, params_file):
    """Estimate the one sided power spectral density over a chunk of data.

    Parameters
    ----------
    ifo : str
        Detector name
    t_start : float
        GPS start time
    t_end : float
        GPS end time
    params_file : str
        Path to parameter file

    Notes
    -----
    The PSD is estimated using Welch's method with 1.0s time-segments and 50% overlap.
    """

    logger.info(
        "Build PSD for detector "
        + ifo
        + " and times "
        + str(t_start)
        + " to "
        + str(t_end)
        + "..."
    )
    params = read_params(params_file, check=False)
    params["SAVE_FTMAPS"] = False

    tsd, _ = get_tsd(ifo, t_start, t_end, params)
    psd = tsd.psd(fftlength=1.0)

    bns_range = compute_BNS_range(psd.frequencies.value, psd.value, fmin=15)
    logger.info("BNS range: " + format(bns_range, ".0f") + " Mpc.")

    os.makedirs("psds", exist_ok=True)
    filename = "psds/ftmap_" + ifo + "_" + str(t_start) + "_" + str(t_end)

    fig = psd.plot(xlim=(20, 2000))
    fig.suptitle(
        "PSD " + ifo + " " + format(t_start, ".0f") + "-" + format(t_end, ".0f")
    )
    fig.text(0.2, 0.7, "BNS range: " + format(bns_range, ".0f") + " Mpc")
    fig.savefig(filename + ".png")
    logger.info("Saved PSD plot in " + filename + ".png.")

    psd.write(filename + ".txt")
    logger.info("Saved PSD data in " + filename + ".txt.")

    # Copy png file to public_html/
    if os.path.exists(params.get("HTML_DIR", None)):
        output_dir = params["HTML_DIR"] + "/psd"
        os.makedirs(output_dir, exist_ok=True)
        os.popen("cp " + filename + ".png " + output_dir)
        logger.info("PSD plot saved in " + output_dir)


def compute_BNS_range(freqs, psd, fmin=None, fmax=None):
    """
    Compute BNS range for a given PSD as defined in Eq. 1 of the GWTC-4 introduction paper.

    Parameters
    ----------
    freqs : [float]
        Frequency array.
    psd : [float]
        PSD array.
    fmin : float, optional
        Minimal frequency. The default is None.
    fmax : float, optional
        Maximal frequency. The default is None.

    Returns
    -------
    bns_range : float
        BNS range.

    """

    if fmin == None:
        fmin = max(np.min(freqs), 1)
    if fmax == None:
        fmax = np.max(freqs)

    freq_range = (freqs >= fmin) & (freqs < fmax)

    integral = np.trapz(
        freqs[freq_range] ** (-7 / 3) / psd[freq_range], x=freqs[freq_range]
    ) ** (1 / 2)
    bns_range = 1.016e-20 * integral

    return bns_range


def compute_detection_volume(dist, eff, err, kind="quadratic"):
    """
    Compute the detection volume V defined as
    V = 4 pi integral(r^2 efficiency(r) dr) by interpolating the efficiency curve

    Parameters
    ----------
    dist : [float]
        Sampled distances [Mpc].
    eff : [float]
        Detection efficiency.
    err : [float]
        Uncertainty of detection efficiency.
    kind : str, optional
        Interpolation method. The default is 'quadratic'.

    Returns
    -------
    volume : float
        Detection volume [Mpc^3].
    volume_min : float
        Minimal detection volume [Mpc^3].
    volume_min : float
        Maximal detection volume [Mpc^3].

    """

    if np.min(eff) > 0:
        logger.warning(
            "Warning: minimal efficiency is not 0. Detection efficiency may not be correctly sampled."
        )

    if np.max(eff) < 0:
        logger.warning(
            "Warning: minimal efficiency is not 0. Detection efficiency may not be correctly sampled."
        )

    l_dist_min = np.min(np.log10(dist))
    l_dist_max = np.max(np.log10(dist))

    x_array = np.logspace(l_dist_min, l_dist_max, 100)

    eff_of_dist_mean = interp1d(
        np.log10(dist), eff, kind=kind, bounds_error=False, fill_value=0
    )
    y_interp_mean = eff_of_dist_mean(np.log10(x_array))
    eff_of_dist_min = interp1d(
        np.log10(dist), eff - err, kind=kind, bounds_error=False, fill_value=0
    )
    y_interp_min = eff_of_dist_min(np.log10(x_array))
    eff_of_dist_max = interp1d(
        np.log10(dist), eff + err, kind=kind, bounds_error=False, fill_value=0
    )
    y_interp_max = eff_of_dist_max(np.log10(x_array))

    y_interp_min = np.clip(y_interp_min, 0, 1)
    y_interp_mean = np.clip(y_interp_mean, 0, 1)
    y_interp_max = np.clip(y_interp_max, 0, 1)

    volume = 0
    volume_min = 0
    volume_max = 0

    for i in range(len(x_array) - 1):
        dx = x_array[i + 1] - x_array[i]

        val_mean = 4 * np.pi * x_array[i] ** 2 * y_interp_mean[i]
        val_min = 4 * np.pi * x_array[i] ** 2 * y_interp_min[i]
        val_max = 4 * np.pi * x_array[i] ** 2 * y_interp_max[i]

        volume += val_mean * dx
        volume_min += val_min * dx
        volume_max += val_max * dx

    return volume, volume_min, volume_max
