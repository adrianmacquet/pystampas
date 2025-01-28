#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""This module contains small utility functions to be called by command-line, to generate quick ftmaps or psds for example"""

import os
import numpy as np

from loguru import logger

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
    fig.suptitle("PSD " + ifo + " " + format(t_start, ".0f") + "-" + format(t_end, ".0f"))
    fig.savefig(filename + ".png")
    fig.text(0.2, 0.7, "BNS range: " + format(bns_range, ".0f") + " Mpc")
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
    
    freq_range = (freqs>=fmin)&(freqs<fmax)
    
    integral = np.trapz(freqs[freq_range]**(-7/3) / psd[freq_range], x=freqs[freq_range])**(1/2)
    bns_range = 1.016e-20 * integral
    
    return bns_range


##### NOT UP TO DATE ######
# def build_coherent_ftmap(ifo1, ifo2, t_start, t_end, ra, dec):
#     """Build a coherent multi-resolution ft-map.

#     Use unpolarized filter.

#     Parameters
#     ----------
#     ifo1 : str
#         Detector name
#     ifo2 : str
#         Detector name
#     t_start : float
#         GPS start time
#     t_end : float
#         GPS end time
#     """

#     params = read_params('preproc')
#     ftmaps1 = preproc_for_one_window(ifo1, t_start, t_end, params)
#     ftmap1 = FTmap.concatenate(ftmaps1)
#     ftmaps2 = preproc_for_one_window(ifo2, t_start, t_end, params)
#     ftmap2 = FTmap.concatenate(ftmaps2)

#     det1 = Detector(ifo1)
#     det2 = Detector(ifo2)

#     t0 = np.mean(ftmap1.times.value)

#     ftmap_coherent = apply_unpolarized_filter(ftmap1, ftmap2, det1, det2, t0, ra, dec, return_ftmap=True)
#     ftmap_coherent = FTmap(ftmap_coherent)
#     os.makedirs('ftmaps', exist_ok=True)
#     filename = 'ftmaps/' + ifo1 + ifo2 + '-' + format(t_start, '.0f') + '-' + format(t_end, '.0f') + '.h5'
#     #plot_ftmap(ftmap_coherent, filename)
#     ftmap_coherent.save(filename)


# def inject(wvf, alpha, ifo, t_start):
#     """Visualize quickly an injection in a standard parameters ft-map.
#     Parameters
#     ----------
#     wvf : str
#         Waveform name
#     alpha : float
#         Amplitude factor
#     plot : bool, optional
#         Plot the resulting ft-map

#     Returns
#     -------
#     ftmap : gwpy.spectrogram.Spectrogram
#         Time-frequency map of noise data plus injection.
#     """

#     wvf_params = read_inj_params(wvf)
#     params = read_params('inj')

#     t_end = t_start + np.ceil(wvf_params['DURATION']) + 60.0

#     dt_max = np.max(params['DELTA_T'])
#     t_end = (t_end // dt_max) * dt_max + dt_max

#     params['DO_INJ'] = True
#     params['INJ']['WVF'] = wvf
#     params['INJ']['ALPHA'] = alpha
#     params['INJ']['START'] = t_start + 30.0
#     inj_params = generate_injection_parameters(params)
#     inj = Injection(inj_params)
#     ftmaps = preproc_for_one_window(ifo, t_start, t_end, params, inj)
#     ftmap = build_supermap(ftmaps)

#     ftmap = ftmap.crop_frequencies(wvf_params['FMIN'] - 20, wvf_params['FMAX'] + 20)

#     os.makedirs('ftmaps', exist_ok=True)
#     filename = 'ftmaps/' + wvf + '-' + str(alpha) + '-' + ifo + '-' + format(t_start, '.0f') + '-' \
#     + format(t_end, '.0f') + '.png'
#     plot_ftmap(ftmap, filename)


# def inject_coherently(wvf, alpha, ifo1, ifo2, t_start, ra, dec, iota, psi):

#     wvf_params = read_inj_params(wvf)
#     params = read_params('inj')

#     t_end = t_start + np.ceil(wvf_params['DURATION']) + 60.0

#     dt_max = np.max(params['DELTA_T'])
#     t_end = (t_end // dt_max) * dt_max + dt_max

#     params['DO_INJ'] = True
#     params['INJ']['WVF'] = wvf
#     params['INJ']['ALPHA'] = alpha
#     params['INJ']['START'] = t_start + 30.0
#     params['INJ']['RA'] = ra
#     params['INJ']['DEC'] = dec
#     params['INJ']['IOTA'] = iota
#     params['INJ']['PSI'] = psi

#     inj_params = generate_injection_parameters(params)
#     inj = Injection(inj_params)
#     ftmaps1 = preproc_for_one_window(ifo1, t_start, t_end, params, inj)
#     ftmaps2 = preproc_for_one_window(ifo2, t_start, t_end, params, inj)

#     ftmap1 = build_supermap(ftmaps1)
#     ftmap2 = build_supermap(ftmaps2)

#     ftmap1 = ftmap1.crop_frequencies(wvf_params['FMIN'] - 20, wvf_params['FMAX'] + 20)
#     ftmap2 = ftmap2.crop_frequencies(wvf_params['FMIN'] - 20, wvf_params['FMAX'] + 20)

#     det1 = Detector(ifo1)
#     det2 = Detector(ifo2)

#     ftmap_coherent = apply_polarized_filter(ftmap1, ftmap2, det1, det2, t_start + 30, ra, dec, iota, psi, return_ftmap=True)
#     snr_gamma, plambda, e1_0, e2_0 = apply_polarized_filter(ftmap1, ftmap2, det1, det2, t_start + 30, ra, dec, iota, psi)

#     print('Reconstructed SNR gamma : ' + format(snr_gamma, '.2f'))
#     print('Reconstructed p_lambda : ' + format(plambda, '.2f') + '\n')

#     # Test that signal reconstruction is OK by looping over phase factors

#     fmax = np.max(ftmap1.frequencies.value)
#     N_tries = 100
#     taus = np.linspace(0, 1 / fmax, N_tries)

#     snr_max = np.NINF
#     plambda_max = np.NINF
#     i=0
#     for tau in taus:
#         i+=1
#         snr, pl, e1_null, e2_null = compute_coherence_allsky(ftmap1, ftmap2, det1, det2, tau)

#         if snr > snr_max :
#             snr_max = snr
#             plambda_max = pl

#     print('Loop over 100 values of delay tau : ')
#     print('Reconstructed SNR gamma : ' + format(snr_max, '.2f'))
#     print('Reconstructed p_lambda : ' + format(plambda_max, '.2f') + '\n')

#     print('If everything is fine, the values should be close.')

#     os.makedirs('ftmaps', exist_ok=True)
#     filename = 'ftmaps/' + wvf + '-' + str(alpha) + '-' + ifo1 + ifo2 + '-' + format(t_start, '.0f') + '-' \
#     + format(t_end, '.0f') + '.png'
#     plot_ftmap(ftmap_coherent, filename)
