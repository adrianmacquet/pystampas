#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
This module contains functions dedicated to find, read, and pre-process strain
time series.

Time-Series are represented in PySTAMPAS by gwpy.timeseries.TimeSeries objects.
"""

import os
import sys

import numpy as np
from gwpy.timeseries import TimeSeries
from loguru import logger
from pycbc.filter import matched_filter as mf
from scipy.fftpack import ifft
from scipy.interpolate import interp1d

from pystampas.params import read_yaml


def get_tsd(det, start, stop, params, inj=None, offset=0, event_id=None):
    """Return a time-series corresponding to the specified parameters.

    Parameters
    ----------
    det : str
        Name of the detector [H1 / L1 / V1].
    start : float
        start GPS time.
    stop : float
        end GPS time.
    params : dict
        Dictionary of parameters.
    inj : pystampas.injections.Injection, optional
        Injection object.

    Return
    -------
    tsd : gwpy.timeseries.TimeSeries
        Requested time-series.
    gates : gwpy.segments.SegmentList
        List of gated segments (if any)
    """

    logger.info(
        "Get time series for ifo "
        + det
        + " and times ["
        + str(start)
        + " "
        + str(stop)
        + "..."
    )
    # Get raw data
    if params.get("DO_MC", False) == True or params.get("DATA_TYPE", None) == "MC":
        logger.debug("Generate simulated Gaussian noise...")
        tsd = get_simulated_data(det, start + offset, stop + offset, params)
        tsd.t0 = start

    else:
        logger.debug("Read real data")
        tsd = get_real_data(det, start + offset, stop + offset, params)
        tsd.t0 = start

    # Do injection
    if params.get("DO_INJ", False) == True:
        tsd = do_injection(tsd, det, inj, event_id)

    # Do HP filter
    if params.get("DO_HP", False) == True:
        logger.debug("Apply high pass filter")
        tsd = tsd.highpass(params["HP_FREQ"], gpass=0.1)

        hp_buffer = params.get("HP_BUFFER", 2)
        if params.get("HP_BUFFER", 2) > 0:
            tsd = tsd.crop(tsd.t0.value + hp_buffer)
            logger.debug(
                "Removed first " + format(hp_buffer, ".1f") + "s of the time series."
            )
    # Do Gating (remove peaks in timeseries)
    gates = []
    if params.get("DO_GATING", False) == True:
        logger.debug("Apply gating")
        for _ in range(params.get("GATING_N", 1)):
            gates = tsd.find_gates(threshold=params["GATING_THR"])
            print("Number of gates: " + format(len(gates), "d"))
            tsd = tsd.gate(threshold=params["GATING_THR"])

    # Save PSD if requested
    if params.get("SAVE_PSD", False) == True:
        psd = tsd.psd(1.0)
        save_dir = params.get("PSD_DIR", "psds")
        os.makedirs(save_dir, exist_ok=True)
        filename = (
            save_dir
            + "/psd_"
            + det
            + "_"
            + format(start, ".0f")
            + "_"
            + format(stop, ".0f")
            + ".h5"
        )
        try:
            psd.write(filename)
        except:
            pass

    return tsd, gates


def read_data_from_file(fname, params, start, stop):
    tsd = TimeSeries.read(fname)
    tsd = tsd.resample(params["SAMPLE_RATE"])
    tsd = tsd.crop(start, stop)

    return tsd


def do_injection(tsd, ifo, inj, event_id=None):
    """Inject a waveform in a time series.

    Compute the detector's response to a given injection and inject it in the time series.
    In addition, the matched filter SNRs are also computed.

    Parameters
    ----------
    tsd : gwpy.timeseries.TimeSeries
        original time series
    ifo : str
        detector name
    inj : pystampas.injections.Injection
        Injection object.

    Returns
    -------
    tsd : TimeSeries
        new TimeSeries object with waveform injected
    """

    if inj.alpha == 0:
        logger.debug("Dry run (alpha=0): do not inject signal.")
        inj.snr[ifo] = 0
        inj.snr_characteristic[ifo] = 0
        return tsd

    psd = tsd.psd(1.0)

    # Generate injection strain amplitude in the detector
    t_inj, h_inj = inj.generate_time_series(ifo, event_id)
    # tsd_temp= TimeSeries(h_inj, t0=t_inj[0], sample_rate=4096)
    # tsd_temp.write('/home/adrian.macquet/public_html/tsd_before_interp.h5', path="ABSOLUTE")
    # Interpolate injection times with tsd times
    f = interp1d(t_inj, h_inj, bounds_error=False, fill_value=0)
    new_h = f(tsd.times.value)
    tsd_inj = TimeSeries(new_h, times=tsd.times.value)
    tsd_inj.override_unit(tsd.unit)
    # tsd_inj.write('/home/adrian.macquet/public_html/tsd_after_interp.h5', path='ABSOLUTE')
    tsd = tsd.inject(tsd_inj)
    logger.success("Waveform injected in " + ifo + " at GPS time " + str(t_inj[0]))

    # Compute matched filter SNR
    psd = psd.interpolate(tsd.sample_rate.value / tsd.size)
    snr = mf(
        tsd_inj.to_pycbc(), tsd.to_pycbc(), psd=psd.to_pycbc(), low_frequency_cutoff=22
    )
    snr_max = np.abs(snr.data)[0]

    snr_carac = mf(
        tsd_inj.to_pycbc(),
        tsd_inj.to_pycbc(),
        psd=psd.to_pycbc(),
        low_frequency_cutoff=22,
    )
    snr_max_carac = np.abs(snr_carac.data)[0]

    logger.info("Nominal matched filter SNR: " + format(snr_max_carac, ".2f"))
    logger.info("Effective matched filter SNR: " + format(snr_max, ".2f"))

    # Update SNR of injection
    if snr_max > inj.snr.get(ifo, 0):
        inj.snr[ifo] = snr_max
        inj.snr_characteristic[ifo] = snr_max_carac

    return tsd


def get_real_data(ifo, start, stop, p):
    """Read time domain data from frames or from GWOSC.

    Read data using the gwpy 'get', 'fetch_open_data' or 'read' methods and
    resample the time series to the requested sample rate.

    Parameters
    ----------
    ifo : str
        detector name
    start : float
        GPS start time
    stop : float
        GPS end time
    p : dict
        parameters dictionnary

    Returns
    -------
    resampled_psd : gwpy TimeSeries
        TimeSeries object containing the data resampled at required sample rate
    """

    # Standard way to specify data type to use
    if "DATA_TYPE" in p:
        data_type = p["DATA_TYPE"]
        if data_type == "private":
            # Get frames and channel name
            run_config = read_yaml(p["RUN_PARAMS_FILE"])
            run_config = run_config

            run = p["RUN"]
            calib = p["CALIBRATION"][ifo]
            frames_type = run_config[run][ifo][calib]["FRAMES"]
            channel = run_config[run][ifo][calib]["CHANNEL"]

            try:
                tsd = TimeSeries.get(
                    channel,
                    start,
                    stop,
                    verbose=True,
                    allow_tape=True,
                    frametype=frames_type,
                )
            except:
                tsd = TimeSeries.fetch_open_data(ifo, start, stop)
                # tsd = TimeSeries.fetch(channel, start, stop, verbose=True)
            logger.success("Retrieved time series from frames.")

        elif data_type == "public":
            # Get public data from GWOSC
            tsd = TimeSeries.fetch_open_data(ifo, start, stop)
            logger.success("Retrieved time series from GWOSC.")

        elif data_type == "local":
            logger.debug("Attempt to read local data...")
            cache_file = p["LOCAL_DATA"][ifo]["CACHE_FILE"]
            channel = p["LOCAL_DATA"][ifo]["CHANNEL"]
            tsd = TimeSeries.read(cache_file, channel=channel, start=start, end=stop)
            logger.success(
                "Read local data from cache file "
                + cache_file
                + " and \
    channel "
                + channel
                + "."
            )

        else:
            logger.error("DATA_TYPE must be MC, public, private or local.")
            sys.exit(1)

    else:
        if p.get("USE_PUBLIC_DATA", False) == True:
            logger.warning(
                "The field USE_PUBLIC_DATA is deprecated. You should \
define DATA_TYPE to public in your parameters file instead."
            )
            tsd = TimeSeries.fetch_open_data(ifo, start, stop)
            logger.success("Retrieved time series from GWOSC.")
        else:
            logger.warning(
                "DATA_TYPE is not defined in the parameters file.\
The pipeline will attempt to read frame files specified in the run config file."
            )
            # Get frames and channel name
            run_config = read_yaml(p["RUN_PARAMS_FILE"])
            run_config = run_config

            run = p["RUN"]
            calib = p["CALIBRATION"][ifo]
            frames_type = run_config[run][ifo][calib]["FRAMES"]
            channel = run_config[run][ifo][calib]["CHANNEL"]

            try:
                tsd = TimeSeries.get(
                    channel,
                    start,
                    stop,
                    verbose=True,
                    allow_tape=True,
                    frametype=frames_type,
                )
            except:
                tsd = TimeSeries.fetch(channel, start, stop, verbose=True)
            logger.success("Retrieved time series from frames.")

    # Resample data to the required sample rate
    resampled_tsd = tsd.resample(p["SAMPLE_RATE"])

    return resampled_tsd


def get_simulated_data(det, start, stop, p):
    """Generates a TimeSeries of simulated data from a given psd.

    Parameters
    ----------
    det : 'str'
        detector name
    start, stop : 'float'
        start and end GPS times
    p : 'dict'
        parameters dictionnary

    Returns
    -------
    tsd : 'TimeSeries'
        TimeSeries object containing the simulated data
    """

    T = stop - start
    fs = p["SAMPLE_RATE"]
    psd_file = os.environ["STAMPASDIR"] + "/" + p["PSD_FILES"][det]
    psd = np.loadtxt(psd_file)

    h_t = generate_gaussian_noise(psd, T, fs)

    tsd = TimeSeries(h_t, t0=start, sample_rate=fs)
    logger.success("Generated Gaussian noise time series.")
    return tsd


def generate_gaussian_noise(psd, duration, sample_rate):
    """
    Generates a vector of colored gaussian noise with a given psd.

    Parameters
    ----------
    psd : '2D numpy array'
        psd array (frequencies = psd[:,0], psd = psd[:,1])
    duration : 'float'
        duration of the noise vector
    sample_rate : 'int'
        sample rate
    """

    import time

    t = 1000 * time.time()
    np.random.seed(int(t) % 2**32)

    freqs = psd[:, 0]
    psd = psd[:, 1]
    psd_of_f = interp1d(freqs, psd, bounds_error=False, fill_value="extrapolate")

    N = duration * sample_rate

    norm = np.sqrt(N * sample_rate / 2)

    if N % 2 == 0:
        N_freqs = int(N / 2 - 1)
    else:
        N_freqs = int((N - 1) / 2)

    df = 1 / duration
    f = np.arange(0, N_freqs, 1) * df
    psd_interp = psd_of_f(f)
    psd_interp[psd_interp < 0] = 0
    amp = np.sqrt(psd_interp) * norm
    real = np.sqrt(0.5) * amp * np.random.normal(size=N_freqs)
    imag = np.sqrt(0.5) * amp * np.random.normal(size=N_freqs)

    h_tilde = real + imag * 1j

    if N % 2 == 0:
        h_f = np.hstack((0, h_tilde, 0, np.flip(np.conj(h_tilde))))
    else:
        h_f = np.hstack((0, h_tilde, np.flip(np.conj(h_tilde))))

    data = np.real(ifft(h_f))

    h_f = np.fft.fft((data))
    psd_s = np.abs(h_f)[: int(len(h_f) / 2)] ** 2
    f = np.linspace(0, 2048, len(psd_s))
    return data


#######################
# DEPRECATED FUNCTIONS #
#######################


# def read_mock_data(ifo, start, stop, params):
#     """Read data from specified gwf frame files.
#     It is expected that the files are named following the convention
#     'L-L1_STRAIN-12820480-20480.gwf'.
#     """

#     path_to_data = params.get('MOCK_DATA_DIR', 'None')
#     if not os.path.exists(path_to_data):
#         print('Error: mock data directory does not exist.')
#         sys.exit(1)

#     ifo_site = ifo[0]
#     frame_files = glob.glob(path_to_data + '/' + ifo_site + '*')
#     good_files = np.empty(0)

#     for f in frame_files:

#         numbers = re.findall('[0-9]+', f)
#         gps_start = float(numbers[2])
#         gps_end = gps_start + float(numbers[3])
#         if gps_start < stop and gps_end > start:
#             good_files = np.append(good_files,f)

#     if len(good_files) == 0:
#         print('No data found')
#     else:
#         channel = ifo + ':STRAIN'
#         tsd = TimeSeries.read(good_files[0], channel)
#         tsd = tsd.crop(start, stop)

#     return tsd


# def load_data(det, n_tsd, start):
#
#    folder = '/home/adrian.macquet/o2-allsky/C02/STAMPAS2/stampas/tsd/'
#    ti = 1185580818 - 64.0
#    i = int((start - ti) / 528)
#
#    fname = folder + 'tsd_' + det + '_' + str(i) + '.dat'
#    data = np.loadtxt(fname)
#
#    tsd = TimeSeries(data[:,1], t0=start, sample_rate=4096)
#
#    return tsd
#
# def gaussian_noise(psd, duration, sample_rate):
#
#    N = int(duration * sample_rate)
#    freqs = psd[:,0]
#    asd = np.sqrt(psd[:,1])
#
#    asd_of_f = interp1d(freqs, asd, bounds_error=False, fill_value=0)
#
#
#    h_tilde = np.zeros(N, dtype=complex) + asd[10]
#
#    i = np.arange(1, int(N/2), 1)
#    x_i = i / duration
#    amp = asd_of_f(x_i)
#    #amp[x_i < freqs[0]] = 0
#    #amp[x_i > freqs[-1]] = 0
#
#    psd_pos = amp * np.exp(np.random.random() * 2 * np.pi * 1j)
#    psd_neg = np.flip(psd_pos)
#    h_tilde = np.hstack((0, psd_pos, 0, psd_neg))
#    h_t = np.fft.ifft(h_tilde)
#
#    print(len(x_i))
#
##    for i in range(1, int(N/2)):
##        x_i = i / duration
##        if x_i > freqs[0] and x_i < freqs[-1]:
##            amp = asd_of_f(x_i) #* np.random.normal()
##            h_tilde[i] = amp * np.exp(np.random.random() * 2 * np.pi * 1j)
##            h_tilde[-i] = np.conj(h_tilde[i])
#
#    h_t = np.fft.ifft(h_tilde)
#    h_f = np.fft.fft(np.real(h_t))
#    psd_s = np.abs(h_f)[:int(len(h_f)/2)]**2
#    f = np.linspace(0,2048,len(psd_s))
#
#    return f, psd_s
#
# def generate_gaussian_noise2(psd, duration, sample_rate):
#
#    freqs = psd[:,0]
#    psd = np.sqrt(psd[:,1])
#    psd_of_f = interp1d(freqs, psd, bounds_error=False, fill_value='extrapolate')
#
#    N = duration * sample_rate
#
#    time_data = np.random.normal(size=N)
#    freq_data = np.fft.fft(time_data) * np.sqrt(sample_rate)
#    f = np.linspace(0, 2048, int(N/2))
#
#    pos_psd = psd_of_f(f)
#    neg_psd = np.flip(pos_psd)
#    all_psd = np.hstack((pos_psd, neg_psd))
#
#    coloured_data = freq_data * all_psd
#    h_t = np.fft.ifft(coloured_data)
#
#    h_f = np.fft.fft((h_t))
#    psd_s = np.abs(h_f)[:int(len(h_f)/2)]**2
#    f = np.linspace(0,2048,len(psd_s))
#
#    return np.real(h_t)
