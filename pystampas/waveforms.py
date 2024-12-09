#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Contains function to manage and generate waveforms.
"""

import os
import sys

import numpy as np
import yaml
from gwpy.timeseries import TimeSeries
from loguru import logger
from pycbc.waveform import get_td_waveform

from pystampas.params import read_inj_params


def generate_waveform_on_the_fly(params):
    """Generate ad hoc waveform from parameters.

    Types of waveform currently implemented:
        - damped sine
        - Gaussian sine
        - half Gaussian sine
        - white noise burst

    Parameters
    ----------
    params : dict
        Dictionary containing waveform parameters.

    Returns
    -------
    h : 2d array of float
        hp and hx time series.

    """
    implemented_families = [
        "damped sine",
        "half sine Gaussian",
        "sine_Gaussian",
        "msmagnetar",
        "white_noise_burst",
        "CBC",
    ]

    if params["FAMILY"] not in implemented_families:
        logger.error(
            params["FAMILY"] + " is not a recognized family of on-the-fly waveforms."
        )
        logger.info("Recognized families: " + str(implemented_families))
        sys.exit(1)

    fs = params["FS"]

    # Check that sampling rate is consistent with the upper frequency of the waveform
    if fs <= 2 * params["FMAX"]:
        logger.error(
            "Max frequency of the waveform ("
            + str(params["FMAX"])
            + " Hz) is higher than the Nyquist frequency (requested sampling rate "
            + str(fs)
            + " Hz)"
        )
        sys.exit(1)

    if params["FAMILY"] == "damped sine":
        f0 = float(params["PARAMETERS"]["f0"])
        h0 = float(params["PARAMETERS"]["h0"])
        tau = float(params["PARAMETERS"]["tau"])

        _, hp, hx, _ = generate_damped_sine(tau, f0, h0, fs=fs, save=False)
        h = np.column_stack((hp, hx))

    elif params["FAMILY"] == "half sine Gaussian":
        f0 = float(params["PARAMETERS"]["f0"])
        h0 = float(params["PARAMETERS"]["h0"])
        tau = float(params["PARAMETERS"]["tau"])

        _, hp, hx, _ = generate_half_sine_Gaussian(tau, f0, h0, fs=fs, save=False)
        h = np.column_stack((hp, hx))

    elif params["FAMILY"] == "sine_Gaussian":
        f0 = float(params["PARAMETERS"]["f0"])
        h0 = float(params["PARAMETERS"]["h0"])
        tau = float(params["PARAMETERS"]["tau"])

        _, hp, hx, _ = generate_sine_Gaussian(tau, f0, h0, fs=fs, save=False)
        h = np.column_stack((hp, hx))

    elif params["FAMILY"] == "msmagnetar":
        f0 = float(params["PARAMETERS"]["f0"])
        epsilon = float(params["PARAMETERS"]["epsilon"])
        tau = float(params["PARAMETERS"]["tau"])
        nn = float(params["PARAMETERS"]["n"])
        d = float(params["PARAMETERS"]["d"])
        duration = params["DURATION"]
        _, hp, hx = generate_msmagnetar(duration, f0, tau, nn, epsilon, d, fs=fs)
        h = np.column_stack((hp, hx))

    elif params["FAMILY"] == "white_noise_burst":
        fmin = float(params["PARAMETERS"]["fmin"])
        fmax = float(params["PARAMETERS"]["fmax"])
        duration = float(params["PARAMETERS"]["tau"])
        sigma = float(params["PARAMETERS"]["sigma"])

        _, hp, hx, _ = generate_white_noise_burst(
            duration, fmin, fmax, sigma, fs=fs, taper=1.0, save=False
        )
        h = np.column_stack((hp, hx))

    elif params["FAMILY"] == "CBC":
        f_lower = float(params["PARAMETERS"]["F_LOWER"])
        approximant = str(params["PARAMETERS"]["APPROXIMANT"])
        m1 = float(params["PARAMETERS"]["M1"])
        m2 = float(params["PARAMETERS"]["M2"])
        d = float(params["DISTANCE"])
        hp, hx = get_td_waveform(
            mass1=m1,
            mass2=m2,
            approximant=approximant,
            delta_t=1 / fs,
            distance=d,
            f_lower=f_lower,
        )
        h = np.column_stack((hp, hx))

    return h


def generate_half_sine_Gaussian(tau, f0, h0, fs=4096, taper=1.0, dur=None, save=False):
    """
    Generate a half sine Gaussian waveform defined by:
        h_+(t) = h0 cos(2 pi f0 t) exp(-(t / tau)^2)
        h_x(t) = h0 sin(2 pi f0 t) exp(-(t / tau)^2)

    Parameters
    ----------
    tau : float
        Characteristic duration.
    f0 : float
        Central frequency.
    h0 : float
        Amplitude.
    fs : int, optional
        Sample rate. The default is 4096.
    dur: float, optional
        Duration. The default is 5 tau.

    Returns
    -------
    t : [float]
        Time array.
    hp : [float]
        Plus polarization.
    hx : [float]
        Cross polarization.

    Notes
    -----
    - Based on STAMP function "half_sg_injection" by R. Quitzow-James.
    """

    if dur == None:
        dur = 5 * tau

    t = np.arange(0, dur, 1 / fs)

    # Generate sinusoid
    hp = np.cos(2 * np.pi * f0 * t)
    hx = np.sin(2 * np.pi * f0 * t)

    # Generate exponential enveloppe
    env = h0 * np.exp(-((t / tau) ** 2))
    hp *= env
    hx *= env

    # Taper first and last second with hann window
    n_pts = fs * 2 * taper
    if n_pts > 0:
        hann = np.hanning(n_pts)

        hp[0 : int(n_pts / 2)] *= hann[0 : int(n_pts / 2)]
        hx[0 : int(n_pts / 2)] *= hann[0 : int(n_pts / 2)]

        hp[-int(n_pts / 2) :] *= hann[-int(n_pts / 2) :]
        hx[-int(n_pts / 2) :] *= hann[-int(n_pts / 2) :]

    # Compute hrss and energy
    h = np.column_stack((hp, hx))
    hrss = compute_hrss(h, fs=fs)

    E_1Mpc = compute_energy(h, fs=fs, distance=1)

    # Save waveform data and dictionary
    name = "halfSineGaussian-" + format(tau, ".0f") + "s-" + format(f0, ".0f") + "Hz"

    dic = {
        "NAME": name,
        "DISTANCE": 1,
        "HRSS": float(hrss),
        "ENERGY": float(E_1Mpc),
        "FMIN": f0 - 5,
        "FMAX": f0 + 5,
        "DURATION": dur,
        "FAMILY": "half sine Gaussian",
        "FS": fs,
        "TYPE": "onthefly",
        "PARAMETERS": {"f0": f0, "tau": tau, "h0": h0},
    }

    if save == True:
        # Save waveform dic and data in pystampas/waveforms
        dic_file = os.environ["STAMPASDIR"] + "/waveforms/" + name + ".yml"

        with open(dic_file, "w") as f:
            yaml.dump(dic, f)

        logger.debug("Waveform dictionary saved with name " + name + ".")

    return t, hp, hx, dic


def generate_sine_Gaussian(tau, f0, h0, fs=4096, taper=1.0, dur=None, save=False):
    """
    Generate a half sine Gaussian waveform defined by:
        h_+(t) = h0 cos(2 pi f0 t) exp(-(t / tau)^2)
        h_x(t) = h0 sin(2 pi f0 t) exp(-(t / tau)^2)

    Parameters
    ----------
    tau : float
        Characteristic duration.
    f0 : float
        Central frequency.
    h0 : float
        Amplitude.
    fs : int, optional
        Sample rate. The default is 4096.
    dur: float, optional
        Duration. The default is 5 tau.

    Returns
    -------
    t : [float]
        Time array.
    hp : [float]
        Plus polarization.
    hx : [float]
        Cross polarization.

    Notes
    -----
    - Based on STAMP function "half_sg_injection" by R. Quitzow-James.
    """

    if dur == None:
        dur = 5 * tau

    t = np.arange(-dur / 2, dur / 2, 1 / fs)

    # Generate sinusoid
    hp = np.cos(2 * np.pi * f0 * t)
    hx = np.sin(2 * np.pi * f0 * t)

    # Generate exponential enveloppe
    env = h0 * np.exp(-((t / tau) ** 2))
    hp *= env
    hx *= env

    # Taper first and last second with hann window
    n_pts = fs * 2 * taper
    if n_pts > 0:
        hann = np.hanning(n_pts)

        hp[0 : int(n_pts / 2)] *= hann[0 : int(n_pts / 2)]
        hx[0 : int(n_pts / 2)] *= hann[0 : int(n_pts / 2)]

        hp[-int(n_pts / 2) :] *= hann[-int(n_pts / 2) :]
        hx[-int(n_pts / 2) :] *= hann[-int(n_pts / 2) :]

    # Compute hrss and energy
    h = np.column_stack((hp, hx))
    hrss = compute_hrss(h, fs=fs)

    E_1Mpc = compute_energy(h, fs=fs, distance=1)

    # Save waveform data and dictionary
    name = "halfSineGaussian-" + format(tau, ".0f") + "s-" + format(f0, ".0f") + "Hz"

    dic = {
        "NAME": name,
        "DISTANCE": 1,
        "HRSS": float(hrss),
        "ENERGY": float(E_1Mpc),
        "FMIN": f0 - 5,
        "FMAX": f0 + 5,
        "DURATION": dur,
        "FAMILY": "sine Gaussian",
        "FS": fs,
        "TYPE": "onthefly",
        "PARAMETERS": {"f0": f0, "tau": tau, "h0": h0},
    }

    if save == True:
        # Save waveform dic and data in pystampas/waveforms
        dic_file = os.environ["STAMPASDIR"] + "/waveforms/" + name + ".yml"

        with open(dic_file, "w") as f:
            yaml.dump(dic, f)

        logger.debug("Waveform dictionary saved with name " + name + ".")

    return t, hp, hx, dic


def generate_damped_sine(tau, f0, h0, fs=4096, taper=1.0, dur=None, save=False):
    """
    Generate a sine waveform with an exponential damping of the form:
        h_+(t) = h0 cos(2 pi f0 t) exp(-(t / tau)^2)
        h_x(t) = h0 sin(2 pi f0 t) exp(-(t / tau)^2)

    Parameters
    ----------
    tau : float
        Characteristic duration.
    f0 : float
        Central frequency.
    h0 : float
        Amplitude.
    fs : int, optional
        Sample rate. The default is 4096.
    dur: float, optional
        Duration. The default is 5 tau.

    Returns
    -------
    t : [float]
        Time array.
    hp : [float]
        Plus polarization.
    hx : [float]
        Cross polarization.

    Returns
    -------
    t : array of float
        Tima array
    hp, hx: arrays of floats
        Values of + and x polarization modes.
    """

    if dur == None:
        dur = 5 * tau

    t = np.arange(0, dur, 1 / fs)

    # Generate sinusoid
    hp = np.cos(2 * np.pi * f0 * t)
    hx = np.sin(2 * np.pi * f0 * t)

    # Generate exponential enveloppe
    env = h0 * np.exp(-t / tau)
    hp *= env
    hx *= env

    # Taper first and last second with hann window
    n_pts = fs * 2.0
    hann = np.hanning(n_pts)

    hp[0 : int(n_pts / 2)] *= hann[0 : int(n_pts / 2)]
    hx[0 : int(n_pts / 2)] *= hann[0 : int(n_pts / 2)]

    hp[-int(n_pts / 2) :] *= hann[-int(n_pts / 2) :]
    hx[-int(n_pts / 2) :] *= hann[-int(n_pts / 2) :]

    # Compute hrss and energy at 1 Mpc
    h = np.column_stack((hp, hx))
    hrss = compute_hrss(h, fs=fs)

    E_1Mpc = compute_energy(h, fs=fs, distance=1)

    # Save waveform data and dictionary
    name = "sineDamped-" + format(tau, ".0f") + "s-" + format(f0, ".0f") + "Hz"

    dic = {
        "NAME": name,
        "DISTANCE": 1,
        "HRSS": float(hrss),
        "ENERGY": float(E_1Mpc),
        "FMIN": f0 - 5,
        "FMAX": f0 + 5,
        "DURATION": dur,
        "FAMILY": "damped sine",
        "FS": fs,
        "TYPE": "onthefly",
        "PARAMETERS": {"f0": f0, "tau": tau, "h0": h0},
    }

    if save == True:
        # Save waveform dic and data in pystampas/waveforms
        data_file = os.environ["STAMPASDIR"] + "/waveforms/data/" + name + ".txt"
        dic_file = os.environ["STAMPASDIR"] + "/waveforms/" + name + ".yml"

        np.savetxt(data_file, np.column_stack((hp, hx)))
        logger.debug("Data saved in " + data_file + ".")

        with open(dic_file, "w") as f:
            yaml.dump(dic, f)

        logger.debug("Waveform dictionary saved with name " + name + ".")

    return t, hp, hx, dic


def generate_white_noise_burst(
    duration, fmin, fmax, sigma, fs=4096, taper=1.0, save=True
):
    """
    Generate a white noise burst of a given duration and within a given frequency band.

    Parameters
    ----------
    duration : float
        Duration of the signal.
    fmin : float
        Minimal frequency.
    fmax : float
        Maximal frequency
    sigma : float
        Variance of the signal.
    fs : int, optional
        Sample rate. The default is 4096.
    taper : float, optional
        Duration of tapering window applied at the beginning and end of the signal [s].
        The default is 1 s.
    dur: float, optional
        Duration. The default is 5 tau.

    Returns
    -------
    t : [float]
        Time array.
    hp : [float]
        Plus polarization.
    hx : [float]
        Cross polarization.
    dic : Dictionary
        Waveform dictionary to place in pystampas/waveforms.

    Note
    ----
    The two polarization mode are uncorrelated.
    """

    t = np.arange(0, duration, 1 / fs)

    # Generate Gaussian stochastic signal
    n_samples = int(duration * fs)
    hp = np.random.normal(size=n_samples, scale=sigma)
    hx = np.random.normal(size=n_samples, scale=sigma)

    # Apply band-bass filter using gwpy function
    assert fmax > fmin

    tsd1 = TimeSeries(hp, t0=0, sample_rate=fs)
    tsd1 = tsd1.bandpass(fmin, fmax)
    hp = tsd1.value
    tsd1 = TimeSeries(hx, t0=0, sample_rate=fs)
    tsd1 = tsd1.bandpass(fmin, fmax)
    hx = tsd1.value

    # Apply tapering
    n_pts = fs * 2.0 * taper
    hann = np.hanning(n_pts)

    hp[0 : int(n_pts / 2)] *= hann[0 : int(n_pts / 2)]
    hx[0 : int(n_pts / 2)] *= hann[0 : int(n_pts / 2)]

    hp[-int(n_pts / 2) :] *= hann[-int(n_pts / 2) :]
    hx[-int(n_pts / 2) :] *= hann[-int(n_pts / 2) :]

    # Compute hrss and energy at 1 Mpc
    h = np.column_stack((hp, hx))
    hrss = compute_hrss(h, fs=fs)

    E_1Mpc = compute_energy(h, fs=fs, distance=1)

    # Save waveform data and dictionary
    name = (
        "wnb_"
        + format(duration, ".0f")
        + "s_"
        + format(fmin, ".0f")
        + "-"
        + format(fmax, ".0f")
        + "Hz"
    )

    dic = {
        "NAME": name,
        "DISTANCE": 1,
        "HRSS": float(hrss),
        "ENERGY": float(E_1Mpc),
        "FMIN": fmin,
        "FMAX": fmax,
        "DURATION": duration,
        "FAMILY": "white noise burst",
        "FS": fs,
        "DATA": "data/" + name + ".txt",
        "TYPE": "file",
    }

    if save == True:
        # Save waveform dic and data in pystampas/waveforms
        data_file = os.environ["STAMPASDIR"] + "/waveforms/data/" + name + ".txt"
        dic_file = os.environ["STAMPASDIR"] + "/waveforms/" + name + ".yml"

        np.savetxt(data_file, np.column_stack((hp, hx)))
        logger.debug("Data saved in " + data_file + ".")

        with open(dic_file, "w") as f:
            yaml.dump(dic, f)

        logger.debug("Waveform dictionary saved with name " + name + ".")

    return t, hp, hx, dic


def generate_msmagnetar(duration, f0, tau, nn, epsilon, d, fs=4096):
    """
    Generate millisecond magnetar waveform.

    Source: https://arxiv.org/abs/1805.01481
    STAMP code: https://git.ligo.org/stochastic-public/stochastic/-/blob/master/stamp2/src/inj/msmagnetar.m

    Parameters
    ----------
    duration : float
        Signal duration [s].
    f0 : float
        Initial GW frequency [Hz].
    tau : float
        Decay time [s].
    nn : int
        braking index.
    epsilon : float
        Ellipticity of the NS.
    d : float
        Distance [Mpc].
    fs : int, optional
        Sampling rate [Hz]. The default is 4096.

    Returns
    -------
    t : [float]
        Time array.
    hp : [float]
        Plus polarization.
    hx : [float]
        Cross polarization.
    """

    dt = 1 / fs
    t = np.arange(0, duration, dt)

    f = f0 * (1 + t / tau) ** (1 / (1 - nn))

    Izz = 1e45

    G = 6.67408e-8
    c = 3e10
    d = 40 * 3.08e24

    const = 4 * np.pi**2 * G / c**4
    h0 = const * Izz * epsilon * f**2 / d

    phi = (
        2
        * np.pi
        * tau
        * f0
        * (1 - nn)
        / (2 - nn)
        * ((1 + t / tau) ** ((2 - nn) / (1 - nn)) - 1)
    )

    hp = h0 * np.cos(phi)
    hx = h0 * np.sin(phi)

    # Taper first and last second with hann window
    n_pts = fs * 2.0
    hann = np.hanning(n_pts)

    hp[0 : int(n_pts / 2)] *= hann[0 : int(n_pts / 2)]
    hx[0 : int(n_pts / 2)] *= hann[0 : int(n_pts / 2)]

    hp[-int(n_pts / 2) :] *= hann[-int(n_pts / 2) :]
    hx[-int(n_pts / 2) :] *= hann[-int(n_pts / 2) :]

    return t, hp, hx


def compute_hrss(h, fs):
    """Compute the hrss of a signal.

    Parameters
    ----------
    h : [float]
        Array containing hp and hx time series
    fs : float
        sample rate [Hz]

    Returns
    -------
    hrss : float
        hrss of the signal [Hz^(1/2)]
    """

    hp = h[:, 0]
    hx = h[:, 1]

    hh = hp**2 + hx**2
    hrss = np.sqrt(np.sum(hh) * 1 / fs)

    return hrss


def compute_waveform_hrss(waveform):
    """Compute the hrss of a given waveform.

    Parameters
    ----------
    waveform : str
        Waveform name

    Returns
    -------
    hrss : float
       hrss of the waveform [Hz^(1/2)]
    """

    wvf_params = read_inj_params(waveform)
    fname = os.environ["STAMPASDIR"] + "/waveforms/" + wvf_params["DATA"]
    try:
        h = np.loadtxt(fname, comments="#")
    except Exception as e:
        logger.error("Error : impossible to read file " + fname + " : ")
        print(e)
        return 0

    if h.shape[1] == 3:
        h = h[:, 1:]
    fs = wvf_params.get("FS", 4096)
    hrss = compute_hrss(h, fs)
    return hrss


def compute_energy(h, fs, distance, inclination="isotropic"):
    """Compute the GW energy of a signal.

    Parameters
    ----------
    h : [float]
        Array containing hp and hx time series
    fs : float
        sample rate
    distance : float
        Distance from the source [Mpc]
    inclination : float
        Inclination angle [rad]. If 'isotropic', integrates over all values.
        Default is 'isotropic'.
    Return
    ------
    energy : float
        GW energy in solar masses
    """
    r = distance * 1e6 * 3.08e16  # Convert Mpc to meters

    hp = h[:, 0]
    hx = h[:, 1]

    dhp = np.diff(hp) * fs
    dhx = np.diff(hx) * fs

    if inclination == "isotropic":
        h_dot = np.trapz((14 / 15) * dhp**2 + (2 / 3) * dhx**2, dx=1 / fs)
    else:
        h_dot = np.trapz(
            ((1 + np.cos(inclination) ** 2) ** 2 / 4) * dhp**2
            + np.cos(inclination) ** 2 * dhx**2,
            dx=1 / fs,
        )

    # return hp, dhp

    c = 299792458
    G = 6.67e-11

    energy = r**2 * (c**3 / (8 * G)) * h_dot

    M_sun = 1.988e30

    return energy / (M_sun * c**2)


def compute_waveform_energy(waveform, distance):
    """Compute the gravitational energy emitted by a waveform at a given distance.

    Parameters
    ----------
    waveform : str
        Waveform name
    distance : float
        Distance [Mpc]

    Returns
    -------
    energy : float
        Gravitational energy [Solar masses]
    """

    wvf_params = read_inj_params(waveform)
    fname = os.environ["STAMPASDIR"] + "/waveforms/" + wvf_params["DATA"]
    try:
        h = np.loadtxt(fname, comments="#")
    except Exception as e:
        logger.error("Error : impossible to read file " + fname + " : ")
        print(e)
        return 0
    if h.shape[1] == 3:
        h = h[:, 1:]

    fs = wvf_params.get("FS", 4096)
    inclination = wvf_params.get("INCLINATION", "isotropic")
    energy = compute_energy(h, fs, distance, inclination)

    return energy
