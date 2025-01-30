#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
This module contains the coherent filter functions that take into account time
delay, antenna patterns and GW polarization.
See https://journals.aps.org/prd/abstract/10.1103/PhysRevD.83.083004 
(Appendix A)for details.
"""

import numpy as np

from pystampas.detectors import Detector


def compute_unpolarized_filter_by_pixel(t, f, ra, dec, ifo1, ifo2, fixed_t0=None):
    """Compute coherent filter for unpolarized GW signal.

    Parameters
    ----------
    t : [float]
        Time array
    f : [float]
        Frequency array
    ra : float
        Right ascension [Hrs]
    dec : float
        Declination [deg]
    ifo 1 : str
        Name of detector 1
    ifo 2 : str
        Name of detector 2
    fixed_t0 : float, optional
        Fixed GPS time (to perform targeted searches)

    Returns
    -------
    Q : [float]
        2-d array containing values of the filter for each time and frequency
    """

    det1 = Detector(ifo1)
    det2 = Detector(ifo2)

    if fixed_t0 != None:
        # Compute time delay for a fixed time (the time of the event targeted)
        Tau = det2.compute_delay(fixed_t0, ra, dec) - det1.compute_delay(
            fixed_t0, ra, dec
        )
        F1_p, F1_x = det1.compute_antenna_factor(fixed_t0, ra, dec)
        F2_p, F2_x = det2.compute_antenna_factor(fixed_t0, ra, dec)

    else:
        # Compute time delay for each time bin
        Tau = det2.compute_delay(t, ra, dec) - det1.compute_delay(t, ra, dec)
        F1_p, F1_x = det1.compute_antenna_factor(t, ra, dec)
        F2_p, F2_x = det2.compute_antenna_factor(t, ra, dec)

    Epsilon = 0.5 * (F1_p * F2_p + F1_x * F2_x)
    if isinstance(Epsilon, float) == True:
        Epsilon = np.repeat(Epsilon, len(t))
    Epsilon = np.diag(1 / Epsilon)

    if isinstance(Tau, float) == True:
        Tau = np.repeat(Tau, len(t))
    phase = Tau * f  # 1d array
    Q = np.exp(2 * np.pi * phase * 1j)

    return Q


def compute_unpolarized_filter(t, f, ra, dec, ifo1, ifo2, fixed_t0=None):
    """Compute coherent filter for unpolarized GW signal.

    Parameters
    ----------
    t : [float]
        Time array
    f : [float]
        Frequency array
    ra : float
        Right ascension [Hrs]
    dec : float
        Declination [deg]
    ifo 1 : str
        Name of detector 1
    ifo 2 : str
        Name of detector 2
    fixed_t0 : float, optional
        Fixed GPS time (to perform targeted searches)

    Returns
    -------
    Q : [float]
        2-d array containing values of the filter for each time and frequency
    """

    det1 = Detector(ifo1)
    det2 = Detector(ifo2)

    if fixed_t0 != None:
        # Compute time delay for a fixed time (the time of the event targeted)
        Tau = det2.compute_delay(fixed_t0, ra, dec) - det1.compute_delay(
            fixed_t0, ra, dec
        )
        F1_p, F1_x = det1.compute_antenna_factor(fixed_t0, ra, dec)
        F2_p, F2_x = det2.compute_antenna_factor(fixed_t0, ra, dec)

    else:
        # Compute time delay for each time bin
        Tau = det2.compute_delay(t, ra, dec) - det1.compute_delay(t, ra, dec)
        F1_p, F1_x = det1.compute_antenna_factor(t, ra, dec)
        F2_p, F2_x = det2.compute_antenna_factor(t, ra, dec)

    Epsilon = 0.5 * (F1_p * F2_p + F1_x * F2_x)
    if isinstance(Epsilon, float) == True:
        Epsilon = np.repeat(Epsilon, len(t))
    Epsilon = np.diag(1 / Epsilon)

    if isinstance(Tau, float) == True:
        Tau = np.repeat(Tau, len(t))
    phase = np.outer(Tau, f)  # 2d array
    Q = np.exp(2 * np.pi * phase * 1j)

    return Q


def compute_polarized_filter_by_pixel(
    t, f, ra, dec, iota, psi, ifo1, ifo2, fixed_t0=None
):
    """Compute coherent filter for a polarized GW signal.

    Parameters
    ----------
    t : [float]
        Time array
    f : [float]
        Frequency array
    ra : float
        Right ascension [Hrs]
    dec : float
        Declination [deg]
    iota : float
        Inclination angle of the source [rad]
    psi : float
        Polarization angle of the source [rad]
    ifo 1 : str
        Name of detector 1
    ifo 2 : str
        Name of detector 2
    fixed_t0 : float, optional
        Fixed GPS time (to perform targeted searches)

    Returns
    -------
    Q : [float]
        2-d array containing values of the filter for each time and frequency
    """

    det1 = Detector(ifo1)
    det2 = Detector(ifo2)
    # Compute the polarized filter function Q
    ap = 0.5 * (1 + np.cos(iota) ** 2)
    ax = np.cos(iota)

    cpsi = np.cos(2 * psi)
    spsi = np.sin(2 * psi)

    # Compute antenna factors and delay
    if fixed_t0 != None:
        Tau = det2.compute_delay(fixed_t0, ra, dec) - det1.compute_delay(
            fixed_t0, ra, dec
        )
        F1p, F1x = det1.compute_antenna_factor(fixed_t0, ra, dec)
        F2p, F2x = det2.compute_antenna_factor(fixed_t0, ra, dec)

    else:
        Tau = det2.compute_delay(t, ra, dec) - det1.compute_delay(t, ra, dec)
        F1p, F1x = det1.compute_antenna_factor(t, ra, dec)
        F2p, F2x = det2.compute_antenna_factor(t, ra, dec)

    # Compute filter
    epsilon = (
        F1p * F2p * (ap**2 * cpsi**2 + ax**2 * spsi**2)
        + F1x * F2x * (ap**2 * spsi**2 + ax**2 * cpsi**2)
        + (F1p * F2x + F1x * F2p) * (ap**2 - ax**2) * (cpsi * spsi)
        + (F1x * F2p - F1p * F2x) * ap * ax * 1j
    )
    epsilon = epsilon / (ap**2 + ax**2)

    if isinstance(epsilon, complex) == True:
        epsilon = np.repeat(epsilon, len(t))

    if isinstance(Tau, float) == True:
        Tau = np.repeat(Tau, len(t))

    eta = -np.angle(epsilon)
    rho = np.diag(np.abs(epsilon))
    phase_delay = Tau * f  # 1d array
    Q = np.dot(rho, np.exp(2 * np.pi * phase_delay * 1j - eta * 1j))

    return Q / np.abs(Q)


def compute_polarized_filter(
    t, f, ra, dec, iota, psi, ifo1, ifo2, fixed_t0=None, verbose=False
):
    """Compute coherent filter for a polarized GW signal.

    Parameters
    ----------
    t : [float]
        Time array
    f : [float]
        Frequency array
    ra : float
        Right ascension [Hrs]
    dec : float
        Declination [deg]
    iota : float
        Inclination angle of the source [rad]
    psi : float
        Polarization angle of the source [rad]
    ifo 1 : str
        Name of detector 1
    ifo 2 : str
        Name of detector 2
    fixed_t0 : float, optional
        Fixed GPS time (to perform targeted searches)

    Returns
    -------
    Q : [float]
        2-d array containing values of the filter for each time and frequency
    """

    det1 = Detector(ifo1)
    det2 = Detector(ifo2)
    # Compute the polarized filter function Q
    ap = 0.5 * (1 + np.cos(iota) ** 2)
    ax = np.cos(iota)

    cpsi = np.cos(2 * psi)
    spsi = np.sin(2 * psi)

    # Compute antenna factors and delay
    if fixed_t0 != None:
        Tau = det2.compute_delay(fixed_t0, ra, dec) - det1.compute_delay(
            fixed_t0, ra, dec
        )
        F1p, F1x = det1.compute_antenna_factor(fixed_t0, ra, dec)
        F2p, F2x = det2.compute_antenna_factor(fixed_t0, ra, dec)

    else:
        Tau = det2.compute_delay(t, ra, dec) - det1.compute_delay(t, ra, dec)
        F1p, F1x = det1.compute_antenna_factor(t, ra, dec)
        F2p, F2x = det2.compute_antenna_factor(t, ra, dec)

    # Compute filter
    epsilon = (
        F1p * F2p * (ap**2 * cpsi**2 + ax**2 * spsi**2)
        + F1x * F2x * (ap**2 * spsi**2 + ax**2 * cpsi**2)
        + (F1p * F2x + F1x * F2p) * (ap**2 - ax**2) * (cpsi * spsi)
        + (F1x * F2p - F1p * F2x) * ap * ax * 1j
    )
    epsilon = epsilon / (ap**2 + ax**2)

    if isinstance(epsilon, complex) == True:
        epsilon = np.repeat(epsilon, len(t))

    if isinstance(Tau, float) == True:
        Tau = np.repeat(Tau, len(t))

    eta = -np.angle(epsilon)
    rho = np.diag(np.abs(epsilon))
    phase_delay = np.outer(Tau, f)  # 2d array
    phase_pol = np.repeat(eta[:, np.newaxis], len(f), axis=1)
    Q = np.dot(rho, np.exp(2 * np.pi * phase_delay * 1j - phase_pol * 1j))

    if verbose == True:
        print("Tau:" + format(np.mean(Tau), ".4f"))
        print("Eta:" + format(np.mean(eta), ".2f"))

    return Q / np.abs(Q)


def compute_delay_filter(t, f, tau, ifo1, ifo2, fixed_t0=None):
    """Compute coherent filter for unpolarized GW signal and a time delay.

    Parameters
    ----------
    t : [float]
        Time array
    f : [float]
        Frequency array
    tau : float
        Time delay to apply
    ifo 1 : str
        Name of detector 1
    ifo 2 : str
        Name of detector 2
    fixed_t0 : float, optional
        Fixed GPS time (to perform targeted searches)

    Returns
    -------
    Q : [float]
        2-d array containing values of the filter for each time and frequency
    """

    Tau = np.repeat(tau, len(t))
    phase = np.outer(Tau, f)  # 2d array
    Q = np.exp(2 * np.pi * phase * 1j)

    return Q


def get_dephasing(t0, ra, dec, iota, psi, ifo1, ifo2):
    det1 = Detector(ifo1)
    det2 = Detector(ifo2)
    # Compute the polarized filter function Q
    ap = 0.5 * (1 + np.cos(iota) ** 2)
    ax = np.cos(iota)

    cpsi = np.cos(2 * psi)
    spsi = np.sin(2 * psi)

    # Compute antenna factors and delay
    Tau = det2.compute_delay(t0, ra, dec) - det1.compute_delay(t0, ra, dec)
    F1p, F1x = det1.compute_antenna_factor(t0, ra, dec)
    F2p, F2x = det2.compute_antenna_factor(t0, ra, dec)

    # Compute filter
    epsilon = (
        F1p * F2p * (ap**2 * cpsi**2 + ax**2 * spsi**2)
        + F1x * F2x * (ap**2 * spsi**2 + ax**2 * cpsi**2)
        + (F1p * F2x + F1x * F2p) * (ap**2 - ax**2) * (cpsi * spsi)
        + (F1x * F2p - F1p * F2x) * ap * ax * 1j
    )
    epsilon = epsilon / (ap**2 + ax**2)

    eta = -np.angle(epsilon)
    return Tau, eta
