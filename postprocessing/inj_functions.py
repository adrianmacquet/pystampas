#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Functions used by INJ post-processing."""

from warnings import catch_warnings

import numpy as np
from loguru import logger
from scipy.interpolate import interp1d
from scipy.optimize import curve_fit
from scipy.special import gamma


def match_injection(triggers, start, stop, fmin, fmax, statistic="p_lambda"):
    """Try to associate a trigger to an injection.
    Triggers that overlap the boundix box of the injection in both time and frequency are selected.
    In case there are several triggers selected, the function returns the most
    significant one.
    If there is no trigger that overlap the injection, it returns a 'null_trigger' which has 0
    significance.
    """

    stops = triggers["start1"] + triggers["duration"]
    # Select triggers that overlap the injection in time and frequency range
    overlap = (
        (triggers["start1"] < stop)
        & (stops > start)
        & (triggers["fmin"] < fmax)
        & (triggers["fmax"] > fmin)
    )

    matching_triggers = triggers[overlap]
    if len(matching_triggers) == 0:
        return np.zeros(1, dtype=triggers.dtype)
    elif len(matching_triggers) == 1:
        return matching_triggers[0]
    else:
        i = np.nanargmax(matching_triggers[statistic])
        return matching_triggers[i]


def compute_errorbar(efficiency, N_inj_recovered, N_inj_total, verbose=False):
    """Compute standard deviation of the estimator for detection efficiency
    using the Bayesian approach defined in 10.2172/15017262.
    """
    eff = np.linspace(0, 1, 1000)

    def p(eff, n_rec, n_inj):
        result = (
            gamma(n_inj + 2)
            / (gamma(n_rec + 1) * gamma(n_inj - n_rec + 1))
            * eff**n_rec
            * (1 - eff) ** (n_inj - n_rec)
        )
        return result

    with catch_warnings(record=True) as w:
        p_of_eff = p(eff, N_inj_recovered, N_inj_total)
        s_peff = np.sort(p_of_eff)
        res = np.cumsum(s_peff) / np.sum(p_of_eff)

        result = len(res[res > 1 - 0.685]) / len(res)  # 0.685 if for 1 sigma error bar
        error = result / 2

        if verbose == True:
            print("Compute Bayesian error bar for efficiency estimation:")
            print("Total injections: " + str(N_inj_total))
            print("Recovered: " + str(N_inj_recovered))
            print("Estimator for efficiency: " + str(efficiency))
            print("Standard deviation of estimator: " + str(error))
        if w:
            print("Warning: overflow in gamma function. Use binomial error instead")
            error = np.sqrt(efficiency * (1 - efficiency) / N_inj_total)

    return error


def compute_efficiency(triggers, injections, statistic="p_lambda", threshold=0.1):
    """Compute detection efficiency for a given waveform.

    Parameters
    ----------
    triggers : [trigger_type]
        Most significant trigger matched with each injection.
    injections : [inj_type]
        Injections characteristics.
    threshold : float
        Detection threshold over which injections are considered recovered.

    Returns
    -------
    alphas : [float]
        Amplitude factors
    efficiency : [float]
        Detection efficiency
    errors : [float]
        Error bars over detection efficiency
    """
    alphas = np.unique(injections["alpha"])

    efficiency = np.zeros(len(alphas))
    errors = np.zeros(len(alphas))

    # Loop over alpha factors
    for j, alpha in enumerate(alphas):
        triggers_alpha = triggers[injections["alpha"] == alpha]
        stat = triggers_alpha[statistic]
        n_recovered = len(triggers_alpha[stat >= threshold])
        efficiency[j] = n_recovered / len(triggers_alpha)

        # Compute 1 sigma error bar
        error = compute_errorbar(efficiency[j], n_recovered, len(triggers_alpha))
        errors[j] = error

    order = np.argsort(alphas)
    alphas = np.sort(alphas)
    efficiency = efficiency[order]
    errors = errors[order]

    # Check efficiency range

    return alphas, efficiency, errors


def fit_efficiency(x_values, eff, error, method="interpolate"):
    """
    Fit or interpolate efficiency curve with the requested method (a quadratic interpolation by default).

    Parameters
    ----------
    x_values : [float]
        Array containing amplitude factors / hrss / distance.
    eff : [float]
        Detection efficiency for each value of x.
    error : [float]
        Error on detection efficiency.
    method : str, optional
        Fit or interpolation method to use. The default is 'interpolate'.

    Returns
    -------
    x_array : [float]
        Array containing interpolated amplitude factors / hrss / distance.
    y_interp_mean : [float]
        Interpolated efficiency (mean).
    y_interp_min : [float]
        Interpolated efficiency (min).
    y_interp_max : [float]
        Interpolated efficiency (max).

    """
    log_x = np.log10(x_values)
    x_array = np.logspace(np.min(log_x), np.max(log_x), 100)
    log_x_array = np.log10(x_array)

    if method == "interpolate":
        eff_mean = interp1d(
            log_x, eff, kind="quadratic", bounds_error=False, fill_value=0
        )
        y_interp_mean = eff_mean(log_x_array)
        eff_min = interp1d(
            log_x, eff - error, kind="quadratic", bounds_error=False, fill_value=0
        )
        y_interp_min = eff_min(log_x_array)
        eff_max = interp1d(
            log_x, eff + error, kind="quadratic", bounds_error=False, fill_value=0
        )
        y_interp_max = eff_max(log_x_array)

        y_interp_min = np.clip(y_interp_min, 0, 1)
        y_interp_mean = np.clip(y_interp_mean, 0, 1)
        y_interp_max = np.clip(y_interp_max, 0, 1)

    if method == "sigmoid":

        def logistic_curve(x, k, x0, a):
            return a / (1 + np.exp(-k * (x - x0)))

        try:
            popt, pcov = curve_fit(
                logistic_curve, log_x, eff, p0=[5, np.median(log_x), 1]
            )
        except:
            logger.error(
                "Sigmoid fit did not converge. Check your efficiency curve or try interpolate instead."
            )

        k_opt = popt[0]
        x0_opt = popt[1]
        a_opt = popt[2]
        x0_min = x0_opt - np.sqrt(pcov[1, 1])
        x0_max = x0_opt + np.sqrt(pcov[1, 1])

        y_interp_mean = logistic_curve(log_x_array, k_opt, x0_opt, a_opt)
        y_interp_min = logistic_curve(log_x_array, k_opt, x0_min, a_opt)
        y_interp_max = logistic_curve(log_x_array, k_opt, x0_max, a_opt)

    return x_array, y_interp_mean, y_interp_min, y_interp_max


def compute_hrss50(hrss, eff, err):
    """Compute hrss@50%

    Parameters
    ----------
    hrss : [float]
        Array containing hrss.
    eff : [float]
        Array containing efficiencies.
    err : [float]
        Array containing error over efficiencies.

    Returns
    -------
    hrss_50 : float
        Estimated value of hrss for which detection efficiency is 0.5.

    Notes
    -----
    Two methods are used to modelize eff(hrss). The first one tries to fit a sigmoid to the
    data while the second one uses an interpolation.
    """

    def logistic_curve(x, k, x0):
        return 1 / (1 + np.exp(-k * (x - x0)))

    try:
        popt, pcov = curve_fit(
            logistic_curve, np.log10(hrss), eff, p0=[5, np.mean(np.log10(hrss))]
        )
        hrss_50 = 10 ** popt[1]
    except:
        hrss_50 = -1
        print(
            "Warning : fit for efficiency curve did not converge. Using interpolate instead."
        )

    # Compute hrss@50% with interpolation
    x = np.log10(hrss)
    f = interp1d(x, eff)
    xx = np.linspace(np.min(x), np.max(x), 1000)
    yy = np.abs(f(xx) - 0.5)
    i_min = np.argmin(yy)

    hrss_50_2 = 10 ** xx[i_min]

    if hrss_50 == -1:
        return hrss_50_2
    else:
        if not np.isclose(np.log10(hrss_50), np.log10(hrss_50_2), atol=0.2):
            print(
                "Warning : curve fit and interpolation give different values for hrss50 :"
            )
            print("Curve fit : " + format(hrss_50), ".2e")
            print("Interpolation : " + format(hrss_50_2), ".2e")
            print("You should check efficiency plot.")

    return hrss_50


def compute_value_at_eff(x_array, y_mean, y_min, y_max, eff_ref):
    x50 = x_array[np.argmin(np.abs(y_mean - eff_ref))]
    x50_p = x_array[np.argmin(np.abs(y_max - eff_ref))]
    x50_m = x_array[np.argmin(np.abs(y_min - eff_ref))]

    return x50, x50_m, x50_p


def compute_hrss_at_eff(hrss, eff, err, val):
    if val <= 0 or val >= 1:
        return -1

    def logistic_curve(x, k, x0):
        return 1 / (1 + np.exp(-k * (x - x0)))

    try:
        popt, pcov = curve_fit(
            logistic_curve, np.log10(hrss), eff, p0=[5, np.mean(np.log10(hrss))]
        )
    except:
        hrss_val = -1
        print(
            "Warning : fit for efficiency curve did not converge. Using interpolate instead."
        )
        return hrss_val

    k_opt = popt[0]
    x0_opt = popt[1]

    hrss_val = x0_opt - np.log(1 / val - 1) / k_opt
    return 10**hrss_val


def update_injections(injections, triggers, statistic="p_lambda", threshold=0.1):
    """Update the 'found' field of the injections array according to whether they have been
    recovered or not (useful for missed/found plots).
    """
    found = triggers[statistic] >= threshold
    injections["found"][found] = True
    return injections
