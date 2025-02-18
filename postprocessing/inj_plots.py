#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Plotting functions for INJ postprocessing."""

import matplotlib.pyplot as plt
import numpy as np
from bkg_plots import newline
from inj_functions import compute_value_at_eff, fit_efficiency
from scipy.optimize import curve_fit

# INJECTIONS plots


def plot_efficiency_old(x, eff, errors, xlabel, x50, title):
    """Plot an efficiency curve."""
    if xlabel == "hrss":
        xtitle = r"hrss [$1 / \sqrt{Hz}$]"
    elif xlabel == "distance":
        xtitle = r"Distance [Mpc]"
    elif xlabel == "energy":
        xtitle = r"Energy ($M_{\odot}$)"

    # Fit data with a sigmoid curve
    def logistic_curve(x, k, x0):
        return 1 / (1 + np.exp(-k * (x - x0)))

    p0 = [5, np.mean(np.log10(x))]
    try:
        popt, pcov = curve_fit(logistic_curve, np.log10(x), eff, p0=p0)
    except:
        popt = p0
    xx = np.linspace(np.min(np.log10(x)), np.max(np.log10(x)), 100)
    xxx = 10**xx

    y = logistic_curve(xx, popt[0], popt[1])

    plt.figure(figsize=(16, 9))
    ax = plt.gca()
    ax.errorbar(x, eff, errors, marker="o", linestyle="", color="slategrey")
    ax.plot(xxx, y, color="grey")
    ax.vlines(x50, 0, 1, label=xlabel + "@50%", color="dimgrey")
    ax.set_xscale("log")
    ax.set_ylabel(r"Efficiency", fontsize=20)
    ax.set_xlabel(xtitle, fontsize=20)
    ax.tick_params(labelsize=10)
    ax.grid(which="both")
    ax.set_ylim(auto=True)

    plt.legend()
    plt.savefig(title)
    plt.close()


def plot_efficiency(x_values, eff, errors, x_label, title, filename, fit_method):
    x_array, y_mean, y_min, y_max = fit_efficiency(
        x_values, eff, errors, method=fit_method
    )
    x50, x50_m, x50_p = compute_value_at_eff(x_array, y_mean, y_min, y_max, 0.5)
    x90, x90_m, x90_p = compute_value_at_eff(x_array, y_mean, y_min, y_max, 0.9)

    plt.figure(figsize=(9, 6))
    ax = plt.gca()
    ax.plot(x_array, y_mean)
    ax.errorbar(x_values, eff, errors, marker="o", linestyle="", color="C00")
    ax.fill_between(x_array, y_min, y_max, alpha=0.3)
    ax.axvline(
        x50,
        0,
        0.5,
        color="royalblue",
        label=x_label + "@50%: " + format(x50, ".1e"),
        ls="--",
    )
    ax.axvspan(x50_p, x50_m, alpha=0.5, color="royalblue")
    # ax.axhline(0.5, 0, 1, color='royalblue', ls='-.')
    ax.axvline(
        x90,
        0,
        0.9,
        color="cornflowerblue",
        label=x_label + "@90%: " + format(x90, ".1e"),
        ls="--",
    )
    ax.axvspan(x90_p, x90_m, alpha=0.5, color="cornflowerblue")
    # ax.axhline(0.9, 0, 1, color='slateblue', ls='-.')
    ax.grid(which="both")
    ax.set_xscale("log")
    ax.tick_params(axis="both", labelsize=15)
    ax.set_ylabel("Efficiency", fontsize=15)
    ax.set_xlabel(x_label, fontsize=15)
    ax.legend(fontsize=12)
    ax.set_title(title)
    ax.set_ylim(0, 1)
    plt.savefig(filename)
    plt.close()


def make_diagnostic_plots_inj(triggers, injs, fname, inj_params, statistic):
    """Generate all kind of plots to visualize injections recovery."""

    # Exclude null triggers (dummy entries used in the case where no trigger is associated to an injection)
    recovered = triggers["start1"] > 0
    all_triggers = triggers.copy()
    all_injs = injs.copy()
    triggers = triggers[recovered]
    injs = injs[recovered]

    if len(triggers) == 0:
        print(
            "Zero trigger recovered"
        )  # FOR SOME REASON 'all_injs['waveform'][0]' WAS GIVING ME ERRORS IN MY BRANCH, SO I REMOVED IT.
        return

    # Manage detection statistic
    if statistic == "p_lambda":
        stat = triggers["p_lambda"]
        stat_label = r"$p_{\Lambda}$"
    elif statistic == "L_lambda":
        stat = triggers["L_lambda"]
        stat_label = r"$L_{\Lambda}$"
    elif statistic == "Lambda":
        stat = triggers["Lambda"]
        stat_label = r"$\Lambda}$"
    elif statistic == "snr_gamma":
        stat = triggers["snr_gamma"]
        stat_label = r"$\rm{SNR}_{\Gamma}$"
    elif statistic == "p_chi":
        stat = triggers["p_chi"]
        stat_label = r"$p_{\chi}$"

    else:
        print("Error: detection statistic " + statistic + " not recognized")
        return

    log_alpha = np.log10(injs["alpha"])

    ## - Detection statistic vs amplitude factor vs network SNR - ##

    plt.figure()
    plt.scatter(injs["alpha"], stat)
    plt.xscale("log")
    plt.xlim((np.min(injs["alpha"]), np.max(injs["alpha"])))
    plt.xlabel(r"Amplitude factor $\alpha$", fontsize=20)
    plt.ylabel(stat_label, fontsize=20)
    #    plt.grid()
    #    plt.title('Detection statistic vs amplitude factor')
    name = fname + "/cat1_stat_vs_alpha.png"
    plt.savefig(name)
    plt.close()

    plt.figure()
    plt.scatter(injs["snr"], stat)
    plt.xscale("log")
    plt.xlabel(r"Injection network SNR", fontsize=20)
    plt.ylabel(stat_label, fontsize=20)
    #    plt.grid()
    #    plt.title('Detection statistic vs network SNR injected')
    name = fname + "/cat1_stat_vs_snr.png"
    plt.savefig(name)
    plt.close()

    plt.figure()
    plt.scatter(all_injs["alpha"], all_injs["snr"])
    plt.xscale("log")
    plt.yscale("log")
    plt.xlabel(r"Amplitude factor", fontsize=20)
    plt.ylabel("Network SNR", fontsize=20)
    #    plt.title('Network SNR injected vs amplitude factor')
    #    plt.grid()
    name = fname + "/cat1_alpha_vs_snr.png"
    plt.savefig(name)
    plt.close()

    ## - MISSED/FOUND plots - ##

    name = fname + "/cat0_missedfound_bars.png"
    alphas = np.unique(all_injs["alpha"])
    alphas = np.sort(alphas)
    plt.figure()
    ax = plt.gca()

    for i, alpha in enumerate(alphas):
        index = np.where(all_injs["alpha"] == alpha)
        good_injs = all_injs[index]
        good_triggers = all_triggers[index]
        n_inj = len(good_injs)
        # n_recovered = len(good_injs[good_injs['found'] == True])
        n_missed = len(good_injs[good_injs["found"] == False])
        n_missed_stage1 = len(good_triggers[good_triggers["start1"] == 0])

        # green = n_recovered / n_inj
        orange = n_missed / n_inj
        red = n_missed_stage1 / n_inj

        b1 = ax.bar(i, 1, color="g")
        b2 = ax.bar(i, orange, color="orange")
        b3 = ax.bar(i, red, color="r")

    plt.legend([b1, b2, b3], ["Found", "Below threshold", "Missed"])
    plt.title("Missed/found injections")
    plt.savefig(name)
    plt.close()

    # name = fname + '/missedfound2.png'
    # plt.figure()
    # ax = plt.gca()

    # for i, alpha in enumerate(alphas):
    #     index = np.where(all_injs['alpha'] == alpha)
    #     good_injs = all_injs[index]
    #     good_triggers = all_triggers[index]
    #     n_inj = len(good_injs)

    #     found = np.where(good_injs['found']==True)
    #     missed = np.where(good_injs['found']==False)

    #     a = np.repeat(alpha, n_inj)

    #     f = ax.scatter(a[found], good_triggers[found][stat], marker='x', color='g')
    #     m = ax.scatter(a[missed], good_triggers[missed][stat], marker='x', color='r')
    # ax.set_xlabel('Amplitude factor')
    # ax.set_xscale('log')
    # ax.set_ylabel(stat_label)
    # plt.title('Missed/found vs amplitude factor and ' + stat_label)
    # plt.legend([f, m, b3], ['Found', 'Missed'])
    # plt.savefig(name)
    # plt.close()

    name = fname + "/cat0_missedfound3.png"
    plt.figure()
    ax = plt.gca()
    found = np.where(all_injs["found"] == True)
    missed = np.where(all_injs["found"] == False)

    f = ax.scatter(
        all_injs[found]["start"], all_injs[found]["snr"], marker="x", color="g"
    )
    m = ax.scatter(
        all_injs[missed]["start"], all_injs[missed]["snr"], marker="x", color="r"
    )
    ax.set_xlabel("Injection starting time", fontsize=20)
    ax.set_ylabel("Network SNR", fontsize=20)
    ax.set_yscale("log")
    plt.title("Missed/found vs injection time and network SNR")
    plt.legend([f, m], ["Found", "Missed"])
    plt.savefig(name)
    plt.close()

    name = fname + "/cat0_missedfound4.png"
    plt.figure()
    ax = plt.gca()
    found = np.where(all_injs["found"] == True)
    missed = np.where(all_injs["found"] == False)

    f = ax.scatter(
        all_injs[found]["alpha"], all_injs[found]["snr"], marker="x", color="g"
    )
    m = ax.scatter(
        all_injs[missed]["alpha"], all_injs[missed]["snr"], marker="x", color="r"
    )
    ax.set_xlabel("Amplitude factor", fontsize=20)
    ax.set_xscale("log")
    ax.set_ylabel("Network SNR", fontsize=20)
    ax.set_yscale("log")
    #    plt.title('Missed/found vs amplitude factor and network SNR')
    plt.legend([f, m], ["Found", "Missed"])
    plt.savefig(name)
    plt.close()

    # -- Wafevorm reconstruction --#

    log_snr = np.log10(injs["snr"])

    # duration of p_lambda
    name = fname + "/cat2_duration_of_plambda.png"
    true_duration = inj_params["DURATION"]
    plt.figure()
    plt.scatter(stat, triggers["duration"], marker=".", c=log_snr)
    plt.hlines(true_duration, 0, np.max(stat), label="Waveform duration")
    plt.xlabel(stat_label, fontsize=20)
    #    plt.grid()
    plt.ylabel("Duration [s]", fontsize=20)
    plt.colorbar(label="log network SNR")
    #    plt.title('Duration of reconstructed trigger vs detection statistic')
    plt.legend()
    plt.savefig(name)
    plt.close()

    # incoherent energy : E1 vs E2
    name = fname + "/cat2_snr1_vs_snr2.png"
    plt.figure()
    plt.scatter(triggers["snr1"], triggers["snr2"], marker=".", c=log_snr)
    plt.xlabel(r"$E_1$", fontsize=20)
    plt.ylabel(r"$E_2$", fontsize=20)
    ax.set_xscale("log")
    ax.set_yscale("log")

    t1 = 2
    t2 = 3
    x = 1000
    p1 = [0, 0]
    p2 = [x, x * t1]
    p3 = [x, x / t1]
    p4 = [x, x * t2]
    p5 = [x, x / t2]

    newline(p1, p2, color="r", label="y=2x")
    newline(p1, p3, color="r")
    newline(p1, p4, color="b", label="y=3x")
    newline(p1, p5, color="b")

    plt.legend()
    plt.grid()
    plt.colorbar(label="log network SNR")

    plt.savefig(name)
    plt.close()

    # incoherent energy ratio as function of time
    ratio = triggers["snr1"] / triggers["snr2"]

    name = fname + "/cat2_ratio_vs_time.png"
    plt.figure()
    plt.scatter(triggers["start1"], ratio, marker=".", c=log_snr)
    plt.xlabel(r"start time IFO1", fontsize=20)
    plt.ylabel(r"$E_1 / E_2$", fontsize=20)
    #    ax.set_yscale('log')
    #    plt.grid()
    plt.colorbar(label="log network SNR")
    #    plt.title('Incoherent energy ratio vs time')
    plt.savefig(name)
    plt.close()

    # incoherent energy ratio as function of detection statistic
    name = fname + "/cat2_ratio_vs_detection.png"
    plt.figure()
    plt.scatter(ratio, stat, marker=".", c=log_snr)
    plt.xlabel(r"$E_1 / E_2$", fontsize=20)
    plt.ylabel(stat_label, fontsize=20)
    #    ax.set_yscale('log')
    #    plt.grid()
    plt.colorbar(label="log network SNR")
    #    plt.title('Incoherent energy ratio vs time')
    plt.savefig(name)
    plt.close()

    # fmin, fmax of p_lambda
    name = fname + "/cat2_freq_of_plambda.png"
    true_fmin = inj_params["FMIN"]
    true_fmax = inj_params["FMAX"]

    true_duration = inj_params["DURATION"]
    plt.figure()
    plt.scatter(stat, triggers["fmin"], label="fmin", marker="x", c=log_snr)
    plt.scatter(stat, triggers["fmax"], label="fmax", marker="o", c=log_snr)
    plt.colorbar(label="log network SNR")
    plt.hlines(true_fmin, 0, np.max(stat), label="True fmin", color="red")
    #    plt.grid()
    plt.hlines(true_fmax, 0, np.max(stat), label="True fmax")
    plt.legend()
    plt.xlabel(stat_label, fontsize=20)
    plt.ylabel("Frequency [Hz]", fontsize=20)
    #    plt.title('Frequency of reconstructed trigger vs detection statistic')

    plt.savefig(name)
    plt.close()

    # Incoherent Lambda vs coherent statistic
    name = fname + "/cat2_Lambda1_of_plambda.png"

    plt.figure()
    plt.scatter(stat, triggers["Lambda1"])
    plt.xlabel(stat_label, fontsize=20)
    plt.ylabel(r"$\Lambda_1$", fontsize=20)
    plt.savefig(name)
    plt.close()

    #    p_lambda distributions
    alphas = np.unique(injs["alpha"])
    name = fname + "/cat4_hist_plambda.png"
    nbins = int(len(triggers) ** (1 / 3))
    plt.figure()
    for alpha in alphas:
        index = np.where(all_injs["alpha"] == float(alpha))
        good_triggers = all_triggers[index]
        good_plambda = good_triggers["p_lambda"]
        plt.hist(good_plambda, nbins, histtype="step", label=format(alpha, ".2e"))
    plt.legend()
    plt.xlabel(r"$p_{\Lambda}$")
    plt.savefig(name)
    plt.close()

    # Autopowers of plambda
    snrs = np.column_stack((triggers["snr1"], triggers["snr2"]))
    for i in range(2):
        name = fname + "/cat4_e" + str(i) + "_of_plambda.png"
        plt.figure()
        plt.scatter(stat, snrs[:, i], marker=".", c=log_alpha)
        plt.xlabel(stat_label)
        plt.ylabel(r"$E_I$")
        plt.yscale("log")
        plt.colorbar(label="Amplitude factor")
        #        plt.grid()
        plt.savefig(name)
        #        plt.title('Detection statistic vs energy in ifo')
        plt.close()
