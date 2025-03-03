#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Plotting functions for BKG and ZL postprocessing."""

import os

import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns


def newline(p1, p2, color="b", label=""):
    ax = plt.gca()
    xmin, xmax = ax.get_xbound()

    if p2[0] == p1[0]:
        xmin = xmax = p1[0]
        ymin, ymax = ax.get_ybound()
    else:
        ymax = p1[1] + (p2[1] - p1[1]) / (p2[0] - p1[0]) * (xmax - p1[0])
        ymin = p1[1] + (p2[1] - p1[1]) / (p2[0] - p1[0]) * (xmin - p1[0])

    l = mlines.Line2D([xmin, xmax], [ymin, ymax], color=color, label=label)
    ax.add_line(l)
    return l


def make_detection_statistic_plots(triggers, save_dir, p):
    # SNR_gamma
    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    sns.histplot(triggers["snr_gamma"], ax=ax)
    sns.rugplot(triggers["snr_gamma"], ax=ax)
    ax.set_xlabel(r"$\rm{SNR}_{\Gamma}$", fontsize=20)
    #    plt.title(r'$\rm{SNR}_{\Gamma}$', fontsize=20)
    filename = save_dir + "/snr_gamma.png"
    ax.tick_params(axis="both", labelsize=15)
    plt.savefig(filename)
    plt.close()

    # Lambda
    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    sns.histplot(triggers["Lambda"], ax=ax)
    sns.rugplot(triggers["Lambda"], ax=ax)
    ax.set_xlabel(r"${\Lambda}$", fontsize=20)
    ax.tick_params(axis="both", labelsize=15)
    filename = save_dir + "/Lambda.png"
    plt.savefig(filename)
    plt.close()

    # p_lambda
    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    sns.histplot(triggers["p_lambda"], ax=ax)
    sns.rugplot(triggers["p_lambda"], ax=ax)
    ax.set_xlabel(r"$p_{\Lambda}$", fontsize=20)
    ax.tick_params(axis="both", labelsize=15)
    filename = save_dir + "/plambda.png"
    plt.savefig(filename)
    plt.close()

    # L_lambda
    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    sns.histplot(triggers["L_lambda"], ax=ax)
    sns.rugplot(triggers["L_lambda"], ax=ax)
    ax.set_xlabel(r"$L_{\Lambda}$", fontsize=20)
    ax.tick_params(axis="both", labelsize=15)
    filename = save_dir + "/L_lambda.png"
    plt.savefig(filename)
    plt.close()

    # p_chi

    # residual
    try:
        plt.figure(figsize=(8, 6))
        ax = plt.gca()
        sns.histplot(triggers["residual"], ax=ax)
        sns.rugplot(triggers["residual"], ax=ax)
        ax.set_xlabel(r"$\Sigma_{res}$", fontsize=20)
        #       plt.title(r'Normalized summed residual energies', fontsize=20)
        ax.tick_params(axis="both", labelsize=15)
        filename = save_dir + "/residual.png"
        plt.savefig(filename)
        plt.close()
    except:
        pass


def make_morphology_plots(triggers, save_dir, p):
    stat = triggers[p["DETECTION_STATISTIC"]]
    s = p["DETECTION_STATISTIC"]
    #    t0 = p['START']
    #    tend = p['STOP']

    ratio = triggers["snr1"] / triggers["snr2"]

    # HISTOGRAMS
    # fmean
    fmean = (triggers["fmin"] + triggers["fmax"]) / 2
    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    sns.histplot(fmean, ax=ax)
    sns.rugplot(fmean, ax=ax)
    ax.set_xlabel(r"Mean frequency [Hz]", fontsize=20)
    ax.tick_params(axis="both", labelsize=15)
    filename = save_dir + "/cat1_fmean.png"
    plt.savefig(filename)
    plt.close()

    # duration
    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    sns.histplot(triggers["duration"], ax=ax)
    sns.rugplot(triggers["duration"], ax=ax)
    ax.set_xlabel(r"Duration [s]", fontsize=20)
    #   plt.title(r'Distribution of duration of triggers', fontsize=20)
    ax.tick_params(axis="both", labelsize=15)
    filename = save_dir + "/cat1_duration.png"
    plt.savefig(filename)
    plt.close()

    # snrfrac
    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    sns.histplot(triggers["snrfrac1"], ax=ax)
    sns.rugplot(triggers["snrfrac1"], ax=ax)
    ax.set_xlabel("SNRfrac", fontsize=20)
    #   plt.title(r'Distribution of SNRfrac of triggers', fontsize=20)
    ax.tick_params(axis="both", labelsize=15)
    filename = save_dir + "/cat1_snrfrac1.png"
    plt.savefig(filename)
    plt.close()

    # incoherent energy ratio histo
    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    sns.histplot(ratio, ax=ax)
    sns.rugplot(ratio, ax=ax)
    ax.set_xlabel(r"$E_1/E_2$", fontsize=20)
    #   plt.title(r'Ratio of incoherent energy between detectors', fontsize=20)
    ax.tick_params(axis="both", labelsize=15)
    filename = save_dir + "/cat1_ratio.png"
    plt.savefig(filename)
    plt.close()

    # Vs detection statistic
    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    ax.scatter(triggers["start1"], stat, marker="x", s=1, c="b")
    # ax.set_xlim(t0, tend)
    ax.set_xlabel("GPS start time IFO1", fontsize=20)
    ax.set_ylabel("Detection statistic " + s, fontsize=20)
    ax.set_title("IFO1 start time vs " + s, fontsize=20)
    ax.tick_params(axis="both", labelsize=15)
    filename = save_dir + "/cat2_GPSstart1_vs_" + s + ".png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    ax.scatter(triggers["Lambda1"], stat, marker="x", s=1, c="b")
    # ax.set_xlim(t0, tend)
    ax.set_xlabel(r"$\Lambda_1$", fontsize=20)
    ax.set_ylabel("Detection statistic " + s, fontsize=20)
    ax.tick_params(axis="both", labelsize=15)
    filename = save_dir + "/cat2_Lambda1_vs_" + s + ".png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    ax.scatter(triggers["start2"], stat, marker=".", s=0.5, c="b")
    #    ax.set_xlim(t0, tend)
    ax.set_xlabel("GPS start time IFO2", fontsize=20)
    ax.set_ylabel("Detection statistic " + s, fontsize=20)
    ax.set_title("Shifted start time (IFO2) vs " + s, fontsize=20)
    ax.tick_params(axis="both", labelsize=15)
    filename = save_dir + "/cat2_GPSstart2_vs_" + s + ".png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    ax.scatter(fmean, stat, marker=".", s=0.5, c="b")
    ax.set_xlabel("Mean frequency [Hz]", fontsize=20)
    ax.set_ylabel("Detection statistic " + s, fontsize=20)
    ax.set_title("Mean frequency vs " + s, fontsize=20)
    ax.tick_params(axis="both", labelsize=15)
    filename = save_dir + "/cat2_mf_vs_" + s + ".png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    ax.scatter(triggers["duration"], stat, marker=".", s=0.5, c="b")
    ax.set_xlabel("Duration [s]", fontsize=20)
    ax.set_ylabel("Detection statistic " + s, fontsize=20)
    #    ax.set_title('Duration vs ' + s, fontsize=20)
    ax.tick_params(axis="both", labelsize=15)
    filename = save_dir + "/cat2_dur_vs_" + s + ".png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    ax.scatter(triggers["snrfrac1"], stat, marker=".", s=0.5, c="b")
    ax.set_xlabel("SNRfrac1", fontsize=20)
    ax.set_ylabel("Detection statistic " + s, fontsize=20)
    #    ax.set_title('SNRfrac1 vs ' + s, fontsize=20)
    ax.tick_params(axis="both", labelsize=15)
    filename = save_dir + "/cat2_snrfrac1_vs_" + s + ".png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    ax.scatter(triggers["snrfrac2"], stat, marker=".", s=0.5, c="b")
    ax.set_xlabel("SNRfrac2", fontsize=20)
    ax.set_ylabel("Detection statistic " + s, fontsize=20)
    #    ax.set_title('SNRfrac2 vs ' + s, fontsize=20)
    ax.tick_params(axis="both", labelsize=15)
    filename = save_dir + "/cat2_snrfrac2_vs_" + s + ".png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    ax.scatter(triggers["snr1"], stat, marker=".", s=0.5, c="b")
    ax.set_xlabel(r"$E_1$", fontsize=20)
    ax.set_xscale("log")
    ax.set_ylabel("Detection statistic " + s, fontsize=20)
    #    ax.set_title('Incoherent energy in IFO1 vs ' + s, fontsize=20)
    ax.tick_params(axis="both", labelsize=15)
    filename = save_dir + "/cat2_E1_vs_" + s + ".png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    ax.scatter(triggers["snr2"], stat, marker=".", s=0.5, c="b")
    ax.set_xlabel(r"$E_2$", fontsize=20)
    ax.set_xscale("log")
    ax.set_ylabel("Detection statistic " + s, fontsize=20)
    #    ax.set_title('Incoherent energy in IFO2 vs ' + s, fontsize=20)
    ax.tick_params(axis="both", labelsize=15)
    filename = save_dir + "/cat2_E2_vs_" + s + ".png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    ax.scatter(ratio, stat, marker=".", s=0.5, c="b")
    ax.set_xlabel(r"$E_1 / E_2$", fontsize=20)
    ax.set_ylabel("Detection statistic " + s, fontsize=20)
    ax.set_xscale("log")
    #    ax.set_title('Ratio of incoherent energy between detectors vs ' + s)
    filename = save_dir + "/cat2_ratio_vs_" + s + ".png"
    plt.savefig(filename)
    plt.close()

    # incoherent energy : E1 / E2 vs time
    plt.figure(figsize=(8, 6))
    ax = plt.gca()
    ax.scatter(triggers["start1"], ratio, marker=".", s=0.5, c="b")
    ax.set_xlabel("Start time IFO1", fontsize=20)
    ax.set_ylabel(r"$E_1 / E_2$", fontsize=20)
    #    ax.set_title('Ratio of incoherent energy between detectors vs time')
    filename = save_dir + "/cat2_ratio_vs_start1.png"
    plt.savefig(filename)
    plt.close()

    # SNRfrac1 vs SNRfrac2
    plt.figure(figsize=(8, 6))
    plt.scatter(triggers["snrfrac1"], triggers["snrfrac2"], marker=".", c=stat)
    plt.xlabel(r"SNRfrac1", fontsize=20)
    plt.ylabel(r"SNRfrac2", fontsize=20)
    plt.grid()
    plt.colorbar(label="Detection statistic " + s)
    #   plt.title('SNRfrac1 vs SNRfrac2')
    filename = save_dir + "/cat3_SNRfrac1_vs_SNRfrac2.png"
    plt.savefig(filename)
    plt.close()

    # SNRfrac1 vs time
    plt.figure()
    plt.scatter(triggers["start1"], triggers["snrfrac1"], marker=".", c=stat)
    plt.xlabel(r"Start time IFO1", fontsize=20)
    plt.ylabel(r"SNRfrac1", fontsize=20)
    plt.grid()
    plt.colorbar(label="Detection statistic " + s)
    #   plt.title('SNRfrac1 vs start time IFO1')
    filename = save_dir + "/cat3_SNRfrac1_vs_time.png"
    plt.savefig(filename)
    plt.close()

    # SNRfrac2 vs time
    plt.figure()
    plt.scatter(triggers["start2"], triggers["snrfrac2"], marker=".", c=stat)
    plt.xlabel(r"Start time IFO2")
    plt.ylabel(r"SNRfrac2")
    plt.grid()
    plt.colorbar(label="Detection statistic " + s)
    #   plt.title('SNRfrac2 vs start time IFO2')
    filename = save_dir + "/cat3_SNRfrac2_vs_time.png"
    plt.savefig(filename)
    plt.close()

    # mean frequency vs stat
    plt.figure()
    plt.scatter(fmean, stat, marker=".", c=ratio)
    plt.xlabel(r"Mean frequency [Hz]", fontsize=20)
    plt.ylabel(s, fontsize=20)
    plt.grid()
    plt.colorbar(label="$E_1/E_2$")
    #   plt.title('Mean frequency vs detection statitics' + s)
    filename = save_dir + "/cat3_detection_vs_freq.png"
    plt.savefig(filename)
    plt.close()

    # incoherent energy E1 vs E2
    plt.figure()
    ax = plt.gca()
    fig = plt.gcf()
    im = ax.scatter(triggers["snr1"], triggers["snr2"], marker=".", c=stat)
    ax.set_xlabel(r"$E_1$")
    ax.set_ylabel(r"$E_2$")
    ax.set_xscale("log")
    ax.set_yscale("log")

    t1 = 2
    t2 = 3
    xx = 10000
    p1 = [0, 0]
    p2 = [xx, xx * t1]
    p3 = [xx, xx / t1]
    p4 = [xx, xx * t2]
    p5 = [xx, xx / t2]

    newline(p1, p2, color="r", label="y=2x")
    newline(p1, p3, color="r")
    newline(p1, p4, color="b", label="y=3x")
    newline(p1, p5, color="b")

    fig.colorbar(im, ax=ax, label="Detection statistic " + s)
    plt.legend()
    plt.grid()

    # xmin, xmax = ax.get_xbound()
    # ymin, ymax = ax.get_ybound()
    # plt.xlim(10,xmax)
    # plt.ylim(10,ymax)

    filename = save_dir + "/cat4_snr1_vs_snr2.png"
    plt.savefig(filename)
    plt.close()


def make_sky_plots(triggers, save_dir, p):
    plt.figure(figsize=(10, 6))
    ax = plt.gca()
    bins = ax.hist(triggers["ra"], range=(0, 24))
    mean = np.mean(bins[0])
    std = np.std(bins[0])
    ax.axhline(mean, 0, 1, label="Mean")
    ax.axhline(mean + std, 0, 1, label="Sigma", ls=":", color="black")
    ax.axhline(mean - std, 0, 1, label="Sigma", ls=":", color="black")
    ax.legend(fontsize=20)
    ax.set_xlabel("Right ascension [hrs]", fontsize=20)
    #    ax.set_title('Distribution of right ascension', fontsize=20)
    filename = save_dir + "/ra.png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(10, 6))
    ax = plt.gca()
    decs_rad = (np.pi / 180) * triggers["dec"] + np.pi / 2
    bins = ax.hist(np.cos(decs_rad), range=(-1, 1))
    mean = np.mean(bins[0])
    std = np.std(bins[0])
    ax.axhline(mean, 0, 1, label="Mean")
    ax.axhline(mean + std, 0, 1, label="Sigma", lw=1, ls=":", color="black")
    ax.axhline(mean - std, 0, 1, label="Sigma", lw=1, ls=":", color="black")
    ax.legend(fontsize=20)
    ax.set_xlabel("cos(dec+pi/2)", fontsize=20)
    #    ax.set_title('Distribution of cosinus of declination', fontsize=20)
    filename = save_dir + "/dec.png"
    plt.savefig(filename)
    plt.close()


def make_tf_plots(triggers, save_dir, p):
    ifos = p["IFOS"]
    t_start = p["START"]
    t_end = p["STOP"]
    mf = 0.5 * (triggers["fmin"] + triggers["fmax"])

    # Time vs frequency
    for ifo in ifos:
        start = np.where(
            triggers["ifo1"] == ifo, triggers["start1"], triggers["start2"]
        )
        t = start + triggers["duration"] / 2

        plt.figure(figsize=(16, 9))
        plt.hist2d(
            t, mf, range=[[t_start, t_end], [p["FMIN"], p["FMAX"]]], bins=[100, 200]
        )
        plt.xlabel("Mean GPS time in " + ifo)
        plt.ylabel("Mean frequency")
        plt.colorbar(label="Number of triggers")
        #   plt.title('Density of triggers in the T-F plane')
        filename = save_dir + "/density_tf_" + ifo + ".png"
        plt.savefig(filename)


def make_comparative_plots(triggers1, triggers2, label1, label2, save_dir, p):
    """
    Make comparitive plots of distributions between 2 sets of triggers,
    corresponding to e.g two different cuts.
    Assumption: triggers2 is a subset of triggers1 (e.g triggers1 = noCut,
    triggers2 = passed some cut).

    Parameters
    ----------
    triggers1 : TYPE
        DESCRIPTION.
    triggers2 : TYPE
        DESCRIPTION.
    label1 : TYPE
        DESCRIPTION.
    label2 : TYPE
        DESCRIPTION.
    save_dir : TYPE
        DESCRIPTION.

    Returns
    -------
    None.

    """

    mf1 = 0.5 * (triggers1["fmin"] + triggers1["fmax"])
    mf2 = 0.5 * (triggers2["fmin"] + triggers2["fmax"])
    stat = p["DETECTION_STATISTIC"]

    # T-F distribution
    plt.figure(figsize=(16, 9))
    ax = plt.gca()

    ax.scatter(triggers1["start1"], mf1, label=label1, marker="x", s=0.5, c="b")
    ax.scatter(triggers2["start1"], mf2, label=label2, marker="x", s=0.5, c="r")

    ax.set_xlabel("GPS start time of cluster")
    ax.set_ylabel("Mean frequency [Hz]")
    #    ax.set_title('Time-frequency distribution of clusters')
    ax.legend()

    filename = save_dir + "/tf_distribution_compare.png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(16, 9))
    ax = plt.gca()

    ax.scatter(triggers1["start2"], mf1, label=label1, marker="x", s=0.5, c="b")
    ax.scatter(triggers2["start2"], mf2, label=label2, marker="x", s=0.5, c="r")

    ax.set_xlabel("GPS start time in second detector")
    ax.set_ylabel("Mean frequency [Hz]")
    #    ax.set_title('Time-frequency distribution of clusters with time shifts')
    ax.legend()

    filename = save_dir + "/tf_distribution_compare_ts.png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(16, 9))
    ax = plt.gca()

    ax.scatter(
        triggers1["start1"], mf1, label=label1, marker=".", s=0.5, c=triggers1[stat]
    )
    ax.colorbar(label=stat)

    ax.set_xlabel("GPS start time of cluster")
    ax.set_ylabel("Mean frequency [Hz]")
    #    ax.set_title('Time-frequency distribution for ' + label1)
    ax.legend()

    filename = save_dir + "/tf_distribution_" + label1 + ".png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(16, 9))
    ax = plt.gca()

    ax.scatter(
        triggers2["start1"], mf2, label=label2, marker=".", s=0.5, c=triggers2[stat]
    )
    ax.colorbar(label=stat)

    ax.set_xlabel("GPS start time of cluster")
    ax.set_ylabel("Mean frequency [Hz]")
    #    ax.set_title('Time-frequency distribution for ' + label2)
    ax.legend()

    filename = save_dir + "/tf_distribution_" + label2 + ".png"
    plt.savefig(filename)
    plt.close()

    # Scatter plots: quantity vs detection statistic

    stat1 = triggers1[stat]
    stat2 = triggers2[stat]

    mf1 = 0.5 * (triggers1["fmin"] + triggers1["fmax"])
    mf2 = 0.5 * (triggers2["fmin"] + triggers2["fmax"])

    plt.figure(figsize=(10, 6))
    ax = plt.gca()
    ax.scatter(triggers1["start1"], stat1, label=label1, marker=".", s=0.5, c="b")
    ax.scatter(triggers2["start1"], stat2, label=label2, marker=".", s=0.5, c="r")
    ax.set_xlabel("GPS start time of trigger")
    ax.set_ylabel("Detection statistic " + stat)
    ax.legend()
    #    ax.set_title('Starting time vs ' + stat)
    filename = save_dir + "/GPSstart_vs_" + stat + ".png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(10, 6))
    ax = plt.gca()
    ax.scatter(triggers1["start2"], stat1, label=label1, marker=".", s=0.5, c="b")
    ax.scatter(triggers2["start2"], stat2, label=label2, marker=".", s=0.5, c="r")
    ax.set_xlabel("GPS start time in second detector")
    ax.set_ylabel("Detection statistic " + stat)
    ax.legend()
    #    ax.set_title('Shifted starting time vs ' + stat)
    filename = save_dir + "/GPSstart2_vs_" + stat + ".png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(10, 6))
    ax = plt.gca()

    ax.scatter(mf1, stat1, label=label1, marker=".", s=0.5, c="b")
    ax.scatter(mf2, stat2, label=label2, marker=".", s=0.5, c="r")

    ax.set_xlabel("Mean frequency [Hz]")
    ax.set_ylabel("Detection statistic " + stat)
    ax.legend()
    #    ax.set_title('Mean frequency vs ' + stat)
    filename = save_dir + "/mfvs_" + stat + ".png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(10, 6))
    ax = plt.gca()

    ax.scatter(triggers1["duration"], stat1, label=label1, marker=".", s=0.5, c="b")
    ax.scatter(triggers2["duration"], stat2, label=label2, marker=".", s=0.5, c="r")

    ax.set_xlabel("Duration [s]")
    ax.set_ylabel("Detection statistic " + stat)
    ax.legend()
    #    ax.set_title('Duration vs ' + stat)
    filename = save_dir + "/dur_vs_" + stat + ".png"
    plt.savefig(filename)
    plt.close()

    # Incoherent energies in single detectors
    plt.figure(figsize=(10, 6))
    ax = plt.gca()

    ax.scatter(triggers1["snr1"], stat1, label=label1, marker=".", s=0.5, c="b")
    ax.scatter(triggers2["snr1"], stat2, label=label2, marker=".", s=0.5, c="r")

    ax.set_xlabel(r"$E_1$")
    ax.set_ylabel("Detection statistic " + stat)
    ax.legend()
    #    ax.set_title('Energy in detector 1 vs ' + stat)
    filename = save_dir + "/snr1_vs_" + stat + ".png"
    plt.savefig(filename)
    plt.close()

    plt.figure(figsize=(10, 6))
    ax = plt.gca()

    ax.scatter(triggers1["snr2"], stat1, label=label1, marker=".", s=0.5, c="b")
    ax.scatter(triggers2["snr2"], stat2, label=label2, marker=".", s=0.5, c="r")

    ax.set_xlabel(r"$E_2$")
    ax.set_ylabel("Detection statistic " + stat)
    ax.legend()
    #    ax.set_title('Energy in detector 2 vs ' + stat)
    filename = save_dir + "/snr2_vs_" + stat + ".png"
    plt.savefig(filename)
    plt.close()

    # Residual energy

    plt.figure(figsize=(10, 6))
    ax = plt.gca()

    ax.scatter(triggers1["residual"], stat1, label=label1, marker=".", s=0.5, c="b")
    ax.scatter(triggers2["residual"], stat2, label=label2, marker=".", s=0.5, c="r")

    ax.set_xlabel("Normalized residual energy")
    ax.set_ylabel("Detection statistic " + stat)
    ax.legend()
    #    ax.set_title('Residual energy vs ' + stat)
    filename = save_dir + "/residual_vs_" + stat + ".png"
    plt.savefig(filename)
    plt.close()


def plot_loudest_triggers(triggers, save_dir):
    """Plot ft-maps for a list of triggers.

    Parameters
    ----------
    triggers : [trigger_type]
        Array containing triggers.
    ftmap_name : str
        Type of ftmap to plot [ftmap / ftmap1 / ftmap2].
    """

    some_not_found = False

    try:
        ftmap_files = triggers["ftmap"]
    except Exception as e:
        print(e)
        return
    for i, filename in enumerate(ftmap_files):
        if filename == "unsaved":
            continue
        try:
            os.popen(
                "cp " + filename + " " + save_dir + "/" + os.path.split(filename)[-1]
            )
        except Exception as e:
            print(e)
            some_not_found = True
            continue

    if some_not_found == True:
        print(
            "Warning : Some triggers have not been plotted because their significance was not high \
enough to be saved (see params/bkg.yml)."
        )


def plot_FAR_curve(
    statistic, far, error, x_label=r"$p_{\Lambda}$", title_complement=""
):
    """
    Generate a nice figure of the FAR as a function of the detection statistic.
    """
    fig = plt.figure(figsize=(8, 6))
    ax = plt.gca()
    ax.fill_between(statistic, far - error, far + error, alpha=0.8, color="lightblue")
    ax.plot(statistic, far, lw=2, color="C00")
    ax.set_yscale("log")
    ax.set_ylabel(r"False-alarm rate ($\rm{s}^{-1}$)", fontsize=15)
    ax.set_xlabel(x_label, fontsize=15)
    ax.grid()
    ax.set_title(
        "FAR curve for detection statistic " + x_label + "(" + title_complement + ")"
    )
    # filename = report_dir + "/FAR/far_allCut_" + stat + ".png"
    # plt.savefig(filename)
    ax.tick_params(axis="both", labelsize=15)

    ifar_max = np.max(1 / far)
    ifar_min = np.min(1 / far)

    ifar_marks = np.array(
        [
            86400,
            86400 * 365.25,
            86400 * 365.25 * 10,
            86400 * 365.25 * 50,
            86400 * 365.25 * 100,
        ]
    )
    ifar_labels = np.array(
        [
            "1 per day",
            "1 per year",
            "1 per 10 years",
            "1 per 50 years",
            "1per 100 years",
        ]
    )

    stat_range = np.max(statistic) - np.min(statistic)

    for i in range(len(ifar_marks)):
        if ifar_marks[i] > ifar_min and ifar_marks[i] < ifar_max:
            ax.axhline(1 / ifar_marks[i], 0, 1, ls="dotted", color="black")
            ax.text(
                np.min(statistic) + 0.1 * stat_range,
                1.1 / ifar_marks[i],
                ifar_labels[i],
                fontsize=12,
            )
    plt.close()
    return fig
