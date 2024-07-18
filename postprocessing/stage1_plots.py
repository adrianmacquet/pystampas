#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
This module contains functions to generate diagnostic plots for Stage 1. 
These functions are called by the script "run_stage1_postprocessing.py".
"""

import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns


# Generic plots
def plot_distribution_sns(variable, name, filename, log=False):
    """
    Generate and save histogram of a given variable.

    Parameters
    ----------
    variable : [float]
        Array containing the variable to plot.
    name : str
        Name of the variable.
    filename : str
        Path to output png file.
    log : bool, optional
        Plot in log scale. The default is False.

    Returns
    -------
    None.
    """

    plt.figure(figsize=(16, 9))
    ax = plt.gca()
    sns.histplot(variable, ax=ax)
    sns.rugplot(variable, ax=ax)
    ax.set_xlabel(name)
    if log == True:
        plt.xscale("log")
    plt.title("Distribution of " + name)
    plt.savefig(filename)
    plt.close()


def plot_vs(var1, var2, name1, name2, filename, xlog=False, ylog=False):
    """
    Generate and save a scatter plot comparing two variables.

    Parameters
    ----------
    var1 : [float]
        Array containing the variable to plot in x-axis.
    var1 : [float]
        Array containing the variable to plot in y-axis.
    name1 : str
        Name of the x-axis variable.
    name2 : str
        Name of the y-axis variable.
    filename : str
        Path to output png file.
    xlog : bool, optional
        Set log scale for x-axis. The default is False.
    ylog : bool, optional
        Set log scale for y-axis. The default is False.

    Returns
    -------
    None.
    """

    plt.figure()
    ax = plt.gca()
    ax.scatter(var1, var2, marker="x", s=1, color="orange")
    ax.set_ylabel(name2, fontsize=15)
    ax.set_xlabel(name1, fontsize=15)
    ax.tick_params(labelsize=12)
    if xlog == True:
        ax.set_xscale("log")
    if ylog == True:
        ax.set_yscale("log")
    ax.grid(which="both")
    plt.tight_layout()
    plt.savefig(filename)
    plt.close()


def make_stage1_diag_plots(clusters, diagnostic_dir):
    """
    Generate diagnostic plots for stage 1.

    Parameters
    ----------
    clusters: [cluster_dtype]
        Numpy structured array containing the list of clusters.
    diagnostic_dir : str
        Path to output directory.

    Returns
    -------
    None.
    """

    dur = clusters["t_end"] - clusters["t_start"]
    fmean = 0.5 * (clusters["fmin"] + clusters["fmax"])
    df = clusters["fmax"] - clusters["fmin"]

    # Interesting variables to visualize
    variables = [
        "energy",
        "t_start",
        "fmin",
        "fmax",
        "snrfrac1",
        "npix",
        "duration",
        "frequency_range",
        "fmean",
    ]

    # Plot histogram of each variable
    for var in variables:
        if var == "duration":
            values = dur
        elif var == "frequency_range":
            values = df
        elif var == "fmean":
            values = fmean
        else:
            values = clusters[var]
        name = var
        filename = diagnostic_dir + "/distribution_" + var + ".png"
        if var == "energy":
            plot_distribution_sns(values, name, filename, log=True)
        else:
            plot_distribution_sns(values, name, filename, log=False)

    # Plot each variable vs autopower ('energy')
    varY = clusters["energy"]
    nameY = "Autopower"
    for var in variables:
        if var == "energy":
            continue
        elif var == "duration":
            values = dur
        elif var == "frequency_range":
            values = df
        elif var == "fmean":
            values = fmean
        else:
            values = clusters[var]

        filename = diagnostic_dir + "/vs_autopower_" + var + ".png"
        plot_vs(values, varY, var, nameY, filename, ylog=True)

    # Plot Time-frequency distribution of clusters
    plt.figure()
    fmean = (clusters["fmin"] + clusters["fmax"]) / 2
    tmean = (clusters["t_start"] + clusters["t_end"]) / 2
    plt.scatter(tmean, fmean, marker="x", s=0.5, c=np.log10(clusters["energy"]))
    plt.colorbar(label=r"$\log E$")
    plt.xlabel("GPS time [s]")
    plt.ylabel("frequency [Hz]")
    plt.title("Clusters repartition in TF plane")
    fname = diagnostic_dir + "/tf_distribution.png"
    plt.savefig(fname)
    plt.close()

    # Additional plots
    plt.figure()
    plt.scatter(dur, fmean, marker="x", s=0.5)
    plt.yscale("log")
    plt.xlabel("Duration [s]")
    plt.ylabel("Mean frequency [Hz]")
    plt.savefig(diagnostic_dir + "/fmean_vs_dur.png")

    plt.figure()
    plt.scatter(dur, df, marker="x", s=0.5)
    plt.yscale("log")
    plt.xlabel("Duration [s]")
    plt.ylabel("Frequency range [Hz]")
    plt.savefig(diagnostic_dir + "/df_vs_dur.png")


def generate_stage1_plots_DQFlags(good_clusters, bad_clusters, diagnostic_dir):
    mf_good = 0.5 * (good_clusters["fmin"] + good_clusters["fmax"])
    mf_bad = 0.5 * (bad_clusters["fmin"] + bad_clusters["fmax"])

    df_good = -(good_clusters["fmin"] - good_clusters["fmax"])
    df_bad = -(bad_clusters["fmin"] - bad_clusters["fmax"])

    # Frequency / Energy
    plt.figure()
    plt.scatter(
        mf_good, good_clusters["energy"], marker="x", s=1, label="Passed DQFlags"
    )
    plt.scatter(mf_bad, bad_clusters["energy"], marker="x", s=1, label="Failed DQFlags")
    plt.legend()

    plt.yscale("log")
    plt.xlabel("Mean frequency [Hz]")
    plt.ylabel(r"$E$")
    plt.savefig(diagnostic_dir + "/DQ_fvsE.png")

    # Time / Energy
    plt.figure()
    plt.scatter(
        good_clusters["t_start"],
        good_clusters["energy"],
        marker="x",
        s=1,
        label="Passed DQFlags",
    )
    plt.scatter(
        bad_clusters["t_start"],
        bad_clusters["energy"],
        marker="x",
        s=1,
        label="Failed DQFlags",
    )
    plt.legend()

    plt.yscale("log")
    plt.xlabel("GPS time [s]")
    plt.ylabel(r"$E$")
    plt.savefig(diagnostic_dir + "/DQ_TimevsE.png")

    # Time-frequency distribution
    plt.figure()
    plt.scatter(
        good_clusters["t_start"], mf_good, marker="x", s=1, label="Passed DQFlags"
    )
    plt.scatter(
        bad_clusters["t_start"], mf_bad, marker="x", s=1, label="Failed DQflags"
    )
    plt.legend()
    plt.xlabel("GPS time [s]")
    plt.ylabel("frequency [Hz]")
    plt.title("Clusters repartition in TF plane")
    fname = diagnostic_dir + "/DQ_tf_distribution.png"
    plt.savefig(fname)
    plt.close()

    # Distribution in df
    plt.figure()
    plt.scatter(
        df_good, good_clusters["energy"], marker="x", s=1, label="Passed DQFlags"
    )
    plt.scatter(df_bad, bad_clusters["energy"], marker="x", s=1, label="Failed DQFlags")
    plt.legend()
    plt.yscale("log")
    plt.xlabel("Frequency width [Hz]")
    plt.ylabel(r"$E$")
    plt.savefig(diagnostic_dir + "/DQ_e_vs_df.png")

def make_gating_plots(gates, save_dir):
    

    gates_t0 = np.mean(gates, axis=1)
    gates_dur = np.diff(gates, axis=1)
    
    plt.figure()
    plt.scatter(
        gates_t0, gates_dur
    )
    plt.xlabel("GPS time [s]")
    plt.ylabel("Gate duration [s]")
    plt.savefig(save_dir + "/gates.png")


