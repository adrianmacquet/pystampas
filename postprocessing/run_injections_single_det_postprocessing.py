#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed May 17 10:07:27 2023

@author: amacquet
"""

import argparse
import glob
import os

import numpy as np
import yaml
from generate_html import make_inj_html
from inj_functions import compute_errorbar, compute_hrss50, compute_hrss_at_eff
from inj_plots import plot_efficiency
from loguru import logger
from tqdm import tqdm
from utils import check_dag_metrics, copy_parameter_files, get_analysis_params

from pystampas.ftmap import FTmap
from pystampas.params import read_inj_params, read_params, read_yaml
from vetos import apply_SNRfrac, remove_frequency

# Custom numpy type to store characteristics of injections
inj_type = np.dtype(
    [
        ("alpha", float),
        ("start", float),
        ("ra", float),
        ("dec", float),
        ("iota", float),
        ("psi", float),
        ("found", bool),
        ("snr", float),
    ]
)


def parse_input():
    """Parse user arguments.

    Returns
    -------
    args : argparse.Namespace
        Object that contains arguments.
    """
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "params_file",
        type=str,
        help="Path to parameters file\
                        used by INJ jobs",
    )

    parser.add_argument(
        "threshold",
        type=float,
        help="Threshold on the detection statistic to recover injections",
    )

    parser.add_argument(
        "--skip_associate",
        action="store_true",
        help="Skip associating triggers with injections",
    )

    parser.add_argument(
        "--distance",
        type=float,
        default=1,
        help="Nominal distance for ad hoc waveforms [Mpc]",
    )

    parser.add_argument(
        "--remove_freq",
        nargs="+",
        type=float,
        help="Remove triggers at specific frequencies",
    )
    parser.add_argument(
        "--df", type=float, default=10, help="Frequency range for remove_freq veto"
    )

    parser.add_argument("--SNRfrac", type=float, help="Apply SNRfrac veto")

    args = parser.parse_args()

    return args


cluster_type = np.dtype(
    [
        ("t_start", np.float64),
        ("t_end", np.float64),
        ("fmin", np.float64),
        ("fmax", np.float64),
        ("npix", np.int32),
        ("energy", np.float64),
        ("snrfrac1", np.float64),
        ("tf_ratio", np.float64),
        ("halfduration", np.float64),
        ("file", "U60"),
        ("Lambda", np.float64),
    ]
)


def extract_clusters(folder):
    all_clusters = np.empty(0, dtype=cluster_type)

    cluster_files = glob.glob(folder + "/cluster*")

    for f in cluster_files:
        cluster = FTmap.load(f)
        seeds = cluster.abs().value.flatten()

        npix = max(len(seeds[seeds > 0]), 1)
        energy = np.sum(seeds**2)
        Lambda = energy / np.sqrt(npix)
        frac = np.sum(cluster.abs().value, axis=1) / np.sum(cluster.abs().value)
        frac = np.sort(frac)
        snrfrac = np.sum(frac[-4:])

        # Compute half duration
        frac = np.sum(cluster.abs().value, axis=1) / np.sum(cluster.abs().value)
        pix50 = np.argmin(0.5 - np.cumsum(frac))
        pix50 = len(cluster.times.value) - pix50
        t50 = pix50 * cluster.dt.value

        tf_ratio = (cluster.yspan[1] - cluster.yspan[0]) / (
            cluster.xspan[1] - cluster.xspan[0]
        )
        cluster_descr = (
            cluster.xspan[0],
            cluster.xspan[1],
            cluster.yspan[0],
            cluster.yspan[1],
            npix,
            energy,
            snrfrac,
            tf_ratio,
            t50,
            f,
            Lambda,
        )
        cl = np.array([cluster_descr], dtype=cluster_type)

        all_clusters = np.append(all_clusters, cl)

    return all_clusters


def compute_efficiency(clusters, injections, threshold):
    """Compute detection efficiency for a given waveform."""
    alphas = np.unique(injections["alpha"])

    efficiency = np.zeros(len(alphas))
    errors = np.zeros(len(alphas))

    # Loop over alpha factors
    for j, alpha in enumerate(alphas):
        clusters_alpha = clusters[injections["alpha"] == alpha]
        stat = clusters_alpha["Lambda"]
        n_recovered = len(clusters_alpha[stat >= threshold])
        efficiency[j] = n_recovered / len(clusters_alpha)

        # Compute 1 sigma error bar
        error = compute_errorbar(efficiency[j], n_recovered, len(clusters_alpha))
        errors[j] = error

    order = np.argsort(alphas)
    alphas = np.sort(alphas)
    efficiency = efficiency[order]
    errors = errors[order]

    return alphas, efficiency, errors


args = parse_input()

logger.info("Run injections post-processing for single-detector search...")

# Read parameters and prepare output directories
p = read_params(args.params_file, analysis_type="inj")

report_dir = p.get("INJ_REPORT_DIR", "report/inj")
save_dir = p.get("MERGED_TRIGGERS_DIR", "inj/results")
os.makedirs(report_dir, exist_ok=True)
os.makedirs(save_dir, exist_ok=True)

logger.debug("Output of INJ jobs: " + p.get("INJ_DIR", "inj"))
logger.debug("Report directory: " + report_dir)

inj_params_file = p.get("DAG_DIR", "dag/INJ") + "/injection_parameters.txt"
injections = np.genfromtxt(inj_params_file)

# Create and save a summary of the analysis
analysis_params = get_analysis_params(p)

with open(report_dir + "/analysis_params.yml", "w") as f:
    yaml.dump(analysis_params, f)

# Create summary of vetos applied
vetos = {"noCut": "default"}

# Copy all parameter files into the report directory
os.makedirs(report_dir + "/params", exist_ok=True)
logger.info("Copy all relevant parameter files into " + report_dir + "/params...")
os.popen("cp " + args.params_file + " " + report_dir + "/params")
copy_parameter_files(p, report_dir + "/params")

# Check DAG completion
logger.info("Check that Condor DAG has completed successfuly...")
dag_file = (
    p.get("DAG_DIR", "dag/INJ") + "/" + p.get("DAG_FILE_INJ", "pystampas_inj.dag")
)

metrics = check_dag_metrics(dag_file)

with open(report_dir + "/dag_metric.yml", "w") as f:
    yaml.dump(metrics, f)


# 1 - Extract clusters


# Loop over waveforms injected
waveforms_dic = read_yaml(p["WAVEFORM_LIST"])
waveforms = list(waveforms_dic.keys())

N_inj = p["INJ"]["N_INJ"]
if args.skip_associate == False:
    logger.info("Extract clusters...")

    for wvf in waveforms:
        logger.info("Waveform : " + wvf)

        injections_list = []
        clusters_list = np.empty(0, dtype=cluster_type)

        wvf_dir = p.get("INJ_DIR", "inj") + "/" + wvf
        wvf_params = read_inj_params(wvf)
        alphas = np.array(os.listdir(wvf_dir))
        n_alphas = len(alphas)

        alphas_float = alphas.astype(float)
        sort_order = np.argsort(alphas_float)
        alphas_float = alphas_float[sort_order]
        alphas = alphas[sort_order]
        logger.debug(alphas)
        logger.debug(alphas_float)

        # Loop over amplitude factors (alpha)
        for i in tqdm(range(len(alphas_float))):
            alpha_dir = wvf_dir + "/" + alphas[i]
            alpha = alphas_float[i]

            # Loop over individual injections
            for j in tqdm(range(N_inj)):
                inj_dir = alpha_dir + "/inj_" + str(j)

                # Read and save injection parameters
                snr_file = inj_dir + "/snr_" + str(j) + ".txt"
                snrs = np.loadtxt(snr_file, dtype=str)
                snr = float(snrs[1])

                injj = (
                    alpha,
                    injections[i, 1],
                    injections[i, 1],
                    injections[i, 2],
                    injections[i, 3],
                    injections[i, 4],
                    False,
                    snr,
                )

                inj_start = injections[j, 0]
                inj_stop = inj_start + wvf_params["DURATION"]
                fmin = wvf_params["FMIN"]
                fmax = wvf_params["FMAX"]

                # Read clusters and save the loudest that overlap the injection box
                clusters = extract_clusters(inj_dir)

                if len(clusters) > 0:
                    overlap = (
                        (clusters["t_start"] < inj_stop)
                        & (clusters["t_end"] >= inj_start)
                        & (clusters["fmin"] < fmax)
                        & (clusters["fmax"] > fmin)
                    )

                    matching_clusters = clusters[overlap]
                    if len(matching_clusters) == 0:
                        cluster = np.zeros(1, dtype=clusters.dtype)
                    elif len(matching_clusters) == 1:
                        cluster = matching_clusters[0]
                    else:
                        i = np.nanargmax(matching_clusters["Lambda"])
                        cluster = matching_clusters[i]

                else:
                    cluster = np.zeros(1, dtype=clusters.dtype)

                # Append clusters and injections list
                clusters_list = np.append(clusters_list, cluster)
                injections_list.append(injj)

        # Vetos
        logger.info("Apply vetos if requested")

        clusters_allCut = clusters_list.copy()
        vetos = {}

        if args.remove_freq is not None:
            logger.info("Remove triggers located at the following frequencies:")
            for f in args.remove_freq:
                logger.info(str(f) + " Hz")
                fmean = 0.5 * (clusters_allCut["fmin"] + clusters_allCut["fmax"])
                mask = (fmean >= f - args.df) | (fmean <= f + args.df)
                clusters_allCut[mask]["Lambda"] = 0
                vetos["frequencies"] = args.remove_freq

        if args.SNRfrac is not None:
            mask = clusters_allCut["snrfrac1"] >= args.SNRfrac
            clusters_allCut[mask]["Lambda"] = 0
            vetos["SNRfrac"] = args.SNRfrac

        injections_list = np.array(injections_list, dtype=inj_type)
        filename_clusters = save_dir + "/clusters_" + wvf
        filename_injections = save_dir + "/injections_" + wvf
        np.save(filename_clusters, clusters_allCut)
        np.save(filename_injections, injections_list)

        logger.debug("Saved clusters in " + filename_clusters + ".")
        logger.debug("Saved injections in" + filename_injections + ".")

# Save summary of vetos used
with open(report_dir + "/vetos.yml", "w") as f:
    yaml.dump(vetos, f, sort_keys=False)


# Output: for each waveform, one file containing all injections and one file
# containing all associated clusters (1 to 1 correspondance)

## PART 2 - Compute detection efficiencies and other figures of merit

logger.info("\nCompute detection efficiency for each waveform...")

threshold = float(args.threshold)

# Summary arrays
hrss_90 = []
dist_90 = []
hrss_50 = []
dist_50 = []
hrss_0 = []
dist_0 = []
mean_freqs = []
durations = []

# LOOP OVER WAVEFORMS
for wvf in waveforms:
    logger.debug("Waveform: " + wvf)

    # Prepare report directory (e.g report/adiA/)
    os.makedirs(report_dir + "/" + wvf, exist_ok=True)
    os.makedirs(report_dir + "/" + wvf + "/diagnostic", exist_ok=True)
    os.makedirs(report_dir + "/" + wvf + "/efficiency", exist_ok=True)

    # Get parameters of the waveform (hrss, frequency range... in pystampas/waveforms/'wvf'.yml)
    inj_params = read_inj_params(wvf)

    # Read results
    clusters = np.load("inj/results/clusters_" + wvf + ".npy")
    injections = np.load("inj/results/injections_" + wvf + ".npy")

    # Compute efficiency for each amplitude factor
    alphas = np.sort(np.unique(injections["alpha"]))
    alphas = np.array(alphas).astype(float)
    alphas, efficiency, errors = compute_efficiency(clusters, injections, threshold)

    # Label recovered injection with the field 'found' = True
    found = clusters["Lambda"] >= threshold
    injections["found"][found] = True

    # Get physical quantities from amplitude factors

    # Conversions memo :
    # injected time serie : sqrt(alpha) * h (see pystampas.injections.Injection l 132)
    # hrss ~ h              -> scales like sqrt(alpha)
    # energy ~ (dh / dt)**2 -> scales like alpha
    # distance ~ 1 / h      -> scales like 1 / sqrt(alpha)

    hrss0 = inj_params["HRSS"]  # hrss corresponding to alpha = 1
    hrss = hrss0 * np.sqrt(alphas)

    hrss50 = compute_hrss50(hrss, efficiency, errors)
    alpha50 = (hrss50 / inj_params["HRSS"]) ** 2

    hrss90 = compute_hrss_at_eff(hrss, efficiency, errors, 0.9)
    alpha90 = (hrss90 / inj_params["HRSS"]) ** 2

    # Distance [Mpc]
    distance_adhoc = args.distance
    if distance_adhoc != 0 and inj_params["DISTANCE"] == "adhoc":
        distance0 = distance_adhoc
    else:
        distance0 = inj_params["DISTANCE"]  # Distance corresponding to alpha = 1
    distances = distance0 / np.sqrt(alphas)
    distance50 = distance0 / np.sqrt(alpha50)
    distance90 = distance0 / np.sqrt(alpha90)

    # Make plots
    logger.debug("Make efficiency plots...")
    eff_dir = report_dir + "/" + wvf + "/efficiency"
    os.makedirs(eff_dir, exist_ok=True)

    plot_efficiency(
        hrss,
        efficiency,
        errors,
        "hrss",
        hrss50,
        eff_dir + "/efficiency_hrss_" + str(threshold) + ".png",
    )
    plot_efficiency(
        distances,
        efficiency,
        errors,
        "distance",
        distance50,
        eff_dir + "/efficiency_dist_" + str(threshold) + ".png",
    )

    # Display and save results
    mf = 0.5 * (inj_params["FMIN"] + inj_params["FMAX"])
    mean_freqs.append(mf)
    durations.append(inj_params["DURATION"])

    hrss_50.append(format(hrss50, ".2e"))
    dist_50.append(format(distance50, ".2f"))

    hrss_90.append(format(hrss90, ".2e"))
    dist_90.append(format(distance90, ".2f"))

    hrss_0.append(format(hrss0, ".2e"))
    dist_0.append(format(distance0, ".2f"))
    logger.debug("hrss @50% : " + format(hrss50, ".3e") + ".")
    logger.debug("distance @50% : " + format(distance50, ".3e") + " Mpc.\n")
    data = np.column_stack((alphas, efficiency, errors))
    np.savetxt(
        report_dir + "/" + wvf + "/eff_" + str(threshold) + ".txt",
        data,
        fmt="%.3e %.3f %.5f",
        header="ALPHA \t Efficiency \t Error",
    )

    # End loop over waveforms

# Save summary of results for each waveform
results = np.array(
    [
        waveforms,
        hrss_0,
        dist_0,
        hrss_50,
        dist_50,
        hrss_90,
        dist_90,
        mean_freqs,
        durations,
    ]
)
header = "Waveform hrss0 dist0 energy0 hrss50 dist50 hrss90 dist90 energy50 f0 dur"
np.savetxt(report_dir + "/results.txt", np.transpose(results), fmt="%s", header=header)

logger.info("Generate HTML pages...")
html_dir = p["HTML_DIR"] + "/injections"
make_inj_html(html_dir, report_dir)

logger.success("Post-processing done. See report pages in " + html_dir + ".")
