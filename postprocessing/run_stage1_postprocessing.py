#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Post-processing script for STAGE1 dag (clustering in single-detector ft-maps).

The following steps are performed:
- Check the output of the DAG
- Merge clusters extracted by each job
- Remove clusters in double (because of windows overlapping)
- Make diagnostic plots
- Save properties of loudest clusters
- Plot ft-maps of loudest clusters
- Generate HTML report pages

Parameters
----------
params_file : str
    Path to parameters file used for the STAGE1 dag (e.g params/bkg.yml).

--skip_merge : bool, optional
    Skip the merge clusters step.
    
--skip_merge : bool, optional
    Do not make diagnostic plots.
    
--n_loudest : int, optional
    Number of loudest clusters to display. Default is 100.
Notes
-----
This script is automatically run by Condor at the end of a STAGE1 dag.

"""

import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
import yaml
from bkg_functions import merge_stage1_clusters, remove_double_clusters
from gwpy.segments import Segment
from html_pages import HTMLReport
from loguru import logger
from stage1_plots import make_gating_plots, make_stage1_diag_plots
from utils import (check_dag_metrics, copy_parameter_files,
                   extract_gated_times, get_analysis_params)

from pystampas.cluster import Cluster
from pystampas.params import read_params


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
used by stage 1 jobs",
    )

    parser.add_argument(
        "--skip_plots", action="store_true", help="Skip making diagnostic plots"
    )

    parser.add_argument(
        "--skip_merge", action="store_true", help="Skip merging triggers"
    )
    parser.add_argument(
        "--n_loudest",
        type=int,
        help="Maximal number of clusters to display",
        default=100,
    )

    args = parser.parse_args()

    return args


def remove_coincident_clusters(clusters, segments):
    """
    Remove cluster that overlap with a given list of segments.

    Parameters
    ----------
    clusters : numpy structured array
        List of clusters.
    segments : numpy array
        List of segments.

    Returns
    -------
    non_coincident_clusters : numpy structured array
        List of clusters that do not overlap any segment.
    """
    # segments = np.column_stack((segments[:,1], segments[:,2]))
    vetoed_segments = segments
    # print(vetoed_segments)
    non_coincident_clusters = np.empty(0, dtype=clusters.dtype)
    for cl in clusters:
        s = Segment(cl["t_start"], cl["t_end"])
        if vetoed_segments.intersects_segment(s) == False:
            non_coincident_clusters = np.append(non_coincident_clusters, cl)

    return non_coincident_clusters


logger.info("Run post-processing for STAGE1 dag...")

args = parse_input()

# Read parameters and prepare output directories
p = read_params(args.params_file, analysis_type="bkg", check=False)

save_dir = p.get("MERGED_CLUSTERS_DIR", "stage1/results")
report_dir = p.get("STAGE1_REPORT_DIR", "report/stage1")

os.makedirs(save_dir, exist_ok=True)
os.makedirs(report_dir, exist_ok=True)

logger.debug("Output of STAGE1 jobs: " + p.get("CLUSTERS_DIR", "stage1/clusters"))
logger.debug("Path to merged clusters: " + save_dir)
logger.debug("Report directory: " + report_dir)

# Check DAG completion
logger.info("Check that Condor DAG has completed successfuly...")
dag_file = (
    p.get("DAG_DIR", "dag/BKG") + "/" + p.get("DAG_FILE_STAGE1", "pystampas_stage1.dag")
)
metrics = check_dag_metrics(dag_file)

with open(report_dir + "/dag_metric.yml", "w") as f:
    yaml.dump(metrics, f)

# Copy parameter files into the report directory
os.makedirs(report_dir + "/params", exist_ok=True)
logger.info("Copy all relevant parameter files into " + report_dir + "/params...")
os.popen("cp " + args.params_file + " " + report_dir + "/params")
copy_parameter_files(p, report_dir + "/params")

ifos = p["IFOS"]
with open(p["DAG_DIR"] + "/observing_time.txt", "r") as f:
    data = f.read().splitlines()
    obs_time = float(data[0])
    n_wins = int(data[1])

# Create and save a summary of the analysis
analysis_params = get_analysis_params(p)

with open(report_dir + "/analysis_params.yml", "w") as f:
    yaml.dump(analysis_params, f)

# Merge clusters and plot distributions for each detector
for ifo in ifos:
    logger.info("Analyze clusters for ifo " + ifo + "...")

    # Skip merge clusters if it has already been done
    if args.skip_merge == True:
        filename = save_dir + "/clusters_" + ifo + "_noCut.npy"
        clusters = np.load(filename)
        logger.info("Read merger clusters from " + filename + ".")
    else:
        logger.info("Merge clusters...")
        clusters = merge_stage1_clusters(p.get("CLUSTERS_DIR", "stage1/clusters"), ifo)
        logger.info(str(len(clusters)) + " clusters extracted. \n")
        logger.info("Remove double...")
        clusters = remove_double_clusters(clusters)
        logger.info(str(len(clusters)) + " clusters remaining. \n")

        filename = save_dir + "/clusters_" + ifo + "_noCut"
        np.save(filename, clusters)
        logger.success("Clusters saved in " + filename + ".npy")

    n_clusters_noCut = len(clusters)

    # Save summary of results
    results = {
        "Number of clusters extracted": n_clusters_noCut,
        "Observing time (s)": obs_time,
        "Total number of windows": n_wins,
    }

    # Get gating information
    gates_info_dir = p["PREPROC_DIR"] + "/gates"

    if os.path.exists(gates_info_dir):
        logger.info("Get gating information")
        gates = extract_gated_times(gates_info_dir, ifo)
        gated_time = np.sum(np.diff(gates, axis=1))
        logger.info(
            "Total gated time for ifo " + ifo + ": " + format(gated_time, ".0f") + "s."
        )
        results["Gated time"] = float(gated_time)

        gates_dur = np.diff(gates, axis=1)
        n_gated_windows = np.sum(gates_dur >= p["MAP_DUR"])
        logger.info("Number of windows self-gated: " + format(n_gated_windows, ".0f"))
        results["Number of self-gated windows"] = int(n_gated_windows)

    else:
        logger.warning("Gating information not found.")

    with open(report_dir + "/results_stage1_" + ifo + ".yml", "w") as f:
        yaml.dump(results, f, sort_keys=False)

    if args.skip_plots == False:
        logger.info("Generate diagnostic plots...")
        diag_dir = report_dir + "/" + ifo + "/diagnostic"
        os.makedirs(diag_dir, exist_ok=True)
        make_stage1_diag_plots(clusters, diag_dir)

        if "Gated time" in results.keys():
            make_gating_plots(gates, diag_dir)

        logger.info("Plot ft-map of loudest clusters...")
        foldername = report_dir + "/" + ifo + "/loudest"
        os.makedirs(foldername, exist_ok=True)
        i_sort = np.argsort(clusters["SNR"])
        clusters_sorted = clusters[i_sort]
        n_loudest = args.n_loudest
        if n_loudest == 0:
            n_loudest = len(clusters)
        n_loudest = int(min(n_loudest, len(clusters)))
        loudest_clusters = clusters_sorted[-n_loudest:]
        loudest_clusters = np.flip(loudest_clusters)
        np.save(foldername + "/loudest_clusters_allCut.npy", loudest_clusters)
        for i in range(n_loudest):
            print(str(i), end="\r")
            f = loudest_clusters[i]["file"]
            cl = Cluster.load(f)
            ftmap = cl.reconstruct_ftmap()
            filename = foldername + "/cluster_" + str(i) + ".png"
            fig, ax = ftmap.abs().plot()
            plt.savefig(filename)
            plt.close()

        logger.info("Generate html pages...")
        # html_dir = p["HTML_DIR"] + "/stage1"
        # make_stage1_html(html_dir, report_dir, ifo)
        HTMLReport(p["HTML_DIR"], "report", analysis="stage1", ifos=p["IFOS"])

logger.success("Done running post-processing for STAGE 1.")
