#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Functions related to stage 1 of the analysis (the clustering step).

Notes
-----
New clustering algorithms should be connected to the main pipeline here, in
the function 'stage1_for_one_window'.
"""

import gc
import os
import socket
import sys
import time

import numpy as np
from loguru import logger

from pystampas.algorithms import KDTree, burstegard, viterbi
from pystampas.algorithms.seedless_multires import SeedlessMultires
from pystampas.cluster import BurstegardCluster, Cluster
from pystampas.ftmap import FTmap
from pystampas.params import read_params, read_yaml
from pystampas.preproc import load_preproc
from pystampas.windows import (compute_total_time,
                               generate_windows_from_segments)


def dag_stage1(params_file="params/bkg.yml", windows_file=None):
    """Set up Condor dag for clustering step (stage 1).

    This will create all the required output directories, split the analysis
    into jobs and generate the main .dag file to submit to Condor.

    If no windows file if given, it will automatically generate a list of
    windows (given segments and windows duration defined in the params file).
    If a windows file is given, it will uses this file instead.

    Each job

    Parameters
    ----------
    params_file : str
        Path to parameters file.

    Notes
    -----
    18/11/2022: one can now set the flag GENERATE_WINDOWS_FROM_SEGMENTS to
    False in the parameters file and give paths to custom windows files for
    each detector of the form:
        WINDOWS_FILE:
            H1: my_windows_H1.txt
            L1: my_windows_L1.txt
    So each detector analyze different windows (this was implemented to analyze
    2 flares of the same object in coincidence).
    """

    logger.info("Set up STAGE1 dag...\n")

    # 1 - Read parameters
    p = read_params(params_file, analysis_type="bkg")
    ifos = p["IFOS"]

    # 2 - Create subdirectories
    dag_dir = p.get("DAG_DIR", "dag/BKG")
    os.makedirs(dag_dir, exist_ok=True)

    output_dir = p.get("CLUSTERS_DIR", "stage1/clusters")

    os.makedirs(output_dir, exist_ok=True)
    project_dir = os.path.split(os.getcwd())[-1]
    scratchPath = "/scratch/" + os.environ.get("USER") + "/" + project_dir

    try:
        os.makedirs(scratchPath + "/logs/stage1", exist_ok=True)
    except (PermissionError, FileNotFoundError, OSError):
        logger.warning(
            "Cannot access /scratch directory. Logs will be written in the current directory."
        )
        os.makedirs("logs/stage1", exist_ok=True)
        scratchPath = "."

    # 3 - Create / read windows file
    win_file = p["WINDOWS_FILE"]

    if p.get("GENERATE_WINDOWS_FROM_SEGMENTS", True) == True and windows_file == None:
        logger.debug("Generate windows list from segments...")

        segments_file = p.get("SEGMENTS_FILE", None)
        try:
            segments = np.loadtxt(segments_file, ndmin=2, usecols=(1, 2))
        except Exception:
            logger.warning("Segments file " + str(segments_file) + " not found")
            logger.info("A continuous data segment will be taken.")
            segments = np.array([[p["START"], p["STOP"]]])

        buffer = p.get("TIME_BUFFER", 0) * np.max(p["DELTA_T"]) + p.get("HP_BUFFER", 2)

        # Manage segments to exclude (on-source window, adhoc cuts...)
        exclude_segments = np.empty((0, 2))

        if "EXCLUDE_SEGMENTS" in p:
            exclude_segments = np.append(
                exclude_segments, np.array(p["EXCLUDE_SEGMENTS"]), axis=0
            )

        if p.get("DO_REMOVE_SEGMENTS", False) == True:
            bad_segments = np.loadtxt(p["TIME_NOTCH_FILE"], ndmin=2)
            exclude_segments = np.append(exclude_segments, bad_segments, axis=0)

        if len(exclude_segments) > 0:
            logger.info(
                "The following time segments have been removed from the analysis:"
            )
            print(exclude_segments)
            for segment in exclude_segments:
                logger.info(
                    "[" + format(segment[0], ".0f") + " " + format(segment[1], ".0f")
                )

        wins = generate_windows_from_segments(
            segments,
            p["MAP_DUR"],
            start=p["START"],
            stop=p["STOP"],
            overlap=p["OVERLAP"],
            buffer=buffer,
            exclude=exclude_segments,
        )
        N_win = len(wins)

        np.savetxt(win_file, wins, fmt="%.0f")

    elif windows_file != None:
        # Use windows file given in command line
        logger.debug("Use windows defined in " + windows_file + ".")
        wins = np.loadtxt(windows_file, usecols=(0, 1), ndmin=2)
        N_win = len(wins)

        np.savetxt(win_file, wins, fmt="%.0f")

    else:
        # Use windows files given in parameters file. One windows file for each detector
        windows = {}
        for k, v in win_file.items():
            windows[k] = np.loadtxt(v, ndmin=2)
            wins = np.loadtxt(v, ndmin=2)
            N_win = len(wins)

    total_time = compute_total_time(wins)
    logger.info("Total number of windows: " + str(N_win) + ".")
    logger.info(
        "Duration of data processed : " + format(total_time / 86400, ".2f") + " day(s)."
    )

    with open(dag_dir + "/observing_time.txt", "w") as f:
        f.write(str(total_time) + "\n")
        f.write(str(len(wins)) + "\n")

    # 4 - Create and write the dag file : 1 job = JOB_SIZE windows to process.
    jobId = 1
    dag_file = dag_dir + "/" + p.get("DAG_FILE_STAGE1", "pystampas_stage1.dag")
    with open(dag_file, "w") as f:
        for ifo in ifos:
            wstart = 0
            wstop = -1
            while wstop < N_win - 1:
                wstop = min(wstop + p["JOB_SIZE_STAGE1"], N_win - 1)

                f.write("JOB " + str(jobId) + " dag/pystampas_stage1.sub \n")
                f.write("RETRY " + str(jobId) + " 1 \n")
                f.write("VARS " + str(jobId) + " ")
                f.write('CMD="--job_stage1" ')
                f.write('IFO= "' + str(ifo) + '" ')
                f.write('START_WIN="' + str(wstart) + '" ')
                f.write('STOP_WIN="' + str(wstop) + '" ')
                f.write('JOB_ID="' + str(jobId) + '" ')
                f.write('PARAMS_FILE="' + str(params_file) + '" ')
                f.write('STAMPASDIR="' + str(os.environ["STAMPASDIR"]) + '" ')
                f.write('scratchPath="' + scratchPath + '" ')
                f.write('PROJECT_DIR="' + str(os.environ["PWD"]) + '" ')
                f.write('USER="' + str(os.environ["USER"]) + '" ')

                f.write("\n \n")
                jobId = jobId + 1
                wstart = wstop + 1
        # Add postprocessing job (merge clusters)
        f.write("JOB " + str(jobId) + " dag/run_stage1_postprocessing.sub \n")
        f.write("RETRY " + str(jobId) + " 1 \n")
        f.write("VARS " + str(jobId) + " ")
        f.write('JOB_ID="' + str(jobId) + '" ')
        f.write('PARAMS_FILE="' + str(params_file) + '" ')
        f.write('scratchPath="' + scratchPath + '" ')
        f.write('PROJECT_DIR="' + str(os.environ["PWD"]) + '" ')
        f.write('USER="' + str(os.environ["USER"]) + '" ')
        f.write("\n \n")

        parents = np.arange(1, jobId, 1)
        f.write("PARENT ")
        for iD in parents:
            f.write(str(int(iD)) + " ")
        f.write("CHILD " + str(int(jobId)))

    logger.success(
        "Dag file created : " + dag_file + " contains " + str(jobId - 1) + " job(s).\n"
    )
    logger.info("To run the dag: condor_submit_dag " + dag_file + ".\n")


def job_stage1(ifo, start_win, stop_win, jobId, params_file):
    """Function called by STAGE1 Condor jobs.

    One job runs a clustering algorithm on a given number of windows from a
    given detector. Clusters are saved in the project directory under the path
    specified in the parameters file.

    Parameters
    ----------
    ifo : str
        Name of the detector.
    start_win : int
        Index of the first window to process.
    stop_win : int
        Index of the last window to process.
    jobId : int
        Index of the job in the dag.
    params_file : str
        Path to parameters file to use.
    """

    logger.debug("Hostname: " + os.uname()[1] + "\n")
    logger.debug("Hostname2: " + socket.getfqdn() + "\n")

    t0 = time.time()
    logger.info(
        "Run STAGE1 job for detector "
        + ifo
        + " and windows "
        + str(start_win)
        + " to "
        + str(stop_win)
        + "...\n"
    )

    p = read_params(params_file, analysis_type="bkg")
    folder = p.get("CLUSTERS_DIR", "stage1/clusters") + "/" + ifo
    os.makedirs(folder, exist_ok=True)

    # Read windows file
    if type(p["WINDOWS_FILE"]) is dict:
        win_file = p["WINDOWS_FILE"][ifo]
    else:
        win_file = p["WINDOWS_FILE"]

    logger.debug("Windows file: " + win_file)
    try:
        wins = np.loadtxt(win_file, ndmin=2)
    except OSError as error:
        print(error)
        logger.error("Error : impossible to read windows file " + win_file + ".")
        sys.exit(1)

    # Loop over windows to analyze
    for i in range(start_win, stop_win + 1):
        current_win = wins[i]

        # Load (or build) list of ft-maps (several resolutions)
        ftmaps = load_preproc(ifo, current_win[0], current_win[1], p, jobId)

        # Call clustering algorithm
        clusters = stage1_for_one_window(ftmaps, ifo, current_win[0], current_win[1], p)

        # Save clusters on disk
        if len(clusters) > 0 and p.get("SAVE_CLUSTERS", True) == True:
            win_folder = folder + "/" + format(i, "05")
            os.makedirs(win_folder, exist_ok=True)

            for j, cl in enumerate(clusters):
                fname = win_folder + "/cluster_" + str(i) + "_" + str(j) + ".npz"
                if not os.path.exists(fname):
                    cl.save(fname)

        del ftmaps, clusters
        gc.collect()

    t1 = time.time()
    logger.success("Job done in " + str((t1 - t0) / 60) + " min.")


def stage1_for_one_window(ft_maps, ifo, start, stop, p):
    """Run a clustering algorithm over a given window.

    The clustering algorithms currently available are burstegard and seedless.
    The one to use should be defined in the parameters dictionary 'p'.

    Parameters
    ----------
    ft_maps : [FTmap]
        List / array of FTmaps (or gwpy Spectrogram objects). Each ftmap should
        represent the same time series with different FFT resolution.
    ifo : str
        Name of the detector.
    start : float
        Window start GPS time.
    stop : float
        Window end GPS time.
    p : dict
        Dictionary containing parameters for clustering

    Returns
    -------
    all_clusters : [pystampas.ftmao.FTmap]
        Array of clusters extracted (under the form of ftmaps).
    """

    logger.info(
        "Stage 1 (clustering) for window "
        + ifo
        + " ["
        + str(start)
        + " "
        + str(stop)
        + "]"
    )

    # Call clustering algorithm
    cluster_method = p["CLUSTERING_ALGORITHM"]

    logger.info("Clustering algorithm: " + cluster_method)

    # Read clustering parameters file
    cluster_params = read_yaml(p["CLUSTER_PARAMS_FILE"])
    all_clusters = []
    # ftmap = FTmap.concatenate(ftmaps)
    # -- BURSTEGARD --#
    if cluster_method == "burstegard":
        thr = cluster_params["THR"]
        x_radius = cluster_params["X_RADIUS"]
        y_radius = cluster_params["Y_RADIUS"]
        min_pix = cluster_params["MIN_PIXEL"]

        # If MERGE_CLUSTERS is required burstegard is run with a lower 'min_pix' parameter
        # so it extracts smaller clusters that may be merged together
        if cluster_params.get("DO_MERGE_CLUSTERS", False) == True:
            max_time = cluster_params["MERGE_CLUSTERS"]["MAX_DT"]
            max_freq = cluster_params["MERGE_CLUSTERS"]["MAX_DF"]
            final_min_pix = cluster_params["MERGE_CLUSTERS"]["FINAL_MIN_PIX"]
            clusters = burstegard.burstegard(ft_maps, thr, x_radius, y_radius, min_pix)
            new_clusters = BurstegardCluster.merge_splitted_clusters(
                clusters, max_time, max_freq
            )
            # Apply final 'min_pix' selection
            npix = np.array([cl.nb_pix for cl in new_clusters])
            good_i = np.where(npix >= final_min_pix)
            clusters = new_clusters[good_i]

        # Without MERGE_CLUSTER
        else:
            clusters = burstegard.burstegard(ft_maps, thr, x_radius, y_radius, min_pix)

        for cl in clusters:
            cl_ftmap = cl.reconstruct_ftmap()
            all_clusters.append(cl_ftmap)

    # -- SEEDLESS --#
    elif cluster_method == "seedless":
        ftmap = FTmap.concatenate(ft_maps)

        settings_file = p["CLUSTER_PARAMS_FILE"]
        settings = read_yaml(settings_file)

        settings["delta_t"] = ftmap.dt.value
        settings["delta_f"] = ftmap.df.value
        settings["n_time"] = len(ftmap.times)
        settings["n_freq"] = len(ftmap.frequencies)
        settings["fmin"] = ftmap.f0.value
        seedless = SeedlessMultires(settings)
        loudest_snrs, loudest_B1, loudest_B2 = seedless.bezier_clusters(
            ftmap.abs().value ** 2
        )
        clusters = seedless.reconstruct_bezier_clusters(ftmap.value)
        n_clusters = clusters.shape[0]

        for i in range(n_clusters):
            cluster = FTmap(
                clusters[i, :, :],
                t0=ftmap.t0,
                f0=ftmap.f0,
                dt=ftmap.dt,
                df=ftmap.df,
            )
            cluster = cluster.crop_zeros()

            dur = cluster.xspan[1] - cluster.xspan[0]
            if dur >= seedless.bezier_mindur and dur <= seedless.bezier_maxdur:
                all_clusters.append(cluster)
            else:
                all_clusters.append(cluster)

    elif cluster_method == "KDTree":
        x_radius = cluster_params["X_RADIUS"]
        y_radius = cluster_params["Y_RADIUS"]
        min_pix = cluster_params["MIN_PIXEL"]
        thr = cluster_params["THR"]

        # If MERGE_CLUSTERS is required burstegard_KDTree is run with a lower 'min_pix' parameter
        # so it extracts smaller clusters that may be merged together
        logger.debug("Clustering pixels")
        if cluster_params.get("DO_MERGE_CLUSTERS", False) == True:
            max_time = cluster_params["MERGE_CLUSTERS"]["MAX_DT"]
            max_freq = cluster_params["MERGE_CLUSTERS"]["MAX_DF"]
            final_min_pix = cluster_params["MERGE_CLUSTERS"]["FINAL_MIN_PIX"]

            clusters = KDTree.KDTree(ft_maps, x_radius, y_radius, min_pix)

            new_clusters = BurstegardCluster.merge_splitted_clusters(
                clusters, max_time, max_freq
            )
            # Apply final 'min_pix' selection
            npix = np.array([cl.nb_pix for cl in new_clusters])
            good_i = np.where(npix >= final_min_pix)
            clusters = new_clusters[good_i]

        # Without MERGE_CLUSTER
        else:
            clusters = KDTree.KDTree(ft_maps, x_radius, y_radius, min_pix)
        logger.debug("Reconstructing ftmaps")
        for cl in clusters:
            cl_ftmap = cl.reconstruct_ftmap()
            all_clusters.append(cl_ftmap)

        logger.info(str(len(clusters)) + " cluster(s) found by KDTree.")

    elif cluster_method == "Viterbi":
        ftmap = FTmap.concatenate(ft_maps)
        viterbi_clustering = viterbi.Viterbi(cluster_params)
        clusters = viterbi_clustering.run(ftmap)
        all_clusters.extend(clusters)

    logger.info(str(len(all_clusters)) + " cluster(s) extracted in total.")

    final_clusters = []
    thr = cluster_params.get("SAVE_THRESHOLD", 0)
    if thr > 0:
        logger.info("Discard clusters with Lambda lower than " + format(thr, ".1f"))
        for i, cl in enumerate(all_clusters):
            pixs = cl.abs().value.flatten() ** 2
            summed_Y = np.sum(pixs)
            npix = len(pixs[pixs > 0])
            Lambda = summed_Y / np.sqrt(npix)
            if Lambda > thr:
                final_clusters.append(cl)

        logger.info(str(len(final_clusters)) + " cluster(s) to be saved.")

    else:
        final_clusters = all_clusters

    # final_clusters contains FTmap objects. We transorm them into ligther Cluster objects
    light_clusters = []
    for cl in final_clusters:
        light_clusters.append(Cluster(ftmap=cl))

    return light_clusters


# def apply_cluster_selection(clusters, selection_params):
#     n_initial = len(clusters)

#     if "MIN_DURATION" in selection_params:
#         min_dur = selection_params["MIN_DURATION"]
#         duration = np.array(list(cl.duration for cl in clusters))

#         i_good = np.where(duration >= min_dur)
#         clusters = clusters[i_good]
#         n_vetoed = len(clusters) - n_initial
#         print(str(n_vetoed) + " cluster(s) rejected because of MIN_DURATION")
#     if "FREQUENCY_ZONES" in selection_params:
#         freqs = selection_params["FREQUENCY_ZONES"]
#         clusters = select_by_frequency(clusters, freqs)

#     return clusters


# def select_by_frequency(clusters, freqs):
#     """Select clusters by frequency zones.

#     Parameters
#     ----------
#     clusters : [pystampas.cluster.Cluster]
#         Array of Cluster objects
#     freqs : [float]
#         1d array containing frequency zones definitions (e.g [30, 120, 2000])
#     """

#     print("Select clusters by frequency zone")

#     mean_frequency = np.array(list(0.5 * (cl.fmin + cl.fmax) for cl in clusters))
#     selected_clusters = np.empty(0, dtype=Cluster)

#     for i in range(len(freqs) - 1):
#         print("Frequency range : [" + str(freqs[i]) + "-" + str(freqs[i + 1]), "] Hz")
#         i_good_clusters = np.where(
#             (mean_frequency >= freqs[i]) & (mean_frequency < freqs[i + 1])
#         )
#         good_clusters = clusters[i_good_clusters]
#         if len(good_clusters) == 0:
#             continue
#         print(str(len(good_clusters) - 1) + " eliminated.")
#         energy = list(cl.compute_snr() for cl in good_clusters)
#         loudest = np.argmax(energy)
#         selected_clusters = np.append(selected_clusters, good_clusters[loudest])

#     return selected_clusters
