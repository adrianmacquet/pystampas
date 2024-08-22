#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
This module contains functions to run a targeted search with the initial
STAMP implementation, that is by computing the cross-correlated ft-maps before
running the clustering algorithm.
"""
import gc
import os
import sys

import matplotlib.pyplot as plt
import numpy as np

from pystampas.algorithms.burstegard import burstegard
from pystampas.algorithms.seedless_multires import SeedlessMultires
from pystampas.cluster import Cluster
from pystampas.ftmap import FTmap
from pystampas.params import read_params, read_yaml
from pystampas.preproc import load_preproc
from pystampas.trigger import Trigger, trigger_2det_type
from pystampas.windows import (compute_total_time,
                               generate_windows_from_segments)


def analyze_window(ifo1, ifo2, t_start1, t_end1, t_start2, t_end2, p):
    """
    Analyze a window using the single stage implementation (not Lonetrack).
    FT-maps from two detectors are first cross-correlated, then a clustering
    algorithm is run over the full cross-correlated ft-map.

    Parameters
    ----------
    ifo1 : str
        Name of detector 1.
    ifo2 : str
        Name of detector 2.
    t_start1 : float
        GPS start time in ifo 1.
    t_end1 : float
        GPS end time in ifo 1.
    t_start2 : float
        GPS start time in ifo 2.
    t_end2 : float
        GPS end time in ifo 2.
    p : dict
        Parameters dictionary.

    Returns
    -------
    all_clusters : [FTmap]
        List of clusters extracted.

    """

    print("Process window: ")
    print(ifo1 + " " + str(t_start1) + "-" + str(t_end1))
    print(ifo2 + " " + str(t_start2) + "-" + str(t_end2))

    # Get ft-maps
    print("\nGet ft-maps...")
    ftmaps_1 = load_preproc(ifo1, t_start1, t_end1, p, 1)
    ftmaps_2 = load_preproc(ifo2, t_start2, t_end2, p, 1)

    # Cross-correlate ft-maps
    n_res = len(ftmaps_1)
    cc_ftmaps = np.zeros(n_res, dtype=FTmap)

    filter_params = {"RA": p["RA"], "DEC": p["DEC"], "T0": p["EVENT_T0"]}
    print("\nCross-correlate ft-maps for these parameters: ")
    print("RA = " + format(p["RA"], ".2f") + " hrs")
    print("DEC = " + format(p["DEC"], ".2f") + " deg")
    print("T0 = " + format(p["EVENT_T0"], ".0f"))

    if p["USE_POLARIZED_FILTER"] == True:
        filter_function = "polarized"
        filter_params["IOTA"] = p["IOTA"]
        filter_params["PSI"] = p["PSI"]
        print("IOTA = " + format(p["IOTA"], ".2f") + " rad")
        print("PSI = " + format(p["PSI"], ".2f") + " rad")

    else:
        print("unpolarized waveform")
        filter_function = "unpolarized"

    for i in range(n_res):
        cc_ftmaps[i] = ftmaps_1[i].cross_correlate(
            ftmaps_2[i], ifo1, ifo2, filter_function, filter_params
        )
    print("\nConcatenate multi-resolution ft-maps into one supermap...")
    ftmap1 = FTmap.concatenate(ftmaps_1)
    ftmap2 = FTmap.concatenate(ftmaps_2)
    # Run clustering algorithm
    print("\nRun clustering algorithm...")
    cluster_method = p["CLUSTERING_ALGORITHM"]
    cluster_params = read_yaml(p["CLUSTER_PARAMS_FILE"])
    all_clusters = []

    if cluster_method == "burstegard":
        print("Burstegard")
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
            clusters = burstegard.burstegard(
                cc_ftmaps, thr, x_radius, y_radius, min_pix
            )
            new_clusters = Cluster.merge_splitted_clusters(clusters, max_time, max_freq)
            # Apply final 'min_pix' selection
            npix = np.array([cl.nb_pix for cl in new_clusters])
            good_i = np.where(npix >= final_min_pix)
            clusters = new_clusters[good_i]

        # Without MERGE_CLUSTER
        else:
            clusters = burstegard.burstegard(
                cc_ftmaps, thr, x_radius, y_radius, min_pix
            )

        for cl in clusters:
            cl_ftmap = cl.reconstruct_ftmap()
            all_clusters.append(cl_ftmap)

    # -- SEEDLESS --#
    elif cluster_method == "seedless":
        print("Stochtrack")
        ftmap = FTmap.concatenate(cc_ftmaps)

        settings_file = p["CLUSTER_PARAMS_FILE"]
        settings = read_yaml(settings_file)

        settings["delta_t"] = ftmap.dt.value
        settings["delta_f"] = ftmap.df.value
        settings["n_time"] = len(ftmap.times)
        settings["n_freq"] = len(ftmap.frequencies)
        settings["fmin"] = ftmap.f0.value
        seedless = SeedlessMultires(settings)
        loudest_snrs, loudest_B1, loudest_B2 = seedless.bezier_clusters(ftmap.value)
        clusters = seedless.reconstruct_bezier_clusters(ftmap.value)
        n_clusters = clusters.shape[0]

        for i in range(n_clusters):
            if loudest_snrs[i] > settings.get("save_threshold", 0):
                cluster = FTmap(
                    clusters[i, :, :],
                    t0=ftmap.t0,
                    f0=ftmap.f0,
                    dt=ftmap.dt,
                    df=ftmap.df,
                )
                cluster = cluster.crop_zeros()

                all_clusters.append(cluster)

    # Build Trigger objects from clusters extracted
    all_triggers = np.zeros(len(all_clusters), dtype=Trigger)
    print(len(all_clusters))
    for i, cluster in enumerate(all_clusters):
        trigger = Trigger(cluster)
        trigger.update_statistics(
            ftmap1, ftmap2, p["RA"], p["DEC"], p["IFOS"][0], p["IFOS"][1]
        )
        all_triggers[i] = trigger

    print("Number of triggers extracted: " + str(len(all_triggers)) + ".")
    return all_triggers


def dag_singlestage(params_file="params/targeted.yml", windows_file=None):
    """Set up Condor dag for single-stage analysis.

    Read parameters file.
    Generate windows from segments (or read a pre-existing job file).
    Group windows into jobs.
    Write .dag file.

    Parameters
    ----------
    params_file : str, optional
        Path to parameters file. Default is params/targeted.yml
    windows_file : str, optional
        Path to windows file to use. When None, windows are
        generated from segments. Default is None

    """

    print("\nSet up single stage analysis...\n")
    # Read parameters
    p = read_params(params_file, analysis_type="singlestage")
    ifos = p["IFOS"]
    n_ifos = len(ifos)

    # Create subdirectories
    dag_dir = p.get("DAG_DIR", "dag/BKG")
    os.makedirs(dag_dir, exist_ok=True)

    output_dir = p.get("TRIGGERS_DIR", "output/triggers")
    os.makedirs(output_dir, exist_ok=True)

    project_dir = os.path.split(os.getcwd())[-1]
    scratchPath = "/scratch/" + os.environ.get("USER") + "/" + project_dir

    try:
        os.makedirs(scratchPath + "/logs/singlestage", exist_ok=True)
    except PermissionError:
        print(
            "Cannot access /scratch directory. Logs will be written in the current directory."
        )
        os.makedirs("log/singlestage", exist_ok=True)

    # Create windows file from segments
    win_file = p["WINDOWS_FILE"]
    if windows_file == None:
        print("\nGenerate windows from segments...")

        segments_file = p.get("SEGMENTS_FILE", None)
        if os.path.exists(segments_file):
            print("Read segments file " + segments_file)
            segments = np.loadtxt(segments_file, ndmin=2, usecols=(1, 2))
        else:
            print("No segments file found. Assume continuous data.")
            segments = np.array([[p["START"] - 100, p["STOP"] + 100]])

            if p["DO_MC"] == False:
                print(
                    "WARNING: you are trying to analyze real data without\
having provided a valid segments file."
                )

        buffer = p["TIME_BUFFER"] * np.max(p["DELTA_T"])

        if "EXCLUDE_SEGMENTS" in p:
            exclude_segments = np.array(p["EXCLUDE_SEGMENTS"])
        else:
            exclude_segments = None
        wins = generate_windows_from_segments(
            segments,
            p["MAP_DUR"],
            start=p["START"],
            stop=p["STOP"],
            overlap=p["OVERLAP"],
            buffer=buffer,
            exclude=exclude_segments,
        )
    else:
        print("Use windows defined in " + windows_file + ".")
        wins = np.loadtxt(windows_file, usecols=(1, 2), ndmin=2)

    np.savetxt(win_file, wins, fmt="%.0f")

    N_win = len(wins)
    total_time = compute_total_time(wins)
    print(
        "Windows file created : " + win_file + " contains " + str(N_win) + " windows."
    )
    print(
        "Duration of data processed : "
        + format(total_time / 86400, ".2f")
        + " day(s).\n"
    )

    # Differenciate background from zero-lag analysis
    if p.get("DO_ZEROLAG", False) == True:
        print("Zero-lag analysis: no time-slides will be performed.")
        dag_file = (
            dag_dir
            + "/"
            + p.get("DAG_FILE_SINGLESTAGE_ZEROLAG", "pystampas_singlestage_zl.dag")
        )
        sub_file = "dag/pystampas_singlestage_zerolag.sub"
        p["N_LAG"] = 1
        p["START_LAG"] = 0
        p["DO_MINILAGS"] = False
    else:
        print(str(p["N_LAG"]) + " time-slides will be performed.")

        dag_file = (
            dag_dir
            + "/"
            + p.get("DAG_FILE_SINGLESTAGE_BKG", "pystampas_singlestage.dag")
        )
        sub_file = "dag/pystampas_singlestage.sub"

        real_lifetime = compute_total_time(wins)
        bkg_lifetime = real_lifetime * p["N_LAG"]

        with open("dag/BKG/lifetime_" + "".join(ifos) + ".txt", "w") as f:
            f.write(str(real_lifetime) + "\n")
            f.write(str(bkg_lifetime))
        print(
            "Background lifetime : "
            + format(bkg_lifetime / (86400 * 365.25), ".2f")
            + " years."
        )

    # Write dag file
    with open(dag_file, "w") as f:
        jobId = 1
        # Create and write the dag file : 1 job = N1 clusters * N2 big lags
        print("\nWrite dag file...")
        # jobId = 1

        win_start = 0
        win_stop = -1
        while win_stop < N_win - 1:
            win_stop = min(win_stop + p["N_CLUSTER_JOB"], N_win - 1)

            lag_start = 0
            lag_stop = -1

            while lag_stop < p["N_LAG"] - 1:
                lag_stop = min(lag_stop + p["N_LAG_JOB"], p["N_LAG"] - 1)
                f.write("JOB " + str(jobId) + " " + sub_file + "\n")
                f.write("RETRY " + str(jobId) + " 1 \n")
                f.write("VARS " + str(jobId) + " ")
                f.write('CMD="--job_singlestage" ')
                f.write('WIN_START="' + str(win_start) + '" ')
                f.write('WIN_STOP="' + str(win_stop) + '" ')
                f.write('LAG_START="' + str(lag_start) + '" ')
                f.write('LAG_STOP="' + str(lag_stop) + '" ')
                f.write('JOB_ID="' + str(jobId) + '" ')
                f.write('PARAMS_FILE="' + str(params_file) + '" ')

                f.write('scratchPath="' + scratchPath + '" ')

                f.write("\n \n")
                jobId = jobId + 1
                lag_start = lag_stop + 1

            win_start = win_stop + 1

    print(
        "Dag file created : " + dag_file + " contains " + str(jobId - 1) + " job(s).\n"
    )
    print("To run the dag : condor_submit_dag " + dag_file + ".\n")


def job_singlestage(win_start, win_stop, lag_start, lag_stop, jobId, params_file):
    """Function called by Condor jobs for targeted single-stage search.

    One Condor job processes a given number of windows and a given number of
    lags.

    Parameters
    ----------
    win_start : int
        Id of the first window to process.
    win_stop : int
        Id of the last window to process.
    lag_start : int
        Id of the first lag to perform.
    lag_stop : int
        Id of the last lag to perform.
    jobId : int
        Id of the job.
    params_file : str
        Path to parameters file.
    """

    print("Start job for single stage analysis \n")
    # Read parameters file - place ifo1 at beginning of ifos array
    p = read_params(params_file, analysis_type="singlestage")
    ifos = p["IFOS"]

    all_triggers = []

    n_trigger_extracted = 0

    # Read windows files
    win_file = p["WINDOWS_FILE"]
    wins = np.loadtxt(win_file, ndmin=2)

    # Loop over windows to analyze and lags to perform
    for i in range(win_start, win_stop + 1):
        for lag in range(lag_start, lag_stop + 1, 1):
            print("Process window number " + str(i))
            print("Do lag number " + str(lag) + "\n")

            if p.get("DO_ZEROLAG", False) == True:
                lag_index = i
            else:
                lag_index = (i + lag + p["START_LAG"]) % len(wins)
            lag_window = wins[lag_index]
            true_window = wins[i]
            print("Windows analyzed: ")
            print(ifos[0] + ": " + str(i) + " " + str(true_window))
            print(ifos[1] + ":" + str(lag_index) + " " + str(lag_window))

            # Call main processing function
            triggers = analyze_window(
                ifos[0],
                ifos[1],
                true_window[0],
                true_window[1],
                lag_window[0],
                lag_window[1],
                p,
            )

            # Loop over triggers extracted
            for trigger in triggers:
                n_trigger_extracted = n_trigger_extracted + 1
                if p["DETECTION_STATISTIC"] == "p_lambda":
                    statistic = trigger.p_lambda
                elif p["DETECTION_STATISTIC"] == "L_lambda":
                    statistic = trigger.L_lambda
                elif p["DETECTION_STATISTIC"] == "snr_gamma":
                    statistic = trigger.snr_gamma
                # Implement lonetrack detection statistic here
                elif p["DETECTION_STATISTIC"] == "Lambda":
                    statistic = trigger.Lambda

                # Dismiss triggers with statistic below threshold
                threshold = p.get("SAVE_THR", np.NINF)
                if threshold == "nan":
                    threshold = np.NINF

                if statistic < threshold:
                    continue

                # Save coherent ftmap of the trigger if requested
                if p["COHERENT_FTMAPS"]["SAVE"] == True:
                    threshold2 = p["COHERENT_FTMAPS"].get("STAT_THR", np.NINF)
                    if threshold2 == "nan":
                        threshold2 = np.NINF

                    if statistic >= threshold2:
                        os.makedirs(p["COHERENT_FTMAPS"]["SAVE_DIR"], exist_ok=True)

                        filename = (
                            p["COHERENT_FTMAPS"]["SAVE_DIR"]
                            + "/ftmap_"
                            + format(trigger.starts[0], "0f")
                            + "_"
                            + format(trigger.duration, ".0f")
                            + "_"
                            + "".join(trigger.ifos)
                            + "_lag"
                            + format(lag, ".0f")
                            + "_"
                            + format(statistic, ".2f")
                            + ".png"
                        )

                        trigger.coherent_ftmap = filename

                        fig, ax = np.real(trigger).plot()
                        fig.savefig(filename)
                        plt.close()

                    else:
                        trigger.coherent_ftmap = "unsaved"

                trigger_characs = trigger.to_tuple(len(ifos))
                all_triggers.append(trigger_characs)

            # Free memory
            triggers = None
            del triggers

            ftmaps = None
            del ftmaps
            gc.collect()

    # Save triggers
    if p["SAVE_TRIGGERS"] == True:
        save_dir = p["TRIGGERS_DIR"]
        os.makedirs(save_dir, exist_ok=True)
        saved_triggers = np.array(all_triggers, dtype=trigger_2det_type)
        filename = save_dir + "/triggers_job" + str(jobId)
        np.save(filename, saved_triggers)

        # Save job statistics:
        filename = save_dir + "/stats_job" + str(jobId) + ".txt"
        with open(filename, "w") as f:
            f.write("# Number of triggers extracted\n")
            f.write(str(n_trigger_extracted))

    print("Job done. Triggers saved in " + filename + ".")
