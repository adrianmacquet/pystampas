#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Functions related to stage2 (Cross-correlation step).
"""

import gc
import os
import re
import socket
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from itertools import repeat

import matplotlib.pyplot as plt
import numpy as np
from loguru import logger

from pystampas.cluster import Cluster
from pystampas.ftmap import FTmap
from pystampas.params import read_params
from pystampas.preproc import load_preproc
from pystampas.trigger import Trigger, trigger_2det_type, trigger_3det_type
from pystampas.windows import compute_total_time


def dag_stage2(params_file="params/bkg.yml"):
    """Set-up Condor dag for STAGE2 (cross-correlation).

    In STAGE2, clusters extracted from a given detector are matched with
    ft-maps from the other detectors to form coherent triggers.

    This function reads the output of STAGE1 and generates the .dag file to be
    submitted to Condor. It manages both background and zero-lag cases.

    For background estimation, the total background livetime is written in
    the dag subdirectory in 'lifetime.txt'.

    Parameters
    ----------
    params_file : str, optional.
        Path to parameters file. Default is 'params/bkg.yml'.
    """

    logger.info("Set up STAGE2 dag...\n")

    # 1 - Read parameters
    p = read_params(params_file, analysis_type="bkg")
    ifos = p["IFOS"]

    # 2 -  Create subdirectories
    dag_dir = p.get("DAG_DIR", "dag/BKG")
    os.makedirs(dag_dir, exist_ok=True)

    project_dir = os.path.split(os.getcwd())[-1]
    scratchPath = "/scratch/" + os.environ.get("USER") + "/" + project_dir

    try:
        os.makedirs(scratchPath + "/logs/stage2", exist_ok=True)
        os.makedirs(scratchPath + "/logs/stage2_zerolag", exist_ok=True)

    except (PermissionError, FileNotFoundError, OSError):
        logger.warning(
            "Cannot access /scratch directory. Logs will be written in the current directory."
        )
        os.makedirs("logs/stage2", exist_ok=True)
        os.makedirs("logs/stage2_zerolag", exist_ok=True)
        scratchPath = "."

    # 3 - Read windows file
    win_file = p["WINDOWS_FILE"]

    if type(win_file) is str:  # Case where a single windows file is given
        wins = np.loadtxt(win_file, ndmin=2)

    else:  # Case where a different windows file is given for each detector
        windows = {}
        for k, v in win_file.items():
            windows[k] = np.loadtxt(v, ndmin=2)
            wins = np.loadtxt(v, ndmin=2)

    N_win_tot = len(wins)
    n_ifos = len(ifos)

    # Differenciate background from zero-lag analysis
    if p.get("DO_ZEROLAG", False) == True:
        logger.info("This is a zero-lag dag.")
        dag_file = (
            dag_dir + "/" + p.get("DAG_FILE_STAGE2_ZEROLAG", "pystampas_stage2_zl.dag")
        )
        sub_file = "dag/pystampas_stage2_zerolag.sub"
        p["N_LAG"] = 1
        p["START_LAG"] = 0
        p["DO_MINILAGS"] = False
        output_dir = p.get("TRIGGERS_DIR", "stage2_zl/triggers")
        os.makedirs(output_dir, exist_ok=True)

    elif p.get("DO_FAKE_ZEROLAG", False) == True:
        logger.info("This is a fake zero-lag dag.")
        dag_file = (
            dag_dir
            + "/"
            + p.get("DAG_FILE_STAGE2_ZEROLAG", "pystampas_stage2_zl_fake.dag")
        )
        sub_file = "dag/pystampas_stage2_zerolag.sub"
        p["N_LAG"] = 1
        p["START_LAG"] = 2
        p["DO_MINILAGS"] = False
        output_dir = p.get("TRIGGERS_DIR", "stage2_zl_fake/triggers")
        os.makedirs(output_dir, exist_ok=True)

    else:
        logger.info("This is a background dag.")
        # Check that there are enough windows to perform all the lags

        if p["N_LAG"] > N_win_tot:
            print(
                "Not enough windows to make all the lags. Maximum number of lags is "
                + format(N_win_tot, ".0f")
                + "."
            )
            sys.exit(1)

        dag_file = dag_dir + "/" + p.get("DAG_FILE_STAGE2_BKG", "pystampas_stage2.dag")
        sub_file = "dag/pystampas_stage2.sub"

        # Compute and save background livetime
        real_lifetime = compute_total_time(wins)
        if p["DO_MINILAGS"] == True:
            n_minilag = int(p["MAP_DUR"] / p["MINILAG_DT"])
        else:
            n_minilag = 1
        bkg_lifetime = real_lifetime * p["N_LAG"] * n_minilag

        with open("dag/BKG/lifetime_" + "".join(ifos) + ".txt", "w") as f:
            f.write(str(real_lifetime) + "\n")
            f.write(str(bkg_lifetime))
        logger.info(str(n_minilag * p["N_LAG"]) + " time-slides will be performed.")
        logger.info(
            "Background lifetime : "
            + format(bkg_lifetime / (86400 * 365.25), ".2f")
            + " years."
        )

        output_dir = p.get("TRIGGERS_DIR", "stage2/triggers")
        os.makedirs(output_dir, exist_ok=True)

    # 4 - Write dag file
    with open(dag_file, "w") as f:
        jobId = 1
        # Loop over reference ifo (from which clusters are extracted)
        for i in range(n_ifos):
            ifo_ref = ifos[i]
            other_ifos = ifos[:i] + ifos[i + 1 :]
            other_ifos.insert(0, ifo_ref)

            clusters = np.load(p["CLUSTER_LIST"][ifo_ref])

            # Create and write the dag file : 1 job = N1 clusters * N2 big lags
            # jobId = 1

            cl_start = 0
            cl_stop = -1
            while cl_stop < len(clusters) - 1:
                cl_stop = min(cl_stop + p["N_CLUSTER_JOB"], len(clusters) - 1)

                lag_start = 0
                lag_stop = -1

                while lag_stop < p["N_LAG"] - 1:
                    lag_stop = min(lag_stop + p["N_LAG_JOB"], p["N_LAG"] - 1)
                    f.write("JOB " + str(jobId) + " " + sub_file + "\n")
                    f.write("RETRY " + str(jobId) + " 1 \n")
                    f.write("VARS " + str(jobId) + " ")
                    f.write('CMD="--job_stage2" ')
                    f.write('IFO1= "' + str(ifo_ref) + '" ')
                    f.write('CL_START="' + str(cl_start) + '" ')
                    f.write('CL_STOP="' + str(cl_stop) + '" ')
                    f.write('LAG_START="' + str(lag_start) + '" ')
                    f.write('LAG_STOP="' + str(lag_stop) + '" ')
                    f.write('JOB_ID="' + str(jobId) + '" ')
                    f.write('PARAMS_FILE="' + str(params_file) + '" ')
                    f.write('STAMPASDIR="' + str(os.environ["STAMPASDIR"]) + '" ')
                    f.write('scratchPath="' + scratchPath + '" ')
                    f.write('PROJECT_DIR="' + str(os.environ["PWD"]) + '" ')
                    f.write('USER="' + str(os.environ["USER"]) + '" ')
                    f.write("\n \n")
                    jobId = jobId + 1
                    lag_start = lag_stop + 1

                cl_start = cl_stop + 1

    logger.success(
        "Dag file created : " + dag_file + " contains " + str(jobId - 1) + " job(s).\n"
    )
    logger.info("To run the dag : condor_submit_dag " + dag_file + ".\n")


def job_stage2(ifo1, cl_start, cl_stop, lag_start, lag_stop, jobId, params_file):
    """Function called by Condor jobs for stage 2.

    One job processes a given number of clusters over a given number of big
    lags to generate coherent triggers.

    Triggers are saved on disk at the location specified in the parameters file.

    Parameters
    ----------
    ifo1 : str
        Name of detector from which the clusters are taken.
    cl_start : int
        Id of the first cluster to process.
    cl_stop : int
        Id of the last cluster to process.
    lag_start : int
        Id of the first big lag to perform.
    lag_stop : int
        Id of the last big lag to perform.
    jobId : int
        Id of the job.
    params_file : str
        Path to parameters file.
    """

    logger.debug("Hostname: " + os.uname()[1])
    logger.debug("Hostname2: " + socket.getfqdn() + "\n")

    # Read parameters file - place ifo1 at beginning of ifos array
    p = read_params(params_file, analysis_type="bkg")

    logger.info(
        "Run STAGE2 job: process clusters number "
        + str(cl_start)
        + " to "
        + str(cl_stop)
        + " from ifo "
        + ifo1
        + "."
    )

    if p.get("DO_ZEROLAG", False) == True:
        logger.info("This is a zero-lag analysis.")
    else:
        logger.info(
            "This is a background analysis:  do big lags number "
            + str(lag_start)
            + " to "
            + str(lag_stop)
            + "..."
        )

    non_ordered_ifos = p["IFOS"]
    ifos = [ifo1]

    for ifo in non_ordered_ifos:
        if ifo != ifo1:
            ifos.append(ifo)
    logger.debug("Ordered ifos list: " + " ".join(ifos))
    n_ifos = len(ifos)
    if n_ifos == 2:
        trigger_dtype = trigger_2det_type
    elif n_ifos == 3:
        trigger_dtype = trigger_3det_type

    all_triggers = []

    n_cluster_processed = 0
    n_trigger_extracted = 0

    # Read windows files

    win_file = p["WINDOWS_FILE"]

    if type(win_file) is str:  # Case where a single windows file is given
        wins = np.loadtxt(win_file, ndmin=2)

    else:  # Case where a different windows file is given for each detector
        wins = {}
        for k, v in win_file.items():
            wins[k] = np.loadtxt(v, ndmin=2)

    # Read clusters list from ifo1 (reference ifo)
    clusters_ifo0 = np.load(p["CLUSTER_LIST"][ifo1])

    # Manage zero-lag case (double check)
    if p.get("DO_ZEROLAG", False) == True:
        p["N_LAG"] = 1
        p["START_LAG"] = 0
        p["DO_MINILAGS"] = False

    elif p.get("DO_FAKE_ZEROLAG", False) == True:
        p["N_LAG"] = 1
        p["START_LAG"] = 2
        p["DO_MINILAGS"] = False

    # LOOP OVER CLUSTERS
    for i in range(cl_start, cl_stop + 1):
        logger.info("Process " + ifo1 + " cluster number " + str(i) + "...")
        n_cluster_processed = n_cluster_processed + 1

        # Get cluster ft-map
        cluster_file = clusters_ifo0[i]["file"]
        try:
            cluster_0 = Cluster.load(cluster_file)
        except (
            KeyError
        ):  # Manage case where clusters are saved as FTmap objects (backward compatibility)
            ftmap_0 = FTmap.load(cluster_file)
            cluster_0 = Cluster(ftmap=ftmap_0)
        # Check that cluster start and end times are correct
        t_start = clusters_ifo0[i]["t_start"]
        t_end = clusters_ifo0[i]["t_end"]

        if t_start != cluster_0.t_start or t_end != cluster_0.t_end + cluster_0.dt:
            logger.error(
                "Start or end time of the ft-map of the cluster  \
do not correspond to times specified in the cluster list file."
            )
        else:
            logger.success("Successfuly read ft-map " + cluster_file + ".")

        # Get id of window of origin of the cluster
        window_index = re.findall("[0-9]{5}", cluster_file)[0]

        logger.debug(
            "This cluster has been matched with window number " + window_index + "."
        )
        window_index = int(window_index)
        t_start_window = wins[window_index, 0]
        offset = t_start - t_start_window
        logger.debug("Offset: " + str(offset) + "s")

        # LOOP OVER BIG LAGS (REMINDER : 1 BIG LAG = 2 WINDOWS)
        for lag in range(lag_start, lag_stop + 1, 1):
            logger.info("Process big lag number " + str(lag) + "...")
            # Get and prepare ftmaps from other detectors
            ftmaps = np.zeros(len(ifos) - 1, dtype=FTmap)

            lag_indexes = [window_index]
            # Load and prepare corresponding tf-maps from other detectors
            for i, ifo in enumerate(ifos[1:]):
                if p.get("DO_ZEROLAG", False) == True:
                    lag_index = window_index
                    lag_indexes.append(lag_index)

                    if type(wins) is not dict:
                        lag_window = wins[lag_index]
                    else:
                        lag_window = wins[ifo][lag_index]

                else:
                    lag_index = (window_index + lag + p["START_LAG"] + i) % len(wins)
                    lag_indexes.append(lag_index)
                    if type(wins) is not dict:
                        lag_window = wins[lag_index]
                    else:
                        lag_window = wins[ifo][lag_index]

                maps = load_preproc(ifo, lag_window[0], lag_window[1], p, jobId)
                ftmaps[i] = FTmap.concatenate(maps)
                ftmaps[i] = ftmaps[i].crop_frequencies(
                    cluster_0.fmin, cluster_0.fmax + cluster_0.df
                )

                maps = None
                del maps
                gc.collect()

            logger.debug("Windows used for this lag:")
            for i, ifo in enumerate(ifos):
                logger.debug(ifo + ": " + str(lag_indexes[i]))

            # BUILD TRIGGERS
            triggers = stage2_for_one_cluster(cluster_0, ftmaps, ifos, p, offset)

            # SAVE TRIGGERS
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

                # Keep trigger only if it is significant enough (for memory)
                if statistic < p.get("SAVE_THR", np.NINF) or statistic == 0:
                    continue

                # Save coherent ftmap of the trigger if requested
                trigger.coherent_ftmap = "unsaved"

                if "COHERENT_FTMAPS" in p:
                    if (
                        p["COHERENT_FTMAPS"]["SAVE"] == True
                        and statistic >= p["COHERENT_FTMAPS"]["STAT_THR"]
                    ):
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
                        ftmap_trigger = trigger.reconstruct_ftmap()
                        fig, ax = np.real(ftmap_trigger).plot()
                        fig.savefig(filename)
                        plt.close()
                        del ftmap_trigger
                        gc.collect()

                trigger_characs = trigger.to_tuple(n_ifos)
                all_triggers.append(trigger_characs)

            # Free memory
            triggers = None
            del triggers

            ftmaps = None
            del ftmaps
            gc.collect()

    # Save triggers
    if p.get("SAVE_TRIGGERS", True) == True:
        save_dir = p["TRIGGERS_DIR"]
        os.makedirs(save_dir, exist_ok=True)
        saved_triggers = np.array(all_triggers, dtype=trigger_dtype)
        filename = save_dir + "/triggers_job" + str(jobId)
        np.save(filename, saved_triggers)

        # Save job statistics:
        filename_annex = save_dir + "/stats_job" + str(jobId) + ".txt"
        with open(filename_annex, "w") as f:
            f.write("# Number of clusters processed\n")
            f.write(str(n_cluster_processed) + "\n")
            f.write("# Number of triggers extracted\n")
            f.write(str(n_trigger_extracted))

    logger.success(
        "Job done. " + str(len(saved_triggers)) + " triggers saved in " + filename + "."
    )


def stage2_for_one_cluster(cluster, ftmaps, ifos, p, offset=0):
    """Run stage 2 (coherent analysis) for one cluster..

    Cluster's pixels are cross-correlated with counterparts in other detectors to produce a
    coherent statistic p_lambda.

    Minilags consist in shifting the time axis of ftmaps to simulate more background.

    Parameters
    ----------
    cluster : Cluster
        Original cluster from detector 1.
    ftmaps : [Ftmap]
        Array of FTmaps from other detectors.
    ifos : [str]
        List of detectors.
    p : dict
        Parameters dictionary
    offset : float
        Offset between the start time of the cluster and the start time of the window from which it has been extracted [s].

    Return
    ------
    triggers : [Trigger]
        List of coherent Triggers (one per minilag).
    """

    # Get type of search (allsky or targeted, with or without polarization)
    search = p["SEARCH"]

    if search == "allsky":
        # All-sky search tests several sky positions or time delays and keep
        # the one that gives the highest SNR.

        # One can either ask for a given number of positions to be tested
        # or determine this number automatically from max loss of SNR authorized.
        if "N_SKY_POSITIONS" in p:
            n_sky_positions = p["N_SKY_POSITIONS"]

        elif "EPSILON" in p:
            fmin = ftmaps[0].yspan[0]
            fmax = ftmaps[0].yspan[1]
            n_sky_positions = int(
                max(100, 2 * np.pi * fmax / (fmin * np.arccos(p["EPSILON"])))
            )
            logger.debug(str(n_sky_positions) + " to be tried.")

        if p.get("USE_POLARIZED_FILTER", False) == True:
            logger.debug("Use polarized filter (try random values of iota and psi)")
            search = "allsky+polarized"

        search_params = {"N_TRIES": n_sky_positions}

        # In this case, scan linearly spaced values of tau instead of random sky positions.
        if p.get("USE_TIME_DELAY", False) == True:
            search = "allsky+delay"

    elif search == "targeted":
        # Targeted search assumes that the sky position of the source is known.
        ra = p["RA"]
        dec = p["DEC"]
        t0 = p.get("FIXED_T0", None)

        search_params = {"RA": ra, "DEC": dec, "T0": t0}

        if p.get("USE_POLARIZED_FILTER", False) == True:
            # One can also imposes a prefered polarization state for the signal.
            iota = p["IOTA"]
            psi = p["PSI"]
            t0 = p.get("FIXED_T0", None)
            search = "targeted+polarized"

            search_params["IOTA"] = iota
            search_params["PSI"] = psi
    else:
        logger.error("Unrecognized type of search.")
        sys.exit(1)

    logger.info("Type of search: " + search)

    # Manage minilags
    # 1 minilag consists in shifting the time axis of the second ft-map by a small amount of time.
    if p.get("DO_MINILAGS", False) == True:
        logger.debug("Do minilags:")
        logger.debug(
            "Time interval between mini-lags: " + str(p["MINILAG_DT"]) + "s..."
        )
        n_pix = int(
            p["MINILAG_DT"] / ftmaps[0].dt.value
        )  # Number of pixels to shift for one minilag
        n_minilags = int(p["MAP_DUR"] / p["MINILAG_DT"])
        logger.debug("... corresponding to " + str(n_pix) + " pixels.")
        logger.debug(str(n_minilags) + " mini-lags done per big lag.")

        # Prepare storage of output triggers
        triggers = [Trigger] * n_minilags

        pix_shift = np.arange(0, n_minilags, 1) * n_pix
        # 'pix_shift' is the number of pixels by which the time axis is shifted for each mini-lag
        # e.g : 512s map / 16 s minilag / 0.25s delta t
        # -> lag = 64 pixels, n_minilags = 32, shift = [0, 64, 128, ..., (64*31)]

        # Use parallel processing to perform mini-lags more efficiently
        with ProcessPoolExecutor() as executor:
            trigger = executor.map(
                partial(
                    Trigger.build, cluster, ftmaps, ifos, search, search_params, offset
                ),
                pix_shift,
            )

            # Get triggers from all mini-lags
        for i, tr in enumerate(trigger):
            triggers[i] = tr

    # No minilags case
    else:
        logger.debug("Do not do minilags.")
        trigger = Trigger.build(
            cluster, ftmaps, ifos, search, search_params, offset=offset
        )
        triggers = [trigger]

    return triggers
