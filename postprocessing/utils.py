#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""A collection of small functions used by the main post-processing scripts."""

import glob
import os
import pprint

import numpy as np
from loguru import logger
from tqdm import tqdm

from pystampas.params import read_yaml
from pystampas.windows import (compute_analyzed_time, compute_total_time,
                               generate_segments_from_windows)


def extract_gated_times(gates_info_dir, ifo):
    """Get list of gated segments from PREPROC output.

    Parameters
    ----------
    gates_info_dir : str
        Path to directory where gated times are stored.
    ifo : str
        Detector.

    Returns
    -------
    gates_unique : 2d array
        List of gated segments.
    """
    gates_info_files = glob.glob(gates_info_dir + "/gates_" + ifo + "*")
    gates = np.empty((0, 2))
    for file in tqdm(gates_info_files):
        gates = np.append(gates, np.loadtxt(file, ndmin=2), axis=0)

    gates_unique = np.unique(gates, axis=0)
    return gates_unique


def check_dag_metrics(dag_file):
    """Check that all jobs have been completed successfuly and get the metrics of the DAG.

    Parameters
    ----------
    dag_file : str
        Path to .dag files.

    Returns
    -------
    metrics : dict
        Dictionary containing dag metrics (CPU times, memory...)
    """
    dag_metrics = dag_file + ".metrics"

    try:
        metrics = read_yaml(dag_metrics)
    except Exception as e:
        print(e)
        logger.error("Could not read DAG metrics file. Continue to next step.")
        return {}
    else:
        print("Dag metrics:\n")
        pp = pprint.PrettyPrinter(depth=4)
        pp.pprint(metrics)
        if (
            metrics["jobs_failed"] > 0
            or metrics["jobs_submitted"] != metrics["jobs_succeeded"]
        ):
            logger.warning(
                "Some jobs failed. The output of the dag is incomplete. You should \
consult the logs and re-run the rescue dag before going further."
            )
        else:
            logger.success("DAG finished correctly.")

        return metrics


def get_analysis_params(p):
    """
    Return a dictionary containing the main the parameters of the analysis.

    Parameters
    ----------
    p : dict
        Parameters file of the DAG.

    Returns
    -------
    result : dict
        Dictionnary containing the main parameters.
    Note
    ----
    This is used to generate the header of the HTML pages.
    """
    result = {}

    result["GPS time start"] = p["START"]
    result["GPS time end"] = p["STOP"]
    result["Detectors"] = p["IFOS"]
    result["Run"] = p["RUN"]
    result["Detection statistic"] = p["DETECTION_STATISTIC"]
    result["Project directory"] = os.getcwd()
    
    return result


def check_stage2_output(p):
    """
    Check that the output of a STAGE2 dag is complete.

    Parameters
    ----------
    p : dict
        Parameters dictionary of the DAG.

    Returns
    -------
    t_obs : float
        Total observing time.
    t_bkg : float
        Total amount of background simulated.
    n_timeslides : int
        Number of time-slides performed.
    """

    n_triggers_total = 0

    stat_files = glob.glob(p["TRIGGERS_DIR"] + "/stats*.txt")
    for filename in stat_files:
        with open(filename, "r") as f:
            _ = f.readline()
            _ = int(f.readline())
            _ = f.readline()
            n_trigger = int(f.readline())

        n_triggers_total += n_trigger

    # Check that clusters processed by stage 2 correspond to clusters from stage 1

    n_clusters_stage1 = 0
    for ifo in p["IFOS"]:
        clusters = np.load(p["CLUSTER_LIST"][ifo])
        n_cl = len(clusters)
        logger.debug("Clusters from ifo " + ifo + ": " + str(n_cl))
        n_clusters_stage1 += n_cl

    logger.info(
        "Number of clusters extracted from single-detector clustering \
(STAGE1): "
        + str(n_clusters_stage1)
    )

    n_timeslides = n_triggers_total / n_clusters_stage1
    n_timeslides_requested = p["N_LAG"]

    if p["DO_MINILAGS"] == True:
        n_minilags = p["MAP_DUR"] / p["MINILAG_DT"]
        n_timeslides_requested *= n_minilags

    logger.info(
        "Number of time-slides requested in the parameter file: "
        + str(n_timeslides_requested)
    )
    logger.info("Number of time-slides effectively performed: " + str(n_timeslides))

    if n_timeslides_requested == n_timeslides:
        logger.success(
            "Each job has been completed. The number of triggers is compatible \
with the number of clusters extracted in stage 1 and the number of time-slides \
performed."
        )

    else:
        logger.warning(
            "The total number of triggers extracted is incompatible \
with the number of clusters and time-slides requested."
        )

    windows = np.loadtxt(p["WINDOWS_FILE"], ndmin=2)
    t_obs = compute_total_time(windows)
    t_bkg = t_obs * n_timeslides_requested

    return t_obs, t_bkg, n_timeslides


def compute_pchi(triggers, feature_list, classifier, stat="p_lambda"):
    formatted_triggers = np.zeros((len(triggers), len(feature_list)))
    for i, feature in enumerate(feature_list):
        if feature == "FMEAN":
            formatted_triggers[:, i] = (triggers["fmin"] + triggers["fmax"]) / 2
        if feature == "DELTA_F":
            formatted_triggers[:, i] = triggers["fmax"] - triggers["fmin"]
        if feature == "SNR_RATIO":
            formatted_triggers[:, i] = triggers["snr1"] / triggers["snr2"]
        else:
            formatted_triggers[:, i] = triggers[feature]

    chi = classifier.predict_proba(formatted_triggers)
    p_chi = triggers[stat] * chi[:, 1]

    return p_chi, chi[:, 1]


def check_background_triggers(triggers, n_dets=2, max_res=16.0):
    """
    Check for accidental coincidence in background triggers.

    Parameters
    ----------
    triggers : structured numpy array
        Array containing triggers characteristics.

    n_dets : int, optional
        Number of detectors in the network. The default is 2.

    max_res : float, optional
        Maximal time resolution of ft-maps
    """
    if n_dets == 2:
        start1 = triggers["start1"]
        start2 = triggers["start2"]
        lag = start2 - start1

        min_lag = np.min(np.abs(lag))
        logger.debug(
            "Minimal time shift between detectors: " + format(min_lag, ".0f") + "s."
        )

        if min_lag <= 2 * max_res:  # The threshold of 16s is arbitrary
            logger.warning(
                "The minimal time shift is very low: risk of \
accidental zero-lag."
            )
        else:
            logger.success("No coincident trigger found.")

        times = np.column_stack((start1, start2, triggers["duration"]))
        _, c = np.unique(times, axis=0, return_counts=True)

        if np.all(c == 1):
            logger.success(
                "All triggers have a different starting time: no double counting"
            )
        else:
            logger.warning(
                "Some triggers have the same starting time and duration. There might be\
some double counting"
            )


def check_inj_output(p):
    """
    Check that the output of an INJ dag is complete.

    Parameters
    ----------
    p : dict
        Parameters file of the DAG..
    """
    all_ok = 1

    waveforms_dic = read_yaml(p["WAVEFORM_LIST"])
    waveforms = waveforms_dic.keys()

    for wvf in waveforms:
        output_path = p.get("INJ_DIR", "inj") + "/" + wvf
        if not os.path.exists(output_path):
            logger.warning("Results for waveform " + wvf + "not found!")
            all_ok = 0
            continue

        alphas_requested = waveforms_dic[wvf]

        if type(alphas_requested) == dict:
            alpha_low = np.log10(alphas_requested["LOW"])
            alpha_up = np.log10(alphas_requested["HIGH"])
            n_alphas = int(alphas_requested["N"])
            alphas_requested = 10 ** np.linspace(alpha_low, alpha_up, n_alphas)

        for alpha in alphas_requested:
            alpha_str = format(alpha, ".2e")

            output_path = output_path = (
                p.get("INJ_DIR", "inj") + "/" + wvf + "/" + alpha_str
            )
            if not os.path.exists(output_path):
                logger.warning(
                    "Results for waveform "
                    + wvf
                    + " and alpha \
= "
                    + str(alpha)
                    + " not found!"
                )
            all_ok = 0

            continue

            trigger_files = glob.glob(output_path + "/triggers*")
            if len(trigger_files) != p["INJ"]["N_INJ"]:
                logger.warning(
                    "In folder "
                    + output_path
                    + ", it seems not all injecions have been performed!"
                )
                logger.warning(
                    str(len(trigger_files))
                    + " output files found while "
                    + str(p["INJ"]["N_INJ"])
                    + " injections should have been done."
                )
                all_ok = 0

    if all_ok == 1:
        logger.success("All output files are present.")

    return


def copy_parameter_files(main_params, report_dir):
    """
    Copy relevant parameter file used by the search into the report directory.

    Parameters
    ----------
    main_params : dict
        Main parameters dictionary (bkg.yml or inj.yml).
    report_dir : str
        Path to report directory.

    Returns
    -------
    None.

    """
    if "SEGMENTS_FILE" in main_params:
        os.popen("cp " + main_params["SEGMENTS_FILE"] + " " + report_dir)

    if "WINDOWS_FILE" in main_params:
        os.popen("cp " + main_params["WINDOWS_FILE"] + " " + report_dir)

    if "WAVEFORMS_FILE" in main_params:
        os.popen("cp " + main_params["WAVEFORMS_FILE"] + " " + report_dir)

    if main_params.get("DO_FREQUENCY_NOTCH", False) == True:
        os.popen("cp " + main_params["FREQUENCY_NOTCH_FILE"] + " " + report_dir)

    if "RUN_PARAMS_FILE" in main_params:
        os.popen("cp " + main_params["RUN_PARAMS_FILE"] + " " + report_dir)

    if (
        main_params.get("DO_MC", False) == True
        or main_params.get("DATA_TYPE", None) == "MC"
    ):
        for ifo in main_params["IFOS"]:
            os.popen("cp " + main_params["PSD_FILES"][ifo] + " " + report_dir)
        logger.debug("PSD files copied")

    if "CLUSTER_PARAMS_FILE" in main_params:
        os.popen("cp " + main_params["CLUSTER_PARAMS_FILE"] + " " + report_dir)
        logger.debug("Clustering parameters file copied")

    if main_params.get("DO_REMOVE_SEGMENTS", False) == True:
        os.popen("cp " + main_params["TIME_NOTCH_FILE"] + " " + report_dir)


def compute_analyzed_segments(params):
    windows = np.loadtxt(params["WINDOWS_FILE"])
    segments_analyzed = generate_segments_from_windows(windows)

    t_obs_1 = compute_total_time(windows)
    t_obs_2 = compute_analyzed_time(segments_analyzed)

    if t_obs_1 != t_obs_2:
        logger.warning(
            "Total observing time differs from 2 methods: "
            + str(t_obs_1)
            + "s vs "
            + str(t_obs_2)
            + " s."
        )

    else:
        logger.debug(
            "Total observing time: " + format(t_obs_1 / 86400, ".2f") + " days."
        )

    # Gating
    gates_info_dir = params["PREPROC_DIR"] + "/gates"
    gated_time = 0
    for ifo in params["IFOS"]:
        gates = extract_gated_times(gates_info_dir, ifo)
        gated_time += np.sum(np.diff(gates, axis=1))

    frac_gated = gated_time / t_obs_1
    logger.info(
        "Total gated time: "
        + format(gated_time / 86400, ".2f")
        + " days ("
        + format(frac_gated * 100, ".2f")
        + "%)."
    )

    # Time notch
    if params.get("DO_REMOVE_SEGMENTS", False) == True:
        segments_notched = np.loadtxt(params["TIME_NOTCH_FILE"])
        notched_time = compute_analyzed_time(segments_notched)
        frac_notched = notched_time / t_obs_1

        logger.info(
            "Total notched time: "
            + format(notched_time / 86400, ".2f")
            + " days ("
            + format(frac_notched * 100, ".2f")
            + "%)."
        )

    else:
        notched_time = 0

    t_obs_final = t_obs_1 - gated_time - notched_time
    logger.info("Total analyzed time: " + format(t_obs_final / 86400, ".2f") + " days.")

    return t_obs_1, segments_analyzed
