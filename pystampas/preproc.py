# -*- coding: utf-8 -*-
"""
Functions related to pre-processing, i.e read data, pre-process them and build
ft-maps.
"""
import glob
import os
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat

import numpy as np
import yaml
from gwpy.spectrogram import Spectrogram
from loguru import logger

from pystampas.ftmap import FTmap
from pystampas.params import read_params
from pystampas.timedata import get_tsd
from pystampas.windows import (compute_total_time,
                               generate_windows_from_segments,
                               intersect_segments)


def dag_preproc(params_file="params/bkg.yml", windows_file=None):
    """Set up Condor for pre-processing data (build ft-maps).

    Read segments file.
    Split segments into windows.
    Group windows into jobs.
    Write .dag file.

    Parameters
    ----------
    ifo : str
        Detector name (H1, L1, V1...)

    """

    logger.info("Set up PREPROC dag... \n")

    p = read_params(params_file, analysis_type="bkg")
    ifos = p["IFOS"]

    # Create subdirectories
    dag_dir = p.get("PREPROC_DAG_DIR", "dag/PREPROC")
    os.makedirs(dag_dir, exist_ok=True)
    os.makedirs(p.get("DAG_DIR", "dag/BKG"), exist_ok=True)

    output_dir = p.get("PREPROC_DIR", "preproc")

    os.makedirs(output_dir, exist_ok=True)
    project_dir = os.path.split(os.getcwd())[-1]
    scratchPath = "/scratch/" + os.environ.get("USER") + "/" + project_dir

    try:
        os.makedirs(scratchPath + "/logs/preproc", exist_ok=True)
    except PermissionError:
        logger.warning(
            "Cannot access /scratch directory. Logs will be written in the current directory."
        )
        os.makedirs("log/preproc", exist_ok=True)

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
            exclude_segments = np.append(exclude_segments, bad_segments)

        if len(exclude_segments) > 0:
            logger.info(
                "The following time segments have been removed from the analysis:"
            )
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

    # Create and write the dag file : 1 job = JOB_SIZE windows to preprocess
    jobId = 1
    dag_file = dag_dir + "/" + p.get("DAG_FILE_PREPROC", "pystampas_preproc.dag")
    with open(dag_file, "w") as f:
        for ifo in ifos:
            wstart = 0
            wstop = -1
            while wstop < N_win - 1:
                wstop = min(wstop + p["JOB_SIZE_PREPROC"], N_win - 1)

                f.write("JOB " + str(jobId) + " dag/pystampas_preproc.sub \n")
                f.write("RETRY " + str(jobId) + " 1 \n")
                f.write("VARS " + str(jobId) + " ")
                f.write('CMD="--job_preproc" ')
                f.write('IFO= "' + str(ifo) + '" ')
                f.write('START_WIN="' + str(wstart) + '" ')
                f.write('STOP_WIN="' + str(wstop) + '" ')
                f.write('JOB_ID="' + str(jobId) + '" ')
                f.write('PARAMS_FILE="' + str(params_file) + '" ')
                f.write('STAMPASDIR="' + str(os.environ["STAMPASDIR"]) + '" ')

                f.write('scratchPath="' + scratchPath + '" ')

                f.write("\n \n")
                jobId = jobId + 1
                wstart = wstop + 1
    logger.success(
        "Dag file created : "
        + dag_file
        + " contains "
        + str(jobId - 1)
        + " jobs.\n\
Run dag with condor_submit_dag "
        + dag_file
        + ".\n"
    )


def job_preproc(ifo, wstart, wstop, jobId, params_file):
    """Function called by PREPROC HTCondor jobs.

    One preproc job builds and saves a given number of ft-maps from a given detector data.

    Parameters
    ----------
    ifo : str
        Name of the detector.
    wstart : int
        Index of the first window to process.
    wstop :  int
        Index of the last window to process.

    Notes
    -----
    Windows index refer to a windows list located in dag/PREPROC.
    """

    t0 = time.time()
    logger.info(
        "Start PREPROC job for detector "
        + ifo
        + " and windows "
        + str(wstart)
        + " to "
        + str(wstop)
        + "..."
    )

    p = read_params(params_file, analysis_type="bkg")
    folder = p.get("PREPROC_DIR", "preproc") + "/" + ifo
    os.makedirs(folder, exist_ok=True)

    # Read windows file (generated by dag_bkg)
    win_file = p["WINDOWS_FILE"]
    try:
        wins = np.loadtxt(win_file, ndmin=2)
    except OSError as error:
        print(error)
        logger.error("Error : impossible to read windows file " + win_file + ".")
        sys.exit(1)

    # Loop over windows to analyze and call main preproc function
    for start, stop in zip(wins[wstart : wstop + 1, 0], wins[wstart : wstop + 1, 1]):
        preproc_for_one_window(ifo, start, stop, p)

    t1 = time.time()
    logger.success("Job done in " + format((t1 - t0) / 60, ".0f") + " min.")


def preproc_for_one_window(ifo, start, stop, params, inj=None, offset=0, event_id=None):
    """Build and save ft-maps for one window and multiple resolutions.

    Parameters
    ----------
    ifo : str
        Name of the detector.
    start : float
        GPS start time of the window.
    stop : float
        GPS end time of the window.
    params : dict
        Dictionnary containing preprocessing parameters.
    injs : pystampas.injections.Injection, optional
        Injection object.

    Returns
    -------
    ft_maps : [gwpy.spectrogram.Spectrogram]
        Array of gwpy Spectrogram objects representing ft-maps for each resolution.

    """

    logger.info(
        "Run preprocessing for window "
        + ifo
        + " ["
        + str(int(start))
        + " "
        + str(int(stop))
        + "]...\n"
    )
    if offset != 0:
        logger.debug(
            "Offset required: will use data from "
            + str(start + offset)
            + " to "
            + str(stop + offset)
        )

    dt = params["DELTA_T"]
    df = params["DELTA_F"]
    fmin = params["FMIN"]
    fmax = params["FMAX"]
    buffer = params.get("TIME_BUFFER", 0) * np.max(dt)
    buffer_beginning = params.get("HP_BUFFER", 2)
    n_res = len(dt)
    params["ifo"] = ifo
    # Get time series
    tsd, gates = get_tsd(
        ifo,
        start - buffer - buffer_beginning,
        stop + buffer,
        params,
        inj,
        offset,
        event_id,
    )

    # Build and save ft-maps of autopower SNR (FFT/sqrt(2*PSD**2))
    ft_maps = np.zeros(n_res, dtype=Spectrogram)
    method = params["PSD_ESTIMATION"]["METHOD"]
    window = params["PSD_ESTIMATION"]["WINDOW"]

    logger.info("Build ft-map for each requested resolution...")

    if params.get("DO_NOT_USE_MULTIPROCESSING", False) == False:
        with ProcessPoolExecutor() as executor:  # Parallel processing
            res = executor.map(
                FTmap.build,
                repeat(tsd),
                repeat(start),
                repeat(stop),
                dt,
                df,
                repeat(fmin),
                repeat(fmax),
                repeat("SNR"),
                repeat(method),
                repeat(window),
            )

        # Manage output
        for i, ftmap in enumerate(res):
            ft_maps[i] = ftmap

    else:
        for i in range(n_res):
            ft_maps[i] = FTmap.build(
                tsd, start, stop, dt[i], df[i], fmin, fmax, "SNR", method, window
            )
    # Apply frequency notch if requested
    if params.get("DO_FREQUENCY_NOTCH", False) == True:
        logger.debug("Apply frequency notch")
        freqnotch_file = params["FREQUENCY_NOTCH_FILE"]
        bad_freqs = np.loadtxt(freqnotch_file)

        for i, ft_map in enumerate(ft_maps):
            if len(bad_freqs) > 0:
                ft_map.notch_frequencies(bad_freqs)

    # Apply hot pixel cut if requested
    if params.get("DO_HOT_PIXEL_CUT", False) == True:
        logger.debug("Apply hot pixel cut")
        thr = params["HOT_PIXEL_THR"]
        for ftmap in ft_maps:
            ftmap.apply_hot_pixel_cut(thr)

    # Apply self-gating if requested
    n_seeds = 0
    n_pixs_total = 0
    full_gate = False
    if params.get("SELF_GATE_MAPS", False) == True:
        for ftmap in ft_maps:
            pixs = ftmap.abs().value.flatten()
            n_seeds = n_seeds + len(pixs[pixs > 2])
            n_pixs_total = n_pixs_total + len(pixs)
        logger.debug("Number of seeds: " + str(n_seeds))
        thr = params["SELF_GATE_THR"]
        if n_seeds / n_pixs_total > thr:
            logger.debug("Self-gate window")
            full_gate = True
            for ftmap in ft_maps:
                ftmap[:] = 0 + 0j

    # Save ft-maps if requested
    output_dir = params.get("PREPROC_DIR", "preproc")

    if params.get("SAVE_FTMAPS", True) == True:
        print("Save ft-maps on disk in " + output_dir)
        for i, ft_map in enumerate(ft_maps):
            save_dir = (
                output_dir
                + "/"
                + ifo
                + "/"
                + "RES-"
                + str(dt[i])
                + "s-"
                + str(df[i])
                + "Hz"
            )
            os.makedirs(save_dir, exist_ok=True)
            filename = (
                save_dir
                + "/PREPROC-"
                + "{:10.0f}".format(start)
                + "-"
                + "{:10.0f}".format(stop)
                + ".h5"
            )
            try:
                ft_maps[i].write(filename, path="ABSOLUTE")
            except Exception as e:
                print(e)
                logger.error("Error occured when trying to save FTmap on the disk :")

    # Save png image of ft-maps (optional but sometimes useful feature)
    png_file = "unsaved"
    if params.get("SAVE_FTMAPS_PNG", False) == True:
        ftmap = FTmap.concatenate(ft_maps)
        save_dir = output_dir + "/ftmaps_" + ifo
        os.makedirs(save_dir, exist_ok=True)
        filename = (
            save_dir
            + "/ftmap-"
            + "{:10.0f}".format(start)
            + "-"
            + "{:10.0f}".format(stop)
            + ".png"
        )

        fig, _ = ftmap.abs().plot()
        fig.savefig(filename)
        png_file = filename
    # Search for instrumental lines
    # Save the mean value of each frequency bin for each resolution for further outlier detection.
    if params.get("FIND_LINES", False) == True:
        logger.info("Analyze ft-map for instrumental lines...")

        for i, ftmap in enumerate(ft_maps):
            freqs = ftmap.frequencies.value
            median = np.median(ftmap.abs().value, axis=0)  # average over time
            mean = np.mean(ftmap.abs().value, axis=0)
            save_dir = (
                params["PREPROC_DIR"]
                + "/psd/"
                + ifo
                + "/"
                + "RES-"
                + str(dt[i])
                + "s-"
                + str(df[i])
                + "Hz"
            )
            os.makedirs(save_dir, exist_ok=True)
            filename = (
                save_dir
                + "/PSD-"
                + "{:10.0f}".format(start)
                + "-"
                + "{:10.0f}".format(stop)
                + ".npy"
            )
            if not os.path.exists(filename):
                np.save(filename, np.column_stack((freqs, median, mean)))

    # Generate report for this window
    window_info = dict()
    window_info["detector"] = ifo
    window_info["t_start"] = int(start)
    window_info["t_end"] = int(stop)
    window_info["ftmaps"] = png_file
    window_info["high_SNR_pixels"] = n_seeds
    window_info["self-gate"] = full_gate

    windows_info_dir = params["PREPROC_DIR"] + "/infos"
    os.makedirs(windows_info_dir, exist_ok=True)

    with open(
        windows_info_dir
        + "/window_"
        + ifo
        + "_"
        + format(start, ".0f")
        + "_"
        + format(stop, ".0f")
        + ".yml",
        "w",
    ) as f:
        yaml.dump(window_info, f, sort_keys=False)

    gating_info_dir = output_dir + "/gates"
    os.makedirs(gating_info_dir, exist_ok=True)

    # Generate gating report for this window
    if full_gate == True or len(gates) > 0:
        if full_gate == True:
            gates = [(start, stop)]
        else:
            gates = [(g.start, g.end) for g in gates]

        with open(
            gating_info_dir
            + "/gates_"
            + ifo
            + "_"
            + format(start, ".0f")
            + "_"
            + format(stop, ".0f")
            + ".txt",
            "w",
        ) as f:
            for g in gates:
                f.write(format(g[0], ".2f") + " " + format(g[1], ".2f") + "\n")

    logger.success("Pre-processing done.")
    return ft_maps


# Main function to get single-detector ft-maps
def load_preproc(det, start, stop, params, idx):
    """Load preproc files (single-detector ft-maps).

    Depending on the case, either the ft-maps are read from disk or they are
    built on-the-fly.

    Parameters
    ----------
    det : str
        Name of the detector.
    start : float
        Start GPS time.
    stop : float
        End GPS time.
    params : dict
        Parameters dictionnary.
    idx : int
        Job ID.

    Returns
    -------
    ft_maps : [FTmap]
        List of FTmap objects containing ft-maps of several resolutions for
        the detector and times requested.

    """

    logger.info("Get ft-maps for " + det + " [" + str(start) + " " + str(stop) + "]")

    n_res = len(params["DELTA_T"])
    delta_f = [1 / dt for dt in params["DELTA_T"]]
    ft_maps = np.zeros(n_res, dtype=Spectrogram)

    # Load or build ft-map for each resolution
    if (
        params.get("PREPROC_DIR", "preproc") == "onthefly"
        or params.get("RUN_PREPROC_ONTHEFLY", False) == True
    ):
        logger.debug("Run preprocessing on-the-fly...")
        preproc_params = params
        preproc_params["SAVE_FTMAPS"] = False
        ft_maps = preproc_for_one_window(det, start, stop, preproc_params)

    else:
        logger.debug("Read ft-maps from disk...")
        for i in range(n_res):
            ftmap = load_ftmap(
                params.get("PREPROC_DIR", "preproc"),
                det,
                start,
                stop,
                params["DELTA_T"][i],
                delta_f[i],
                idx,
            )
            ft_maps[i] = ftmap

    # Notch frequencies if requested
    if params.get("DO_FREQUENCY_NOTCH", False) == True:
        logger.debug("Apply frequency notch...")
        for i, ft_map in enumerate(ft_maps):
            freqnotch_file = params["FREQUENCY_NOTCH_FILE"]
            bad_freqs = np.loadtxt(freqnotch_file)
            if len(bad_freqs) > 0:
                ft_map.notch_frequencies(bad_freqs)

    # Notch times if requested
    if params.get("DO_REMOVE_SEGMENTS", False) == True:
        timenotch_file = params["TIME_NOTCH_FILE"]
        logger.debug("Check for segments to remove in " + timenotch_file)
        bad_segments = np.loadtxt(timenotch_file, ndmin=2)

        # Manage offset for burst MDC
        if det == "L1":
            offset = params.get("L1_OFFSET", 0)
            bad_segments = bad_segments + offset

        ftmap_segment = np.array([[start, stop]])
        segs = intersect_segments(bad_segments, ftmap_segment)
        if len(segs) > 0:
            logger.debug("Notching segments: ")
            print(segs)
            for i, ft_map in enumerate(ft_maps):
                ft_map.notch_times(segs)

    logger.success("Done getting ft-maps.\n")
    return ft_maps


def load_ftmap(preproc_dir, det, start, stop, delta_t, delta_f, idx):
    """Find and load an ft-map.

    Parameters
    ----------
    preproc_dir : str
        Path to ft-maps directory.
    det : str
        Detector name.
    start : float
        GPS start time of ft-map.
    stop : float
        GPS end time of ft-map.
    delta_t : float
        Time resolution of ft-map.
    delta_f : flaot
        Frequency resolution of ft-map.
    idx : int
        Job ID.

    Returns
    -------
    ft_map : FTmap
        FTmap object containing the requested ft-map.
    """

    good_files = np.empty(0)
    folder = (
        preproc_dir
        + "/"
        + det
        + "/"
        + "RES-"
        + str(delta_t)
        + "s-"
        + str(delta_f)
        + "Hz"
    )
    files = sorted(glob.glob(folder + "/PREPROC*.npz"))
    for f in files:
        t_1, t_2 = re.findall("[0-9]{10}", f)
        if float(t_1) <= stop and float(t_2) >= start:
            good_files = np.append(good_files, f)

    # Remove double  files
    good_files = np.unique(good_files)
    if len(good_files) == 0:
        logger.error("Error : could not find files")

    ft_map = FTmap.load(good_files[0])

    for f in good_files[1:]:
        logger.debug("Loading ft-map from file " + f + "...")
        ftmap = FTmap.load(f)
        ft_map = ft_map.append(ftmap, inplace=False)

    ft_map = ft_map.crop(start=start, end=stop)
    if ft_map.xspan[0] == start and ft_map.xspan[1] == stop:
        logger.debug("Ftmap read correctly.")
    else:
        logger.warning(
            "Ftmap start and end do not correspond to requested start and end :"
        )
        print(ft_map.xspan[0], start)
        print(ft_map.xspan[1], stop)

    return FTmap(ft_map)
