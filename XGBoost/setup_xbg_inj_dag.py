#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Set up HTCondor DAG for XGBoost injections run.

The workflow consists in injecting various adhoc waveforms (sine Gaussian or white noise bursts)
and recovering the associated triggers to generate a training dataset for XGBoost.

Arguments
---------
params_file : str
    Path to main parameters file (inj.yml).
"""

import argparse
import os
import sys

import numpy as np
from loguru import logger

from pystampas.params import read_yaml
from pystampas.windows import (compute_total_time,
                               generate_windows_from_segments)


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
        help="Path to main parameters file",
    )

    args = parser.parse_args()

    return args


def generate_injection_times(wins, N):
    """
    Generate random injection times compatible with the list of analysis windows.

    Parameters
    ----------
    wins : 2d array [float]
        Array contaning windows boundaries.
    N : int
        Number of injections to generate.

    Returns
    -------
    t_start : 1d array [float]
        List of selected injection times.

    """
    win_start = wins[:, 0]
    t_start = np.random.choice(win_start, N)

    return t_start


def generate_injection_extrinsic_parameters(p):
    """Generate a unique set of parameters for the whole injection campaign

    Parameters
    ----------
    p : Dict
        Parameters dictionary.

    Returns
    -------
    ra : array of float
        List of right ascensions [Hrs].
    dec : array of float
        List of declinations [deg].
    iota : array of float
        List of inclination angles [rad].
    psi : array of float
        List of polarization angles [rad].
    alpha : array of float
        List of amplitude factors.
    """
    N_inj = p["INJ"]["N_INJ"]

    # Right ascension : uniform between 0 and 24 hours
    if p["INJ"]["RA"] == "random":
        ra = np.random.random(N_inj) * 24
    else:
        ra = np.repeat(p["INJ"]["RA"], N_inj)

    if p["INJ"]["DEC"] == "random":
        dec = (180 / np.pi) * (np.arccos(1 - 2 * np.random.random(N_inj)) - np.pi / 2)
    else:
        dec = np.repeat(p["INJ"]["DEC"], N_inj)

    # Source inclination : cos(iota) uniform in [-1,1] (iota in [0, pi])
    if p["INJ"]["IOTA"] == "random":
        iota = np.arccos(1 - 2 * np.random.random(N_inj))
    else:
        iota = np.repeat(p["INJ"]["IOTA"], N_inj)

    # Polarization angle : uniform in [0, 2 pi]
    if p["INJ"]["PSI"] == "random":
        psi = 2 * np.pi * np.random.random(N_inj)  # rad
    else:
        psi = np.repeat(p["INJ"]["PSI"], N_inj)

    alpha = (
        np.random.random(N_inj) * (p["INJ"]["ALPHA_MAX"] - p["INJ"]["ALPHA_MIN"])
        + p["INJ"]["ALPHA_MIN"]
    )

    return ra, dec, iota, psi, alpha


def generate_wnb_parameter(N_inj, p_wnb):
    """
    Generate random paramters for white noise burst waveforms.

    Parameters
    ----------
    N_inj : int
        Number of injections to perform.
    p_wnb : dict
        Dictionary containing parameters range.

    Returns
    -------
    fmin : [float]
        Minimal frequency.
    fmax : [float]
        Maximal frequency.
    tau : [float]
        Duration.
    sigma : [float]
        Amplitude of the white noise.
    """
    # Generate fmin and fmax from f0 and delta_f
    f0 = np.random.random(N_inj) * (p_wnb["F0_MAX"] - p_wnb["F0_MIN"]) + p_wnb["F0_MIN"]
    delta_f = (
        np.random.random(N_inj) * (p_wnb["DF_MAX"] - p_wnb["DF_MIN"]) + p_wnb["DF_MIN"]
    )

    fmin = f0 - delta_f
    fmax = f0 + delta_f

    tau = (
        np.random.random(N_inj) * (p_wnb["TAU_MAX"] - p_wnb["TAU_MIN"])
        + p_wnb["TAU_MIN"]
    )
    sigma = (
        np.random.random(N_inj) * (p_wnb["SIGMA_MAX"] - p_wnb["SIGMA_MIN"])
        + p_wnb["SIGMA_MIN"]
    )

    return fmin, fmax, tau, sigma


def generate_sg_parameter(N_inj, p_sg):
    """
    Generate random paramters for sine Gaussian waveforms.

    Parameters
    ----------
    N_inj : int
        Number of injections to perform.
    p_sg: dict
        Dictionary containing parameters range.

    Returns
    -------
    f0 : [float]
        Central frequency.
    tau : [float]
        Characteristic time.
    h0 : [float]
        Amplitude.
    """

    f0 = np.random.random(N_inj) * (p_sg["F0_MAX"] - p_sg["F0_MIN"]) + p_sg["F0_MIN"]

    tau = (
        np.random.random(N_inj) * (p_sg["TAU_MAX"] - p_sg["TAU_MIN"]) + p_sg["TAU_MIN"]
    )
    h0 = np.random.random(N_inj) * (p_sg["H0_MAX"] - p_sg["H0_MIN"]) + p_sg["H0_MIN"]

    return f0, tau, h0


args = parse_input()
logger.info("\nSet up XGB-INJ workflow...\n")

# Read parameters and waveform dictionnary
p = read_yaml(args.params_file)


# Create subdirectories
dag_dir = p.get("DAG_DIR", "dag/XGB")
os.makedirs(dag_dir, exist_ok=True)

output_dir = p.get("INJ_DIR", "xgb_inj/")

os.makedirs(output_dir, exist_ok=True)
project_dir = os.path.split(os.getcwd())[-1]
scratchPath = "/scratch/" + os.environ.get("USER") + "/" + project_dir
try:
    os.makedirs(scratchPath + "/logs/xgb_inj", exist_ok=True)
except (PermissionError, FileNotFoundError, OSError):
    logger.warning(
        "Cannot access /scratch directory. Logs will be written in the current directory."
    )
    os.makedirs("logs/xgb_inj", exist_ok=True)
    scratchPath = "."

# Create windows file from segments
win_file = p["WINDOWS_FILE"]
logger.debug("Generate windows from segments...")
segments_file = p.get("SEGMENTS_FILE", None)

try:
    segments = np.loadtxt(segments_file, ndmin=2, usecols=(1, 2))
except Exception:
    logger.warning("Segments file " + str(segments_file) + " not found.")

    if p.get("DO_MC", False) == True or p["DATA_TYPE"] == "MC":
        logger.debug(
            "A continuous data segment will be taken for Monte Carlo analysis."
        )
        segments = np.array([[p["START"] - 16.0, p["STOP"] + 16.0]])
    else:
        logger.error("A segments file is mandatory to analyze real data.")
        sys.exit(1)

buffer = p["TIME_BUFFER"] * np.max(p["DELTA_T"]) + p.get("HP_BUFFER", 2)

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

np.savetxt(win_file, wins, fmt="%.0f")

total_time = compute_total_time(wins)

logger.info(
    "Windows file created : " + win_file + " contains " + str(len(wins)) + " windows."
)
logger.info(
    "Duration of data processed : " + format(total_time / 86400, ".2f") + " day(s)."
)

# Generate injection parameters and save them in a file
logger.info("Generate injection times and parameters")

N_inj = p["INJ"]["N_INJ"]

times = generate_injection_times(wins, N_inj)
ra, dec, iota, psi, alpha = generate_injection_extrinsic_parameters(p)

waveforms = []

if "WNB" in p:
    fmin, fmax, tau, sigma = generate_wnb_parameter(N_inj, p["WNB"])
    inj_params = np.column_stack(
        (times, alpha, ra, dec, iota, psi, fmin, fmax, tau, sigma)
    )
    np.savetxt("params/params_wnb.txt", inj_params)
    waveforms.append("white_noise_burst")
if "SG" in p:
    f0, tau, h0 = generate_sg_parameter(N_inj, p["SG"])
    inj_params = np.column_stack((times, alpha, ra, dec, iota, psi, f0, tau, h0))
    np.savetxt("params/params_sg.txt", inj_params)
    waveforms.append("sine_Gaussian")

# Generate DAG file
job_size = 1
if "JOB_SIZE" in p:
    job_size = p["JOB_SIZE"]
if "JOB_SIZE_INJ" in p:
    job_size = p["JOB_SIZE_INJ"]

jobId = 1
dag_file = dag_dir + "/" + p.get("DAG_FILE_INJ", "xgb_inj.dag")

with open(dag_file, "w") as f:
    for wvf in waveforms:
        if wvf == "white_noise_burst":
            params_file_inj = "params/params_wnb.txt"
        elif wvf == "sine_Gaussian":
            params_file_inj = "params/params_sg.txt"

        i_start = 0
        while i_start < N_inj:
            i_end = i_start + job_size

            f.write("JOB " + str(jobId) + " dag/xgb_inj.sub \n")
            f.write("RETRY " + str(jobId) + " 1 \n")
            f.write("VARS " + str(jobId) + " ")
            f.write('WVF="' + wvf + '" ')
            f.write('I_START="' + str(i_start) + '" ')
            f.write('I_END="' + str(i_end) + '" ')
            f.write('PARAMS_FILE="' + str(args.params_file) + '" ')
            f.write('PARAMS_FILE_INJ="' + str(params_file_inj) + '" ')
            f.write('JOB_ID="' + str(jobId) + '" ')
            f.write('STAMPASDIR="' + str(os.environ["STAMPASDIR"]) + '" ')
            f.write('scratchPath="' + scratchPath + '" ')

            f.write("\n \n")

            jobId = jobId + 1
            i_start = i_start + job_size

        # Last job merges all trigger files
        output_path = p["INJ_DIR"]
        output_file = output_path + "/triggers_merged"
        f.write("JOB " + str(jobId) + " dag/merge_triggers.sub \n")
        f.write("RETRY " + str(jobId) + " 1 \n")
        f.write("VARS " + str(jobId) + " ")
        f.write('PATH="' + str(output_path) + '" ')
        f.write('OUTPUT_FILE="' + str(output_file) + '" ')
        f.write('JOB_ID="' + str(jobId) + '" ')
        f.write('STAMPASDIR="' + str(os.environ["STAMPASDIR"]) + '" ')
        f.write('scratchPath="' + scratchPath + '" ')
        f.write("\n \n")

        parents = np.arange(1, jobId, 1)
        f.write("PARENT ")
        for iD in parents:
            f.write(str(int(iD)) + " ")
        f.write("CHILD " + str(int(jobId)))


logger.success(
    "Dag file created : " + dag_file + " contains " + str(jobId - 1) + " jobs.\n"
)
logger.info("To run the dag : condor_submit_dag " + dag_file + ".\n")
