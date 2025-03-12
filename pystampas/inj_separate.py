#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
This module manages injection campaigns when running a search around separate
events.
It has been created for the November 2022 FRB search.
"""
import os
import socket
import sys

import numpy as np

from pystampas.ftmap import FTmap
from pystampas.injections import Injection
from pystampas.params import read_inj_params, read_params, read_yaml
from pystampas.preproc import preproc_for_one_window
from pystampas.stage1 import stage1_for_one_window
from pystampas.stage2 import stage2_for_one_cluster
from pystampas.trigger import trigger_2det_type
from pystampas.windows import select_windows


def dag_inj_separate(params_file="params/inj.yml"):
    """Set up Condor dag for injections campaign (INJ)

    Parameters
    ----------
    params_file : str, optional
        Path to parameters file to be used. The default is 'params/inj.yml'.

    Returns
    -------
    None.

    """
    print("\nSet up INJ dag...\n")

    # Read parameters and waveform dictionnary
    p = read_params(params_file, analysis_type="inj", check=False)
    ifos = p["IFOS"]
    N_inj = p["INJ"]["N_INJ"]
    max_duration = p["INJ"]["MAX_DURATION"]
    wvf_dic = read_yaml(p.get("WAVEFORM_LIST", "params/waveforms.yml"))

    waveforms = list(wvf_dic.keys())

    # Create subdirectories
    dag_dir = p.get("DAG_DIR", "dag/INJ")
    os.makedirs(dag_dir, exist_ok=True)

    output_dir = p.get("INJ_DIR", "inj/")

    os.makedirs(output_dir, exist_ok=True)
    project_dir = os.path.split(os.getcwd())[-1]
    scratchPath = "/scratch/" + os.environ.get("USER") + "/" + project_dir

    try:
        os.makedirs(scratchPath + "/logs/inj", exist_ok=True)
    except (PermissionError, FileNotFoundError):
        print(
            "Cannot access /scratch directory. Logs will be written in the current directory."
        )
        os.makedirs("logs/inj", exist_ok=True)
        scratchPath = "."

    # Create windows file from segments
    win_files = p["WINDOWS_FILE"]

    wins = {}
    for k, v in win_files.items():
        wins[k] = np.loadtxt(v, ndmin=2)
        print("Read windows file " + v + " for detector " + k + ".")

    # Generate injection parameters and save them in a file
    print("Generate injection times and parameters")
    times = generate_injection_times_separate(wins, N_inj, max_duration)
    ra, dec, iota, psi, t0 = generate_injection_parameters_separate(p)

    all_params = np.column_stack((times, ra, dec, iota, psi, t0))
    filename = dag_dir + "/injection_parameters.txt"
    np.savetxt(filename, all_params, fmt="%s")

    # Create and write the dag file
    # 1 JOB = 1 Waveform, 1 Alpha factor and JOB_SIZE injections to perform
    print("Write dag file...")
    jobId = 1
    dag_file = dag_dir + "/" + p.get("DAG_FILE_INJ", "pystampas_inj.dag")
    with open(dag_file, "w") as f:
        for wvf in waveforms:
            # Amplitude factors can be specified as a list or with lower and upper values and number

            if type(wvf_dic[wvf]) == list:
                alphas = wvf_dic[wvf]
                alphas = np.array(alphas).astype(float)

            elif type(wvf_dic[wvf]) == dict:
                alpha_low = np.log10(wvf_dic[wvf]["LOW"])
                alpha_up = np.log10(wvf_dic[wvf]["HIGH"])
                n_alphas = int(wvf_dic[wvf]["N"])
                alphas = 10 ** np.linspace(alpha_low, alpha_up, n_alphas)

            for alpha in alphas:
                if os.path.exists(
                    "inj/" + "".join(ifos) + "/" + wvf + "/" + str(alpha)
                ):
                    continue  # Skip if this factor is already done (sometimes you restart dag with new alphas)
                istart = 0
                while istart < N_inj:
                    f.write("JOB " + str(jobId) + " dag/pystampas_inj.sub \n")
                    f.write("RETRY " + str(jobId) + " 1 \n")
                    f.write("VARS " + str(jobId) + " ")
                    f.write('CMD="--job_inj_separate" ')
                    f.write('WVF="' + wvf + '" ')
                    f.write('ALPHA="' + str(alpha) + '" ')
                    f.write('ISTART="' + str(istart) + '" ')
                    f.write('JOB_ID="' + str(jobId) + '" ')
                    f.write('PARAMS_FILE="' + str(params_file) + '" ')
                    f.write('scratchPath="' + scratchPath + '" ')
                    f.write('PROJECT_DIR="' + str(os.environ["PWD"]) + '" ')
                    f.write('USER="' + str(os.environ["USER"]) + '" ')
                    f.write("\n \n")

                    jobId = jobId + 1
                    istart = istart + p["JOB_SIZE"]

    print("Dag file created : " + dag_file + " contains " + str(jobId - 1) + " jobs.\n")
    print("To run the dag : condor_submit_dag " + dag_file + ".\n")


def job_inj_separate(wvf, alpha, istart, params_file):
    """Function called by INJ HTCondor jobs.

    One job performs a given number of injections for a given waveform and amplitude factor.

    Parameters
    ----------
    ifo1s: [str]
        List of detectors
    wvf : str
        Name of the waveform.
    alpha : float
        Amplitude factor.
    istart : int
        Index of the first window to process.
    Notes
    -----
    Windows index refer to a windows list located in dag/INJ.
    The detectors 'ifo1' and 'ifo2' are treated symmetrically.
    """
    print("Hostname: " + os.uname()[1] + "\n")
    print("Hostname2: " + socket.getfqdn() + "\n")

    print("Starting INJ job for waveform " + wvf + " and alpha = " + str(alpha) + "...")

    # Read parameter files
    p = read_params(params_file, analysis_type="inj")
    p_inj = read_inj_params(wvf)
    inj_params_file = p["DAG_DIR"] + "/injection_parameters.txt"
    ifos = p["IFOS"]
    try:
        inj_params = np.loadtxt(inj_params_file, ndmin=2)
        times1 = inj_params[:, 0]
        times2 = inj_params[:, 1]
        ra1 = inj_params[:, 2]
        ra2 = inj_params[:, 3]
        dec1 = inj_params[:, 4]
        dec2 = inj_params[:, 5]
        iota1 = inj_params[:, 6]
        iota2 = inj_params[:, 7]
        psi1 = inj_params[:, 8]
        psi2 = inj_params[:, 9]
        t1 = inj_params[:, 10]
        t2 = inj_params[:, 11]

    except OSError as error:
        print(
            "Error : impossible to read injection parameters file "
            + inj_params_file
            + "."
        )
        print(error)
        sys.exit(1)

    win_files = p["WINDOWS_FILE"]

    wins = {}
    for k, v in win_files.items():
        wins[k] = np.loadtxt(v, ndmin=2)
        print("Read windows file " + v + " for detector " + k + ".")

    p["INJ"]["WVF"] = wvf
    p["INJ"]["ALPHA"] = alpha

    trigger_dtype = trigger_2det_type

    # -- MAIN LOOP OVER INJECTIONS -- #
    # One iteration = one injection
    for i_inj in range(istart, min(istart + p["JOB_SIZE"], p["INJ"]["N_INJ"])):
        print("Perform injection number " + str(i_inj) + " ...\n")
        all_triggers = np.empty(0, dtype=trigger_dtype)

        # Set injection parameters
        inj_params1 = {
            "WVF": p["INJ"]["WVF"],
            "ALPHA": p["INJ"]["ALPHA"],
            "START": times1[i_inj],
            "RA": ra1[i_inj],
            "DEC": dec1[i_inj],
            "IOTA": iota1[i_inj],
            "PSI": psi1[i_inj],
            "FIXED_T0": t1[i_inj],
        }

        inj_params2 = {
            "WVF": p["INJ"]["WVF"],
            "ALPHA": p["INJ"]["ALPHA"],
            "START": times2[i_inj],
            "RA": ra2[i_inj],
            "DEC": dec2[i_inj],
            "IOTA": iota2[i_inj],
            "PSI": psi2[i_inj],
            "FIXED_T0": t2[i_inj],
        }

        # Instanciate Injection objects
        inj1 = Injection(inj_params1)
        inj2 = Injection(inj_params2)

        # Select window(s) that overlap the injection (between 2 and 3)
        i_good_wins1 = select_windows(
            wins[ifos[0]], inj1.start, inj1.start + p_inj["DURATION"]
        )[0]
        i_good_wins2 = select_windows(
            wins[ifos[1]], inj2.start, inj2.start + p_inj["DURATION"]
        )[0]

        print("Indexes of windows that overlap the injection: ")
        print(ifos[0] + ": " + str(i_good_wins1))
        print(ifos[1] + ": " + str(i_good_wins2))
        print("They should be the same for both detectors...")
        # Perform analysis on these windows only
        for i in i_good_wins1:
            triggers = inject_in_one_window_separate(ifos, wins, i, p, inj1, inj2)
            # Numpy structred array containing triggers characteristics

            all_triggers = np.append(all_triggers, triggers)
        # Save triggers and injection parameters
        alpha = p["INJ"]["ALPHA"]
        output_dir = p["INJ_DIR"] + "/" + p["INJ"]["WVF"] + "/" + format(alpha, ".2e")
        os.makedirs(output_dir, exist_ok=True)
        fname_trig = output_dir + "/triggers_" + str(i_inj)
        np.save(fname_trig, all_triggers)

        fname_snr = output_dir + "/snr_" + str(i_inj) + ".txt"
        with open(fname_snr, "w") as f:
            for ifo in ifos:
                if ifo == ifos[0]:
                    f.write(
                        ifo + "\t" + format(inj1.snr_characteristic[ifo], ".2f") + "\n"
                    )

                else:
                    f.write(
                        ifo + "\t" + format(inj2.snr_characteristic[ifo], ".2f") + "\n"
                    )

        # with open(fname_snr, 'w') as f:
        #     yaml.dump(inj.snr_characteristic, f)

        print("Job done.")


def inject_in_one_window_separate(ifos, wins, window_index, p, inj1, inj2):
    """Perform an injection in a single window and try to recover it.

    Parameters
    ----------
    ifos : array of str
        List of detectors, e.g ['H1', 'L1'].
    windows_list : 2d array of float
        List of windows
    windows_index: int
        Index of window to process in the list.
    p : Dict
        Parameters dictionary.
    inj : Injection
        Injection object.

    Returns
    -------
    all_triggers : Numpy structured array of triggers.
        List of triggers extracted from this window.
    """

    ifo1 = ifos[0]
    ifo2 = ifos[1]

    start1 = wins[ifo1][window_index, 0]
    stop1 = wins[ifo1][window_index, 1]

    start2 = wins[ifo2][window_index, 0]
    stop2 = wins[ifo2][window_index, 1]

    print(
        "Process window number "
        + str(window_index)
        + "that corresponds \
to times: "
    )
    print(ifo1 + ": " + format(start1, ".0f") + " to " + format(stop1, ".0f"))
    print(ifo2 + ": " + format(start2, ".0f") + " to " + format(stop2, ".0f"))

    trigger_dtype = trigger_2det_type

    all_triggers = []
    # Build ft-maps and extract clusters
    ftmaps = np.zeros(2, dtype=FTmap)

    # Manage windows
    # STAGE 1 - Injection and clustering in each detector

    print("Run preproc and stage 1 for ifo " + ifo1)
    ifo1_ftmaps = preproc_for_one_window(ifo1, start1, stop1, p, inj1)
    clusters1 = stage1_for_one_window(ifo1_ftmaps, ifo1, start1, stop1, p)
    ftmap1 = FTmap.concatenate(ifo1_ftmaps)

    print("Run preproc and stage 1 for ifo " + ifo2)
    ifo2_ftmaps = preproc_for_one_window(ifo2, start2, stop2, p, inj2)
    clusters2 = stage1_for_one_window(ifo2_ftmaps, ifo2, start2, stop2, p)
    ftmap2 = FTmap.concatenate(ifo2_ftmaps)

    # STAGE 2 - Cross-correlation

    print("Run stage 2:")

    for cl in clusters1:
        ftmap2_cl = ftmap2.crop_frequencies(cl.yspan[0], cl.yspan[1])
        offset = ftmap2.t0 - ftmap1.t0
        ftmap2_cl.t0 = ftmap1.t0  # Set fake GPS time
        ftmap2_cl = ftmap2_cl.crop(cl.xspan[0], cl.xspan[1])
        ftmap2_cl.t0 = ftmap2_cl.t0 + offset  # Get back correct GPS time

        ftmaps = [cl, ftmap2_cl]
        ifos_ordered = [ifo1, ifo2]
        triggers = stage2_for_one_cluster(ftmaps, ifos_ordered, p)

        for trigger in triggers:
            trigger_characs = trigger.to_tuple(2)
            all_triggers.append(trigger_characs)

    for cl in clusters2:
        ftmap1_cl = ftmap1.crop_frequencies(cl.yspan[0], cl.yspan[1])
        offset = ftmap1.t0 - ftmap2.t0
        ftmap1_cl.t0 = ftmap2.t0  # Set fake GPS time
        ftmap1_cl = ftmap1_cl.crop(cl.xspan[0], cl.xspan[1])
        ftmap1_cl.t0 = ftmap1_cl.t0 + offset  # Get back correct GPS time

        ftmaps = [cl, ftmap1_cl]
        ifos_ordered = [ifo2, ifo1]
        triggers = stage2_for_one_cluster(ftmaps, ifos_ordered, p)

        for trigger in triggers:
            trigger_characs = trigger.to_tuple(2)
            all_triggers.append(trigger_characs)

    all_triggers = np.array(all_triggers, dtype=trigger_dtype)
    return all_triggers


def generate_injection_times_separate(wins, N_inj, max_duration):
    """Generate random injection times taking into account that each detector
    does not analyze the same set of windows.

    Parameters
    ----------
    wins : dict
        Dictionary containing windows for each ifo
        (e.g wins['H1'] = [[0,500],[500,1000]]...)
    N_inj : int
        Number of injections to perform.
    max_duration : float
        Maximal duration of an injection.

    Returns
    -------
    t_start : 2d array of float
        Starting time of injections in each detector.

    Note
    ----
    Only works for a 2 detectors network for now.
    Tested in test/test_injection_params.py.
    """
    ifos = list(wins.keys())

    wins1 = wins[ifos[0]]
    wins2 = wins[ifos[1]]

    n_wins = len(wins1)
    win_duration = wins1[0, 1] - wins1[0, 0]
    assert len(wins1) == len(wins2)

    # Select random window indices
    i_win = np.random.randint(0, n_wins, N_inj)

    t_win = np.random.random(N_inj) * (win_duration - max_duration)

    t_start = np.zeros((N_inj, 2))

    for i in range(N_inj):
        j = i_win[i]
        t_start[i, 0] = wins1[j, 0] + t_win[i]
        t_start[i, 1] = wins2[j, 0] + t_win[i]

    return t_start


def generate_injection_parameters_separate(p):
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

    Note
    ----
    Tested in test/test_injection_params.py.
    """

    N_inj = p["INJ"]["N_INJ"]
    ifos = p["IFOS"]
    ifo1 = ifos[0]
    ifo2 = ifos[1]

    ra = np.zeros((N_inj, 2))
    dec = np.zeros((N_inj, 2))
    iota = np.zeros((N_inj, 2))
    psi = np.zeros((N_inj, 2))
    t0 = np.zeros((N_inj, 2))

    # Right ascension : uniform between 0 and 24 hours
    if p["INJ"]["RA"] == "random":
        ra = np.random.random((N_inj, 2)) * 24
    else:
        ra[:, 0] = np.repeat(p["INJ"]["RA"][ifo1], N_inj)
        ra[:, 1] = np.repeat(p["INJ"]["RA"][ifo2], N_inj)

    if p["INJ"]["DEC"] == "random":
        dec = (180 / np.pi) * (
            np.arccos(1 - 2 * np.random.random(N_inj, 2)) - np.pi / 2
        )
    else:
        dec[:, 0] = np.repeat(p["INJ"]["DEC"][ifo1], N_inj)
        dec[:, 1] = np.repeat(p["INJ"]["DEC"][ifo2], N_inj)

    # Source inclination : cos(iota) uniform in [-1,1] (iota in [0, pi])
    if p["INJ"]["IOTA"] == "random":
        iota = np.arccos(1 - 2 * np.random.random((N_inj, 2)))
    else:
        iota[:, 0] = np.repeat(p["INJ"]["IOTA"][ifo1], N_inj)
        iota[:, 1] = np.repeat(p["INJ"]["IOTA"][ifo2], N_inj)

    # Polarization angle : uniform in [0, 2 pi]
    if p["INJ"]["PSI"] == "random":
        psi = 2 * np.pi * np.random.random((N_inj, 2))  # rad
    else:
        psi[:, 0] = np.repeat(p["INJ"]["PSI"][ifo1], N_inj)
        psi[:, 1] = np.repeat(p["INJ"]["PSI"][ifo2], N_inj)

    if p["INJ"]["FIXED_T0"] != "none":
        t0[:, 0] = np.repeat(p["INJ"]["FIXED_T0"][ifo1], N_inj)
        t0[:, 1] = np.repeat(p["INJ"]["FIXED_T0"][ifo2], N_inj)

    return ra, dec, iota, psi, t0
