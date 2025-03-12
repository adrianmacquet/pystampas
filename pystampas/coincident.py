#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
This module contains functions to manage coincident analyzes done on
time-shifted data. It has been primarily design to perform the search for
a long-duration GW counterpart around SGR 1935+2154.
"""

import gc
import os
import socket
import sys
from itertools import permutations

import matplotlib.pyplot as plt
import numpy as np

from pystampas.algorithms import burstegard
from pystampas.algorithms.seedless_multires import SeedlessMultires
from pystampas.cluster import Cluster
from pystampas.ftmap import FTmap
from pystampas.injections import (Injection,
                                  generate_injection_parameters_multiple)
from pystampas.params import read_inj_params, read_params, read_yaml
from pystampas.preproc import load_preproc_coincident, preproc_for_one_window
from pystampas.stage1 import stage1_for_one_window
from pystampas.trigger import Trigger, trigger_2det_type
from pystampas.windows import (compute_total_time,
                               generate_windows_from_segments)


def make_dag_coincident(params_file="params/coincident.yml"):
    print("Set up dag for coincident analysis...\n")

    # Read parameters
    p = read_params(params_file, analysis_type="bkg", check=False)
    ifos = p["IFOS"]

    # Create subdirectories
    dag_dir = p.get("DAG_DIR", "dag/BKG")
    os.makedirs(dag_dir, exist_ok=True)

    output_dir = p.get("CLUSTERS_DIR", "stage1/clusters")

    os.makedirs(output_dir, exist_ok=True)
    project_dir = os.path.split(os.getcwd())[-1]
    scratchPath = "/scratch/" + os.environ.get("USER") + "/" + project_dir

    try:
        os.makedirs(scratchPath + "/logs/stage2", exist_ok=True)
        os.makedirs(scratchPath + "/logs/stage2_zerolag", exist_ok=True)

    except (PermissionError, FileNotFoundError):
        print(
            "Cannot access /scratch directory. Logs will be written in the current directory."
        )
        os.makedirs("logs/stage2", exist_ok=True)
        os.makedirs("logs/stage2_zerolag", exist_ok=True)
        scratchPath = "."

    # Read windows file
    win_files = p["WINDOWS_FILES"]
    assert len(win_files) == len(ifos)
    print("Read windows files")
    try:
        wins1 = np.loadtxt(win_files[0])
        wins2 = np.loadtxt(win_files[1])

    except OSError:
        print("Error : cannot read windows file " + str(win_files[0]) + ".")
        sys.exit(1)

    assert len(wins1) == len(wins2)
    win_dur = wins1[0, 1] - wins1[0, 0]

    onsource_lifetime = win_dur
    bkg_lifetime = onsource_lifetime * len(wins1) * (len(wins2) - 1)

    with open("dag/BKG/lifetime_" + "".join(ifos) + ".txt", "w") as f:
        f.write(str(onsource_lifetime) + "\n")
        f.write(str(bkg_lifetime))
    print(
        "Background lifetime : "
        + format(bkg_lifetime / (86400 * 365.25), ".2f")
        + " years."
    )

    sub_file = "dag/pystampas_coincident.sub"
    dag_file = p.get("DAG_FILE", "dag/BKG/pystampas_coincident.dag")

    # Write dag file
    print("Write dag file")

    with open(dag_file, "w") as f:
        jobId = 1

        for i, j in permutations(range(len(wins1)), 2):
            print(i, j)

            f.write("JOB " + str(jobId) + " " + sub_file + "\n")
            f.write("RETRY " + str(jobId) + " 1 \n")
            f.write("VARS " + str(jobId) + " ")
            f.write('CMD="--job_coincident" ')
            f.write('WIN1="' + str(i) + '" ')
            f.write('WIN2="' + str(j) + '" ')
            f.write('JOB_ID="' + str(jobId) + '" ')
            f.write('PARAMS_FILE="' + str(params_file) + '" ')

            f.write('scratchPath="' + scratchPath + '" ')

            f.write("\n \n")
            jobId = jobId + 1

    print(
        "Dag file created : " + dag_file + " contains " + str(jobId - 1) + " job(s).\n"
    )
    print("To run the dag : condor_submit_dag " + dag_file + ".\n")


def run_job_coincident(win1, win2, jobId, params_file):
    print("Hostname: " + os.uname()[1] + "\n")
    print("Hostname2: " + socket.getfqdn() + "\n")

    all_triggers = []

    p = read_params(params_file, analysis_type="bkg", check=False)

    ifos = p["IFOS"]

    # Read windows file
    win_files = p["WINDOWS_FILES"]
    print("Read windows files")
    try:
        wins1 = np.loadtxt(win_files[0])
        wins2 = np.loadtxt(win_files[1])

    except OSError:
        print("Error : cannot read windows file " + str(win_files[0]) + ".")
        sys.exit(1)

    start1 = wins1[win1, 0]
    end1 = wins1[win1, 1]
    start2 = wins2[win2, 0]
    end2 = wins2[win2, 1]

    # Load ft-maps

    preproc_dir1 = p["PREPROC_DIR_1"]
    preproc_dir2 = p["PREPROC_DIR_2"]

    ftmaps1 = load_preproc_coincident(preproc_dir1, ifos[0], start1, end1, p, jobId)
    ftmaps2 = load_preproc_coincident(preproc_dir2, ifos[1], start2, end2, p, jobId)

    # Build ft-map of coincident statistic
    ftmaps_coincident = np.zeros(len(ftmaps1), dtype=FTmap)

    for i in range(len(ftmaps1)):
        ftmaps_coincident[i] = ftmaps1[i].cross_correlate(
            ftmaps2[i], ifos[0], ifos[1], filter_function="abs", filter_params={}
        )

    print(type(ftmaps_coincident[0]))
    # Call clustering algorithm

    clusters = stage1_for_one_window(ftmaps_coincident, ifos[0], start1, end1, p)

    # Save triggers found
    if len(clusters) > 0:
        offset = start2 - start1
        for j, cl in enumerate(clusters):
            trigger = Trigger(cl)

            trigger.starts = [cl.t0.value, cl.t0.value + offset]
            trigger.duration = trigger.xspan[1] - trigger.xspan[0]
            trigger.p_lambda = 0
            trigger.L_lambda = 0
            trigger.residual = 0
            trigger.snr_gamma = np.sum(trigger.value)
            # Compute true number of pixels
            pixs = trigger.value.flatten()
            pixs = pixs[pixs != 0]
            trigger.true_npix = len(pixs)
            trigger.Lambda = trigger.compute_Lambda()
            trigger.snrs = [0, 0]
            trigger.fmin = trigger.yspan[0]
            trigger.fmax = trigger.yspan[1]
            trigger.ra = 0
            trigger.dec = 0
            trigger.snrfracs = [0, 0]
            trigger.ifos = [ifos[0], ifos[1]]
            trigger.coherent_ftmap = ""
            statistic = trigger.Lambda

            # Save coherent ftmap of the trigger if requested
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
                    + "_wins"
                    + str(win1)
                    + "_"
                    + str(win2)
                    + ".png"
                )
                trigger.coherent_ftmap = filename

                fig, ax = np.real(trigger).plot()
                fig.savefig(filename)
                plt.close()

            # Save trigger characteristics to numpy array
            trigger_characs = trigger.to_tuple(2)
            all_triggers.append(trigger_characs)

        save_dir = p["TRIGGERS_DIR"]
        os.makedirs(save_dir, exist_ok=True)
        saved_triggers = np.array(all_triggers, dtype=trigger_2det_type)
        filename = save_dir + "/triggers_job" + str(jobId)
        np.save(filename, saved_triggers)


print("Job done.")

### INJECTIONS ###


def make_dag_inj_coincident(params_file="params/coincident_inj.yml"):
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
    # Read windows file
    win_files = p["WINDOWS_FILES"]
    assert len(win_files) == len(ifos)
    print("Read windows files")
    try:
        wins1 = np.loadtxt(win_files[0])
        wins2 = np.loadtxt(win_files[1])

    except OSError:
        print("Error : cannot read windows file " + str(win_files[0]) + ".")
        sys.exit(1)

    assert len(wins1) == len(wins2)

    win_dur = wins1[0, 1] - wins1[0, 0]

    # Generate injection parameters and save them in a file
    print("Generate random injection times and parameters")

    wid1, wid2, times = generate_injection_times_coincident(
        len(wins1), N_inj, win_dur, max_duration
    )
    ra, dec, iota, psi = generate_injection_parameters_multiple(p)

    all_params = np.column_stack((wid1, wid2, times, ra, dec, iota, psi))
    filename = dag_dir + "/injection_parameters.txt"
    np.savetxt(filename, all_params)

    # Create and write the dag file
    # 1 JOB = 1 Waveform, 1 Alpha factor and JOB_SIZE injections to perform
    print("Write dag file...")
    jobId = 1
    dag_file = dag_dir + "/" + p.get("DAG_FILE_INJ", "pystampas_inj.dag")
    with open(dag_file, "w") as f:
        for wvf in waveforms:
            # Amplitude factors can be specified as a list or with lower and upper values and number
            if type(wvf_dic[wvf] == list):
                alphas = wvf_dic[wvf]
                alphas = np.array(alphas).astype(float)

            elif type(wvf_dic[wvf] == dict):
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
                    f.write('CMD="--job_inj" ')
                    f.write('WVF="' + wvf + '" ')
                    f.write('ALPHA="' + str(alpha) + '" ')
                    f.write('ISTART="' + str(istart) + '" ')
                    f.write('JOB_ID="' + str(jobId) + '" ')
                    f.write('PARAMS_FILE="' + str(params_file) + '" ')

                    f.write('scratchPath="' + scratchPath + '" ')

                    f.write("\n \n")

                    jobId = jobId + 1
                    istart = istart + p["JOB_SIZE"]

    print("Dag file created : " + dag_file + " contains " + str(jobId - 1) + " jobs.\n")
    print("To run the dag : condor_submit_dag " + dag_file + ".\n")


def generate_injection_times_coincident(N_win, N_inj, win_dur, max_duration):
    w1 = np.random.randint(N_win, size=N_inj)
    w2 = np.random.randint(N_win, size=N_inj)
    t = np.random.random(N_inj) * (win_dur - max_duration)

    return w1, w2, t


def run_job_inj_coincident(wvf, alpha, istart, params_file):
    print("Hostname: " + os.uname()[1] + "\n")
    print("Hostname2: " + socket.getfqdn() + "\n")

    print("Starting INJ job for waveform " + wvf + " and alpha = " + str(alpha) + "...")

    # Read parameter files
    p = read_params(params_file, analysis_type="inj", check=False)
    p_inj = read_inj_params(wvf)
    inj_params_file = p["DAG_DIR"] + "/injection_parameters.txt"
    ifos = p["IFOS"]
    try:
        inj_params = np.loadtxt(inj_params_file, ndmin=2)
        w1 = inj_params[:, 0].astype(int)
        w2 = inj_params[:, 1].astype(int)
        times = inj_params[:, 2]
        ra = inj_params[:, 3]
        dec = inj_params[:, 4]
        iota = inj_params[:, 5]
        psi = inj_params[:, 6]

    except OSError as error:
        print(
            "Error : impossible to read injection parameters file "
            + inj_params_file
            + "."
        )
        print(error)
        sys.exit(1)

    # Read windows file
    win_files = p["WINDOWS_FILES"]
    assert len(win_files) == len(ifos)
    print("Read windows files")
    try:
        wins1 = np.loadtxt(win_files[0])
        wins2 = np.loadtxt(win_files[1])

    except OSError:
        print("Error : cannot read windows file " + str(win_files[0]) + ".")
        sys.exit(1)

    assert len(wins1) == len(wins2)

    win_dur = wins1[0, 1] - wins1[0, 0]

    p["INJ"]["WVF"] = wvf
    p["INJ"]["ALPHA"] = alpha

    n_ifos = len(ifos)
    trigger_dtype = trigger_2det_type

    # -- MAIN LOOP OVER INJECTIONS -- #
    # One iteration = one injection
    for i_inj in range(istart, min(istart + p["JOB_SIZE"], p["INJ"]["N_INJ"])):
        print("Perform injection number " + str(i_inj) + " ...\n")
        all_triggers = np.empty(0, dtype=trigger_dtype)

        t = times[i_inj]
        wid1 = w1[i_inj]
        wid2 = w2[i_inj]
        # Set injection parameters
        inj_params = {
            "WVF": p["INJ"]["WVF"],
            "ALPHA": p["INJ"]["ALPHA"],
            "START": 0,
            "RA": ra[i_inj],
            "DEC": dec[i_inj],
            "IOTA": iota[i_inj],
            "PSI": psi[i_inj],
        }
        if "FIXED_T0" in p["INJ"]:
            inj_params["FIXED_T0"] = p["INJ"]["FIXED_T0"]

        # Instanciate Injection object
        inj = Injection(inj_params)

        # Perform analysis on these windows only
        triggers = inject_coincident(inj, ifos, wins1, wins2, wid1, wid2, t, p)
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
                f.write(ifo + "\t" + format(inj.snr_characteristic[ifo], ".2f") + "\n")

    print("Job done.")


def inject_coincident(inj, ifos, wins1, win2, w1, w2, t, p):
    all_triggers = []

    start1 = wins1[w1, 0]
    stop1 = wins1[w1, 1]
    start2 = wins1[w1, 0]
    stop2 = wins1[w1, 1]

    p["INJ"]["START"] = start1 + t
    ftmaps1 = preproc_for_one_window(
        ifos[0], start1, stop1, p, inj, offset=0, event_id=0
    )

    p["INJ"]["START"] = start2 + t
    ftmaps2 = preproc_for_one_window(
        ifos[1], start2, stop2, p, inj, offset=0, event_id=1
    )

    # Build ft-map of coincident statistic
    ftmaps_coincident = np.zeros(len(ftmaps1), dtype=FTmap)

    for i in range(len(ftmaps1)):
        ftmaps_coincident = ftmaps1[i].cross_correlate(
            ftmaps2[i], ifos[0], ifos[1], filter_function="abs", filter_params={}
        )

    # Call clustering algorithm
    clusters = stage1_for_one_window(ftmaps_coincident, ifos[0], start1, stop1, p)

    # Save triggers found
    if len(clusters) > 0:
        offset = start2 - start1
        for j, cl in enumerate(clusters):
            trigger = Trigger(cl)

            trigger.starts = [cl.t0.value, cl.t0.value + offset]
            trigger.duration = trigger.xspan[1] - trigger.xspan[0]
            trigger.p_lambda = 0
            trigger.L_lambda = 0
            trigger.snr_gamma = np.sum(trigger.value)
            # Compute true number of pixels
            pixs = trigger.value.flatten()
            pixs = pixs[pixs != 0]
            trigger.true_npix = len(pixs)
            trigger.Lambda = trigger.compute_Lambda()
            trigger.snrs = [0, 0]
            trigger.fmin = trigger.yspan[0]
            trigger.fmax = trigger.yspan[1]
            trigger.ra = 0
            trigger.dec = 0
            trigger.snrfracs = [0, 0]
            trigger.ifos = [ifos[0], ifos[1]]
            trigger.coherent_ftmap = ""

            trigger_characs = trigger.to_tuple(2)
            all_triggers.append(trigger_characs)

    all_triggers = np.array(all_triggers, dtype=trigger_2det_type)
    return all_triggers
