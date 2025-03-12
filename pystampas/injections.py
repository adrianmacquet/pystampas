#!/usr/bin/env python3
# -*- coding: utf-8 -*-
""""
This module contains all the code relative to injections: 
    - the class Injection,
    - dag and jobs management,
    - functions to inject into the data and analyze them,
    - utility functions to generate random parameters with correct distribution.
"""
import os
import socket
import sys
import time

import numpy as np
import yaml
from loguru import logger

from pystampas.detectors import Detector
from pystampas.ftmap import FTmap
from pystampas.params import read_inj_params, read_params, read_yaml
from pystampas.preproc import preproc_for_one_window
from pystampas.stage1 import stage1_for_one_window
from pystampas.stage2 import stage2_for_one_cluster
from pystampas.trigger import trigger_2det_type, trigger_3det_type
from pystampas.waveforms import generate_waveform_on_the_fly
from pystampas.windows import (compute_total_time,
                               generate_windows_from_segments, select_windows)


class Injection:
    """
    Represents an injection.

    Parameters
    ----------
    waveform : str
        Waveform name
    start : float
        GPS start time of the injection
    alpha : float
        amplitude factor
    ra : float
        right ascension [hr]
    dec : float
        declination [deg]
    iota : float
        inclination of the source [rad]
    psi : float
        polarization angle of the source [rad]
    realstart : float
        GPS time for which antenna factors and delay are computed

    Methods
    -------
    generate_time_series(str)
        Generate the strain time series that is seen in a detector
    save(str)
        Save the injection attributes into a yaml file.

    """

    def __init__(self, params):
        """
        To instanciate an Injection object, one needs to pass a dictionary
        containing the description of the injection, i.e the following fields:

        WVF: str, waveform name
        ALPHA: float, amplitude factor
        RA: right ascension of source (in hours)
        DEC: declination of source (in degrees)
        IOTA: inclination of source plane (in radians)
        PSI: orientation of source plane (in radians)

        Notes
        -----
        - The name must correspond to a waveform present in the pystampas/waveforms
        directory.
        - Time-series are rescaled by the square root of the amplitude factor
        """

        print("Instanciate Injection object from parameters dictionary.")

        self.waveform = params["WVF"]
        self.start = params["START"]
        self.alpha = params["ALPHA"]
        self.ra = params["RA"]
        self.dec = params["DEC"]
        self.iota = params["IOTA"]
        self.psi = params["PSI"]
        self.f_p = dict()
        self.f_x = dict()
        self.time_delay = dict()
        self.injected_hrss = dict()
        # realstart : if 'FIXED_T0' is set antenna pattern and delay are fixed to what they would
        # be for this specific time (useful for targeted searches).
        self.realstart = params.get("FIXED_T0", self.start)
        if self.realstart == "None":
            self.realstart = self.start
        self.snr = dict()
        self.snr_characteristic = dict()

        # Account for the fact that PySTAMPAS polarized filter uses the convention that the signal polarization is left-handed.
        # In practice most waveforms have right-handed polarization
        if self.waveform not in ["adiA", "adiB", "adiC", "adiD", "adiE"]:
            self.handedness = "right"
        else:
            self.handedness = "left"

    def generate_time_series(self, ifo, event_id=None):
        """Generate the strain time series injected in the detector data for a given injection.

        This function generates the strain time series h(t) injected in the data from a given
        waveform (h_p(), h_x(t)), for a given source location and polarization.

        Returns
        -------
        times : numpy array of floats
            Array of times index
        h_strain : numpy array of floats
            Strain time-series to inject

        Notes
        -----
        Also add time delay and mean antenna response to attributes.
        """

        inj_params = read_inj_params(self.waveform)
        fs = inj_params.get("FS", 4096)

        logger.info("Compute " + ifo + " response to " + self.waveform + "...\n")

        det = Detector(ifo)

        # Get injection data : h_p, h_x
        if inj_params["TYPE"] == "file":
            data_file = (
                os.environ.get("STAMPASDIR") + "/waveforms/" + inj_params["DATA"]
            )
            try:
                h = np.genfromtxt(data_file)
                if h.shape[1] == 3:  # Some wvf files have a time column
                    h = h[:, 1:3]
            except OSError:
                logger.error("Error : cannot read injection file " + data_file + ".")
                sys.exit(1)

        elif inj_params["TYPE"] == "onthefly":
            logger.debug("Generate waveform on the fly")
            h = generate_waveform_on_the_fly(inj_params)
        # Compute h_p and h_x in the equatorial basis

        logger.debug("Polarization :")
        logger.debug("Inclination (iota) = " + str(self.iota))
        logger.debug("Polarization angle (psi) = " + str(self.psi))

        c_psi = np.cos(2.0 * self.psi)
        s_psi = np.sin(2.0 * self.psi)

        if self.handedness == "right":
            logger.debug("Right-handed polarized waveform")
            true_iota = self.iota - np.pi
        else:
            true_iota = self.iota

        a_p = (1.0 + np.cos(true_iota) ** 2) / 2.0
        a_x = np.cos(true_iota)

        h_p = a_p * c_psi * h[:, 0] - a_x * s_psi * h[:, 1]
        h_x = a_p * s_psi * h[:, 0] + a_x * c_psi * h[:, 1]
        hrss_nominal = compute_hrss(h, fs)
        hrss_polar = compute_hrss(np.column_stack((h_p, h_x)), fs)
        logger.info(
            "Factor hrss due to inclination : "
            + format(hrss_polar / hrss_nominal, ".2f")
        )
        # Compute time delay and set time vector
        logger.debug("Localization : ")
        logger.debug("RA = " + format(self.ra, ".2f") + " Hrs.")
        logger.debug("DEC = " + format(self.dec, ".2f") + " deg.")
        if event_id == None:
            time_delay = det.compute_delay(self.realstart, self.ra, self.dec)
        else:
            time_delay = det.compute_delay(self.realstart[event_id], self.ra, self.dec)
        start = self.start + time_delay

        times = np.linspace(start, start + inj_params["DURATION"], len(h))
        logger.info("Time delay : " + str(time_delay) + " s.")

        # Compute antenna factors
        if self.start == self.realstart:
            f_p, f_x = det.compute_antenna_factor(times, self.ra, self.dec)

        else:
            if event_id != None:
                realstart = self.realstart[event_id]
            else:
                realstart = self.realstart
            logger.debug("Assume GPS time " + str(realstart) + "vfor the injection.")
            f_p, f_x = det.compute_antenna_factor(realstart, self.ra, self.dec)
            f_p = np.repeat(f_p, len(times))
            f_x = np.repeat(f_x, len(times))

        mean_antenna_factor = np.mean(np.sqrt(f_p**2 + f_x**2))
        logger.info(
            "Average sqrt(f_p^2 + f_x^2) : " + format(mean_antenna_factor, ".2f")
        )
        self.f_p[ifo] = f_p[0]
        self.f_x[ifo] = f_x[0]
        self.time_delay[ifo] = time_delay
        # Compute the strain amplitude expected in the detector
        logger.debug("Rescale amplitude by factor " + format(self.alpha, ".2e"))
        h_strain = np.sqrt(self.alpha) * (h_p * f_p + h_x * f_x)

        hrss = np.sqrt(np.sum(h_strain**2)) * 1 / fs
        logger.info("Injected hrss in " + ifo + " : " + format(hrss, ".2e"))
        self.injected_hrss[ifo] = hrss

        return times, h_strain

    def to_dict(self):
        """Return a dictionary containing injection parameters."""
        inj_infos = {
            "waveform": self.waveform,
            "alpha": float(self.alpha),
            "ra": float(self.ra),
            "dec": float(self.dec),
            "iota": float(self.iota),
            "psi": float(self.psi),
            "start": float(self.start),
            "realstart": float(self.realstart),
        }
        return inj_infos

    def save(self, filename):
        """Save a dictionary containing injection parameters into a yaml file."""
        inj_infos = self.to_dict()

        with open(filename, "w") as f:
            yaml.dump(inj_infos, f)

    @classmethod
    def load_dict(cls, filename):
        """Load a yaml file into a dictionary"""
        inj_params = read_yaml(filename)
        return inj_params


def generate_injection_times(windows, N_inj, duration):
    """Generates random starting times for injections.

    Parameters
    ----------
    windows : [Nx2] numpy array of floats
        Array containing windows start and end times.
    N_inj : int
        Number of injection times to generate
    duration : float
        Duration of the longest waveform to inject.

    Returns
    -------
    times : numpy array of floats
        Array containing injection times

    Notes
    -----
    Times are randomly generated with a uniform distribution.
    The 'duration' parameter is used to control that waveforms are injected within segments.
    """

    start = windows[0, 0]
    stop = windows[-1, 1]

    N = 0
    times = np.empty(0)

    while N < N_inj:
        t = np.random.random() * (stop - start) + start
        good_time = valid_time(t, windows, duration)
        if good_time == True:
            times = np.append(times, t)
            N = N + 1

    return times


def valid_time(t, windows, duration):
    """Check if a time is valid, i.e it falls within an analyzed segment of time."""
    start_ok = False
    stop_ok = False
    # Loop over segments
    for i, w in enumerate(windows):
        if t >= w[0] and t <= w[1]:
            start_ok = True
        if t + duration >= w[0] and t + duration <= w[1]:
            stop_ok = True
    if start_ok == True and stop_ok == True:
        return True

    return False


def generate_injection_parameters(p):
    """Generates a set of parameters for an injection (sky localization, polarization, amplitude...)

    Parameters
    ----------
    p : dict
        Dictionnary containing instructions to generate the parameters.

    Returns
    -------
    inj_params : dict
        Dictionnary containing injection parameters
    """

    # Right ascension : uniform between 0 and 24 hours
    if p["INJ"]["RA"] == "random":
        ra = np.random.random() * 24
    else:
        ra = p["INJ"]["RA"]

    # declination : cos(dec + pi/2) uniform in [-1, 1] (dec in [-90°, +90°])
    if p["INJ"]["DEC"] == "random":
        dec = (180 / np.pi) * (np.arccos(1 - 2 * np.random.random()) - np.pi / 2)
    else:
        dec = p["INJ"]["DEC"]

    # Source inclination : cos(iota) uniform in [-1,1] (iota in [0, pi])
    if p["INJ"]["IOTA"] == "random":
        iota = np.arccos(1 - 2 * np.random.random())
    else:
        iota = p["INJ"]["IOTA"]

    # Polarization angle : uniform in [0, 2 pi]
    if p["INJ"]["PSI"] == "random":
        psi = 2 * np.pi * np.random.random()  # rad
    else:
        psi = p["INJ"]["PSI"]

    inj_params = {
        "WVF": p["INJ"]["WVF"],
        "ALPHA": p["INJ"]["ALPHA"],
        "START": p["INJ"]["START"],
        "RA": ra,
        "DEC": dec,
        "IOTA": iota,
        "PSI": psi,
    }
    t0 = p["INJ"].get("FIXED_T0", None)
    if t0 != None:
        inj_params["FIXED_T0"] = t0

    return inj_params


def generate_injection_parameters_multiple(p):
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

    return ra, dec, iota, psi


## -- MAIN PROCESSING --#
def dag_inj(params_file="params/inj.yml", single_det=False, windows_file=None):
    """Set up Condor dag for injections campaign (INJ)


    Parameters
    ----------
    params_file : str, optional
        Path to parameters file to be used. The default is 'params/inj.yml'.
    single_det : bool, optional
        Run single detector analysis if true. Default is false.
    windows_file : str, optional
        Path to custom windows file to use. If None, the pipeline creates one
        from the list of segments. Default is None.
    Returns
    -------
    None.

    """
    logger.info("\nSet up INJ dag...\n")

    # Read parameters and waveform dictionnary
    p = read_params(params_file, analysis_type="inj")
    ifos = p["IFOS"]
    N_inj = p["INJ"]["N_INJ"]

    if p.get("DO_INJ", True) == False:
        logger.warning("DO_INJ is set to False: no injection will be performed.")

    max_duration = 300
    wvf_dic = read_yaml(p.get("WAVEFORM_LIST", "params/waveforms.yml"))

    # If Frequency Notching was selected, assert waveforms chosen will not be affected
    # if p.get('DO_FREQUENCY_NOTCH', False) == True:
    #     print('\n')
    #     notched_freq = np.loadtxt(p['FREQUENCY_NOTCH_FILE']).tolist()
    #     notched_freq_w_margin = []
    #     for val in notched_freq:
    #         notched_freq_w_margin.append(val-1)
    #         notched_freq_w_margin.append(val)
    #         notched_freq_w_margin.append(val+1)

    #     for wvf in list(wvf_dic.keys()):
    #         wvf_params = read_inj_params(wvf)
    #         Fmin = wvf_params['FMIN']
    #         Fmax = wvf_params['FMAX']
    #         Fmean = (Fmin + Fmax) / 2
    #         Fdelta = abs(Fmin - Fmax)
    #         if (Fdelta <= 10) and (Fmean in notched_freq_w_margin):
    #             print('WARNING: Waveform <' + wvf + "> might be affected by the frequency notch.")
    #         while True:
    #             try:
    #                 assert choice in ['yes', 'no']
    #                 break
    #             except AssertionError:
    #                 choice = input("Invalid entry, please type 'yes' to delete, or 'no' to continue with the injection : ")
    #         if choice == 'yes':
    #             remove_wvf.append(wvf)
    # if len(remove_wvf) > 0:
    #     print('Waveforms [', *remove_wvf, '] will not be injected in this run.')
    #     for wvf in remove_wvf:
    #         wvf_dic.pop(wvf, None)
    #     # Save the new waveforms as yaml for later use
    #     old_path = p.get('WAVEFORM_LIST', 'params/waveforms.yml')
    #     new_path = old_path.replace('.yml', '_old.yml')
    #     os.rename(old_path, new_path)
    #     with open(old_path, 'w') as f:
    #         yaml.dump(wvf_dic, f, sort_keys=False)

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
    except (PermissionError, FileNotFoundError, OSError):
        logger.warning(
            "Cannot access /scratch directory. Logs will be written in the current directory."
        )
        os.makedirs("logs/inj", exist_ok=True)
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

    # Generate injection parameters and save them in a file
    if p["INJ"].get("READ_PARAMS_FROM_FILE", False) == False:
        logger.info("Generate injection times and parameters")
        times = generate_injection_times(wins, N_inj, max_duration)
        ra, dec, iota, psi = generate_injection_parameters_multiple(p)

        all_params = np.column_stack((times, ra, dec, iota, psi))
        filename = dag_dir + "/injection_parameters.txt"
        np.savetxt(filename, all_params)
        logger.info("Saved injections parameters in " + filename + ".")
    # Create and write the dag file
    # 1 JOB = 1 Waveform, 1 Alpha factor and JOB_SIZE injections to perform
    job_size = 1
    if "JOB_SIZE" in p:
        job_size = p["JOB_SIZE"]
    if "JOB_SIZE_INJ" in p:
        job_size = p["JOB_SIZE_INJ"]
    job_cmd = "--job_inj"
    if single_det == True:
        job_cmd = "--job_inj_single_det"
    jobId = 1
    dag_file = dag_dir + "/" + p.get("DAG_FILE_INJ", "pystampas_inj.dag")
    job_cmd = "--job_inj"
    if single_det == True:
        job_cmd = "--job_inj_single_det"
    with open(dag_file, "w") as f:
        for wvf in waveforms:
            # Amplitude factors can be specified as a list or with lower and upper values and number
            if type(wvf_dic[wvf]) == list:
                alphas = wvf_dic[wvf]
                alphas = np.array(alphas).astype(float)

            elif type(wvf_dic[wvf]) == dict:
                low = float(wvf_dic[wvf]["LOW"])
                alpha_low = np.log10(low)
                high = float(wvf_dic[wvf]["HIGH"])
                alpha_up = np.log10(high)
                n_alphas = int(wvf_dic[wvf]["N"])
                alphas = 10 ** np.linspace(alpha_low, alpha_up, n_alphas)

            p_wvf = read_inj_params(wvf)
            if p_wvf["TYPE"] == "file":
                wvf_file = p_wvf["DATA"]
            elif p_wvf["TYPE"] == "onthefly":
                wvf_file = "onthefly"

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
                    f.write('CMD="' + job_cmd + '" ')
                    f.write('WVF="' + wvf + '" ')
                    f.write('WVF_FILE="' + wvf_file + '" ')
                    f.write('ALPHA="' + str(alpha) + '" ')
                    f.write('ISTART="' + str(istart) + '" ')
                    f.write('JOB_ID="' + str(jobId) + '" ')
                    f.write('PARAMS_FILE="' + str(params_file) + '" ')
                    f.write('STAMPASDIR="' + str(os.environ["STAMPASDIR"]) + '" ')
                    f.write('PROJECT_DIR="' + str(os.environ["PWD"]) + '" ')
                    f.write('USER="' + str(os.environ["USER"]) + '" ')
                    f.write('scratchPath="' + scratchPath + '" ')

                    f.write("\n \n")

                    jobId = jobId + 1
                    istart = istart + job_size

    logger.success(
        "Dag file created : " + dag_file + " contains " + str(jobId - 1) + " jobs.\n"
    )
    logger.info("To run the dag : condor_submit_dag " + dag_file + ".\n")


def job_inj(wvf, alpha, istart, params_file):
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
    logger.debug("Hostname: " + os.uname()[1] + "\n")
    logger.debug("Hostname2: " + socket.getfqdn() + "\n")

    t0 = time.time()
    logger.info(
        "Starting INJ job for waveform " + wvf + " and alpha = " + str(alpha) + "..."
    )

    # Read parameter files
    p = read_params(params_file, analysis_type="inj")

    p["SAVE_FTMAPS"] = False
    p["SAVE_FTMAPS_PNG"] = False
    p["DO_MINILAGS"] = False

    p_inj = read_inj_params(wvf)
    inj_params_file = p.get("DAG_DIR", "dag/INJ") + "/injection_parameters.txt"
    ifos = p["IFOS"]
    try:
        inj_params = np.loadtxt(inj_params_file, ndmin=2)
        times = inj_params[:, 0]
        ra = inj_params[:, 1]
        dec = inj_params[:, 2]
        iota = inj_params[:, 3]
        psi = inj_params[:, 4]

    except OSError as error:
        logger.error(
            "Error : impossible to read injection parameters file "
            + inj_params_file
            + "."
        )
        print(error)
        sys.exit(1)

    win_file = p["WINDOWS_FILE"]
    try:
        wins = np.loadtxt(win_file)
    except OSError as error:
        logger.error("Error : impossible to read windows file " + win_file + ".")
        print(error)
        sys.exit(1)

    p["INJ"]["WVF"] = wvf
    p["INJ"]["ALPHA"] = alpha

    n_ifos = len(ifos)
    if n_ifos == 2:
        trigger_dtype = trigger_2det_type
    elif n_ifos == 3:
        trigger_dtype = trigger_3det_type

    # Restrict frequency band to the boundaries of the injection to save time
    # if p.get('RESTRICT_BAND', False) == True:
    #     fmin = p_inj['FMIN'] - 30
    #     fmax = p_inj['FMAX'] + 30

    #     fmin = (fmin // 100) * 100# + 100
    #     fmax = (fmax //100) * 100 + 100
    #     p['FMIN'] = max(fmin, p['FMIN'])
    #     p['FMAX'] = min(fmax, p['FMAX'])
    #     print(p["FMIN"], p['FMAX'])

    # -- MAIN LOOP OVER INJECTIONS -- #
    # One iteration = one injection
    job_size = 1
    if "JOB_SIZE" in p:
        job_size = p["JOB_SIZE"]
    if "JOB_SIZE_INJ" in p:
        job_size = p["JOB_SIZE_INJ"]

    for i_inj in range(istart, min(istart + job_size, p["INJ"]["N_INJ"])):
        logger.info("Perform injection number " + str(i_inj) + " ...\n")
        all_triggers = np.empty(0, dtype=trigger_dtype)

        start = times[i_inj]
        p["INJ"]["START"] = start
        logger.debug("Start time: " + str(start))

        # Set injection parameters
        inj_params = {
            "WVF": p["INJ"]["WVF"],
            "ALPHA": p["INJ"]["ALPHA"],
            "START": p["INJ"]["START"],
            "RA": ra[i_inj],
            "DEC": dec[i_inj],
            "IOTA": iota[i_inj],
            "PSI": psi[i_inj],
        }

        if p["INJ"].get("FIXED_T0", "None") != "None":
            inj_params["FIXED_T0"] = p["INJ"]["FIXED_T0"]

        # Instanciate Injection object
        inj = Injection(inj_params)
        # Select window(s) that overlap the injection (between 2 and 3)
        i_good_wins = select_windows(wins, start, start + p_inj["DURATION"])[0]
        logger.debug("Indexes of windows that overlap the injection: ")
        print(i_good_wins)

        # Perform analysis on these windows only
        for i in i_good_wins:
            triggers = inject_in_one_window(ifos, wins, i, p, inj)
            # Numpy structred array containing triggers characteristics

            all_triggers = np.append(all_triggers, triggers)
        # Save triggers and injection parameters
        alpha = p["INJ"]["ALPHA"]
        output_dir = (
            p.get("INJ_DIR", "inj") + "/" + p["INJ"]["WVF"] + "/" + format(alpha, ".2e")
        )
        os.makedirs(output_dir, exist_ok=True)
        fname_trig = output_dir + "/triggers_" + str(i_inj)
        np.save(fname_trig, all_triggers)
        logger.info(str(len(all_triggers)) + " saved in " + fname_trig + ".")

        fname_snr = output_dir + "/snr_" + str(i_inj) + ".txt"
        with open(fname_snr, "w") as f:
            for ifo in ifos:
                f.write(ifo + "\t" + format(inj.snr[ifo], ".2f") + "\n")

        if len(all_triggers) > 0:
            max_stat = np.max(all_triggers[p["DETECTION_STATISTIC"]])
            logger.success(
                "Done injection number "
                + str(i_inj)
                + ". Triggers saved in "
                + fname_trig
                + ".\n Loudest trigger has statistic "
                + p["DETECTION_STATISTIC"]
                + "="
                + format(max_stat, ".2f")
            )
        else:
            logger.success(
                "Done injection number " + str(i_inj) + ". No trigger found."
            )

    t1 = time.time()
    logger.success("Job done in " + format((t1 - t0) / 60, ".0f") + " min.")


def inject_in_one_window(ifos, windows_list, window_index, p, inj):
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
    n_ifos = len(ifos)

    start = windows_list[window_index, 0]
    stop = windows_list[window_index, 1]

    if n_ifos == 2:
        trigger_dtype = trigger_2det_type
    elif n_ifos == 3:
        trigger_dtype = trigger_3det_type

    all_triggers = []
    # Build ft-maps and extract clusters
    ftmaps = np.zeros(n_ifos, dtype=FTmap)
    all_clusters = []

    # Manage windows
    # STAGE 1 - Injection and clustering in each detector
    for i in range(n_ifos):
        logger.info("Run stage 1 for ifo " + ifos[i] + " (index " + str(i) + ")")

        if p.get("DO_OFFSET", True) == False:
            j = window_index
        else:
            j = (window_index + i) % len(windows_list)
            logger.debug(
                "Offset: will take data from window "
                + str(j)
                + " instead of \
window "
                + str(window_index)
            )

        start_offset = windows_list[j, 0]
        offset = start_offset - start
        ifo_ftmaps = preproc_for_one_window(ifos[i], start, stop, p, inj, offset)

        # Apply frequency notch
        if p.get("DO_FREQUENCY_NOTCH", False) == True:
            for j, ft_map in enumerate(ifo_ftmaps):
                freqnotch_file = p["FREQUENCY_NOTCH_FILE"]
                suspicious_freqs = np.loadtxt(freqnotch_file)
                if len(suspicious_freqs) > 0:
                    ft_map.notch_frequencies(suspicious_freqs)

        clusters = stage1_for_one_window(ifo_ftmaps, ifos[i], start, stop, p)

        all_clusters.append(clusters)
        ftmaps[i] = FTmap.concatenate(ifo_ftmaps)
    # print(all_clusters)
    # print(all_clusters.shape)
    # STAGE 2 - cross-correlation between detectors
    for i in range(n_ifos):
        ifo_ref = ifos[i]
        other_ifos = ifos[:i] + ifos[i + 1 :]
        other_ifos.insert(0, ifo_ref)
        if len(all_clusters[i]) == 0:
            continue
        for cluster in all_clusters[i]:
            new_ftmaps = np.zeros(n_ifos - 1, dtype=FTmap)

            for j in range(1, n_ifos):
                ifo_index = ifos.index(other_ifos[j])
                new_ftmaps[j - 1] = ftmaps[ifo_index].copy()
                new_ftmaps[j - 1] = new_ftmaps[j - 1].crop_frequencies(
                    cluster.fmin, cluster.fmax + cluster.df
                )
                new_ftmaps[j - 1] = new_ftmaps[j - 1].crop(
                    cluster.t_start, cluster.t_end + cluster.dt
                )

            # Call main function
            triggers = stage2_for_one_cluster(cluster, new_ftmaps, other_ifos, p)

            for trigger in triggers:
                trigger_characs = trigger.to_tuple(n_ifos)
                all_triggers.append(trigger_characs)

            # Free memory
            triggers = None
            del triggers

            new_ftmaps = None
            del new_ftmaps

    ftmaps = None
    del ftmaps

    all_triggers = np.array(all_triggers, dtype=trigger_dtype)
    logger.success(
        "Done processing this window. "
        + str(len(all_triggers))
        + " triggers extracted.\n"
    )

    return all_triggers


def compute_hrss(h, fs):
    """Compute the hrss of a signal.

    Parameters
    ----------
    h : [float]
        Array containing hp and hx time series
    fs : float
        sample rate [Hz]

    Returns
    -------
    hrss : float
        hrss of the signal [Hz^(1/2)]
    """

    hp = h[:, 0]
    hx = h[:, 1]

    hh = hp**2 + hx**2
    hrss = np.sqrt(np.sum(hh) * 1 / fs)

    return hrss


## Single-detector injections workflow


def job_inj_single_det(wvf, alpha, istart, params_file):
    """Function called by INJ HTCondor jobs for single detector search.

    One job performs a given number of injections for a given waveform and amplitude factor.

    Parameters
    ----------
    wvf : str
        Name of the waveform.
    alpha : float
        Amplitude factor.
    istart : int
        Index of the first window to process.
    -----
    """
    logger.debug("Hostname: " + os.uname()[1] + "\n")
    logger.debug("Hostname2: " + socket.getfqdn() + "\n")
    logger.info(
        "Starting INJ job for waveform " + wvf + " and alpha = " + str(alpha) + "..."
    )

    # Read parameter files
    p = read_params(params_file, analysis_type="inj")

    p["SAVE_FTMAPS"] = False
    p["SAVE_FTMAPS_PNG"] = False
    p["DO_MINILAGS"] = False

    p_inj = read_inj_params(wvf)
    inj_params_file = p.get("DAG_DIR", "dag/INJ") + "/injection_parameters.txt"

    ifo = p["IFOS"][0]  # Should contain only one ifo
    assert type(ifo) is str

    try:
        inj_params = np.loadtxt(inj_params_file, ndmin=2)
        times = inj_params[:, 0]
        ra = inj_params[:, 1]
        dec = inj_params[:, 2]
        iota = inj_params[:, 3]
        psi = inj_params[:, 4]

    except OSError as error:
        logger.error(
            "Error : impossible to read injection parameters file "
            + inj_params_file
            + "."
        )
        print(error)
        sys.exit(1)

    win_file = p["WINDOWS_FILE"]
    try:
        wins = np.loadtxt(win_file)
    except OSError as error:
        logger.error("Error : impossible to read windows file " + win_file + ".")
        print(error)
        sys.exit(1)

    p["INJ"]["WVF"] = wvf
    p["INJ"]["ALPHA"] = alpha

    # -- MAIN LOOP OVER INJECTIONS -- #
    # One iteration = one injection
    job_size = 1
    if "JOB_SIZE" in p:
        job_size = p["JOB_SIZE"]
    if "JOB_SIZE_INJ" in p:
        job_size = p["JOB_SIZE_INJ"]

    for i_inj in range(istart, min(istart + job_size, p["INJ"]["N_INJ"])):
        logger.info("Perform injection number " + str(i_inj) + " ...\n")
        all_clusters = []

        start = times[i_inj]
        p["INJ"]["START"] = start
        logger.debug("Start time: " + str(start))

        # Set injection parameters
        inj_params = {
            "WVF": p["INJ"]["WVF"],
            "ALPHA": p["INJ"]["ALPHA"],
            "START": p["INJ"]["START"],
            "RA": ra[i_inj],
            "DEC": dec[i_inj],
            "IOTA": iota[i_inj],
            "PSI": psi[i_inj],
        }

        if p["INJ"].get("FIXED_T0", "None") != "None":
            inj_params["FIXED_T0"] = p["INJ"]["FIXED_T0"]

        # Instanciate Injection object
        inj = Injection(inj_params)
        # Select window(s) that overlap the injection (between 2 and 3)
        i_good_wins = select_windows(wins, start, start + p_inj["DURATION"])[0]

        # Perform analysis on these windows only
        for i in i_good_wins:
            clusters = inject_in_one_window_and_one_det(ifo, wins, i, p, inj)
            # Array of FTmaps representing clusters extracted
            all_clusters.extend(clusters)

        # Save clusters for this injectoin
        alpha = p["INJ"]["ALPHA"]
        output_dir = (
            p.get("INJ_DIR", "inj")
            + "/"
            + p["INJ"]["WVF"]
            + "/"
            + format(alpha, ".2e")
            + "/"
            + "inj_"
            + str(i_inj)
        )
        os.makedirs(output_dir, exist_ok=True)

        for j, cl in enumerate(all_clusters):
            fname = output_dir + "/cluster_" + str(j) + ".h5"
            if not os.path.exists(fname):
                cl.save(fname)
        logger.info(str(len(clusters)) + " saved.")

        logger.debug("Save clusters in " + output_dir)

        fname_snr = output_dir + "/snr_" + str(i_inj) + ".txt"
        with open(fname_snr, "w") as f:
            f.write(ifo + "\t" + format(inj.snr_characteristic[ifo], ".2f") + "\n")

        logger.success("Injection number " + str(i_inj) + " done.")

    logger.success("Job done.")


def inject_in_one_window_and_one_det(ifo, windows_list, window_index, p, inj):
    """Perform an injection in a single window and try to recover it.

    Parameters
    ----------
    ifo : str
        Detector name.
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
    all_clusters: [FTmap]
        Array of FTmap objects containing all the clusters extracted in this window.
    """

    start = windows_list[window_index, 0]
    stop = windows_list[window_index, 1]

    # Manage windows
    # STAGE 1 - Injection and clustering in each detector

    logger.info("Running stage 1 for ifo " + ifo + "...")

    ftmaps = preproc_for_one_window(ifo, start, stop, p, inj)
    clusters = stage1_for_one_window(ftmaps, ifo, start, stop, p)

    logger.success(
        "Done processing this window. " + str(len(clusters)) + " clusters extracted.\n"
    )

    return clusters
