#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Dec  3 10:06:15 2024

@author: maquet
"""

import argparse

import numpy as np
from loguru import logger

from pystampas.detectors import Detector
from pystampas.ftmap import FTmap
from pystampas.params import read_yaml
from pystampas.preproc import preproc_for_one_window
from pystampas.stage1 import stage1_for_one_window
from pystampas.stage2 import stage2_for_one_cluster
from pystampas.trigger import trigger_2det_type
from pystampas.waveforms import generate_waveform_on_the_fly


def parse_input():
    """Parse user arguments.

    Returns
    -------
    args : argparse.Namespace
        Object that contains arguments.
    """
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "waveform_type",
        type=str,
        help="Type of waveform to inject",
    )

    parser.add_argument("i_start", type=int, help="Index of first injection to process")

    parser.add_argument("i_end", type=int, help="Index of last injection to process")

    parser.add_argument(
        "params_file",
        type=str,
        help="Path to main parameters file",
    )
    parser.add_argument(
        "inj_params_file",
        type=str,
        help="Path to injection parameters file",
    )

    args = parser.parse_args()

    return args


class XGBInjection:
    """
    Represents an injection used to generate XGB training dataset.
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

        self.waveform_family = params["WAVEFORM_FAMILY"]
        self.waveform_params = params["WAVEFORM_PARAMS"]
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
        self.sample_rate = params.get("FS", 4096)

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

        fs = self.sample_rate

        det = Detector(ifo)

        inj_params = {
            "FAMILY": self.waveform_family,
            "FS": fs,
            "FMAX": 2000,
            "PARAMETERS": self.waveform_params,
        }

        h = generate_waveform_on_the_fly(inj_params)
        # Compute h_p and h_x in the equatorial basis

        logger.debug("Polarization :")
        logger.debug("Inclination (iota) = " + str(self.iota))
        logger.debug("Polarization angle (psi) = " + str(self.psi))

        c_psi = np.cos(2.0 * self.psi)
        s_psi = np.sin(2.0 * self.psi)
        a_p = (1.0 + np.cos(self.iota) ** 2) / 2.0
        a_x = np.cos(self.iota)

        h_p = a_p * c_psi * h[:, 0] - a_x * s_psi * h[:, 1]
        h_x = a_p * s_psi * h[:, 0] + a_x * c_psi * h[:, 1]

        # Compute time delay and set time vector
        logger.debug("Localization : ")
        logger.debug("RA = " + format(self.ra, ".2f") + " Hrs.")
        logger.debug("DEC = " + format(self.dec, ".2f") + " deg.")
        if event_id == None:
            time_delay = det.compute_delay(self.realstart, self.ra, self.dec)
        else:
            time_delay = det.compute_delay(self.realstart[event_id], self.ra, self.dec)
        start = self.start + time_delay

        duration = len(h) / fs
        times = np.linspace(start, start + duration, len(h))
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

    def inject_in_one_window(self, ifos, t_start, t_end, p):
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

        trigger_dtype = trigger_2det_type

        all_triggers = []
        # Build ft-maps and extract clusters
        ftmaps = np.zeros(n_ifos, dtype=FTmap)
        all_clusters = []

        # STAGE 1 - Injection and clustering in each detector
        for i in range(n_ifos):
            ifo_ftmaps = preproc_for_one_window(ifos[i], t_start, t_end, p, inj)
            clusters = stage1_for_one_window(ifo_ftmaps, ifos[i], t_start, t_end, p)

            all_clusters.append(clusters)
            ftmaps[i] = FTmap.concatenate(ifo_ftmaps)

        # STAGE 2 - cross-correlation between detectors
        for i in range(n_ifos):
            ifo_ref = ifos[i]
            other_ifos = ifos[:i] + ifos[i + 1 :]
            other_ifos.insert(0, ifo_ref)

            if len(all_clusters[i]) == 0:
                continue
            for cluster in all_clusters[i]:
                new_ftmaps = np.zeros(n_ifos, dtype=FTmap)
                new_ftmaps[0] = cluster

                for j in range(1, n_ifos):
                    ifo_index = ifos.index(other_ifos[j])
                    new_ftmaps[j] = ftmaps[ifo_index].copy()
                    new_ftmaps[j] = new_ftmaps[j].crop_frequencies(
                        new_ftmaps[0].yspan[0], new_ftmaps[0].yspan[1]
                    )
                    new_ftmaps[j] = new_ftmaps[j].crop(
                        new_ftmaps[0].xspan[0], new_ftmaps[0].xspan[1]
                    )

                # Call main function
                triggers = stage2_for_one_cluster(new_ftmaps, other_ifos, p)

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

        return all_triggers


args = parse_input()

params = read_yaml(args.params_file)

# WNB: T0 (window) ALPHA RA DEC IOTA PSI FMIN FMAX TAU SIGMA
# SG: T0 (window) ALPHA RA DEC IOTA PSI F0 TAU h0
inj_params = np.loadtxt(args.inj_params_file)

# Output
all_triggers = np.empty(0, dtype=trigger_2det_type)

for i in range(args.i_start, args.i_end):
    logger.info("Process injection #" + str(i))
    # Set injection parameters

    if args.waveform_type == "white noise burst":
        waveform_params = {
            "fmin": inj_params[i, 6],
            "fmax": inj_params[i, 7],
            "tau": inj_params[i, 8],
            "sigma": inj_params[i, 9],
        }
        fmin = max(waveform_params["fmin"] - 50, 20)
        fmax = min(waveform_params["fmax"] + 50, 2000)

    elif args.waveform_type == "sine_Gaussian":
        waveform_params = {
            "f0": inj_params[i, 6],
            "tau": inj_params[i, 7],
            "h0": inj_params[i, 8],
        }
        # Redefine fmin and fmax to save time (analyze only data around the injection)
        fmin = max(waveform_params["f0"] - 50, 20)
        fmax = min(waveform_params["f0"] + 50, 2000)

    inj_params_dict = {
        "WAVEFORM_FAMILY": args.waveform_type,
        "START": inj_params[i, 0] + 10,
        "ALPHA": inj_params[i, 1],
        "RA": inj_params[i, 2],
        "DEC": inj_params[i, 3],
        "IOTA": inj_params[i, 4],
        "PSI": inj_params[i, 5],
        "WAVEFORM_PARAMS": waveform_params,
    }

    inj = XGBInjection(inj_params_dict)

    t_start = inj_params[i, 0]
    t_end = t_start + params["MAP_DUR"]

    # Redefine fmin and fmax to save time (analyze only data around the injection)
    fmin = max(waveform_params["f0"] - 50, 20)
    fmax = min(waveform_params["f0"] + 50, 2000)

    #params["FMIN"] = fmin
    #params["FMAX"] = fmax

    triggers = inj.inject_in_one_window(params["IFOS"], t_start, t_end, params)
    all_triggers = np.append(all_triggers, triggers)


output_dir = params.get("INJ_DIR", "inj")
filename = (
    output_dir
    + "/triggers_"
    + args.waveform_type
    + "_"
    + str(args.i_start)
    + "_"
    + str(args.i_end)
)
np.save(filename, all_triggers)
logger.success("Job done. Triggers saved in " + filename + ".")
