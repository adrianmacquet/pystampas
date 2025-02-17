#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
This module contains the class to run the Viterbi algorithm on a time-frequency map
and convert the output into a list of clusters than can be used by PySTAMPAS.

Implementation by K. Pham and A. Macquet

References
----------
Original Viterbi algorithm:
    A. Viterbi, "Error bounds for convolutional codes and an asymptotically optimum decoding algorithm,"
    in IEEE Transactions on Information Theory, vol. 13, no. 2, pp. 260-269, April 1967,
    doi: 10.1109/TIT.1967.1054010.
    
Implementation of the Viterbi algorithm used in this module:
    Joe Bayley, Chris Messenger, and Graham Woan,
    Phys. Rev. D 100, 023006 – Published 17 July 2019

Use of the Viterbi algorithm to search for long-duration transient GW signals:
    Sharan Banagiri, Ling Sun, Michael W. Coughlin, and Andrew Melatos
    Phys. Rev. D 100, 024034 – Published 16 July 2019
"""

import numpy as np
import soapcw as soap
from loguru import logger

from pystampas.algorithms.burstegard import burstegard
from pystampas.cluster import Cluster
from pystampas.ftmap import FTmap


class Viterbi:
    def __init__(self, settings):
        """
        Create an instance of the Viterbi class from a parameters dictionary.

        Parameters
        ----------
        settings : dict
            Parameters dictionary.

        Returns
        -------
        None.

        """

        logger.info("Instanciate Viterbi clustering")

        # Parse settings
        transition_matrix_params = settings.get("TRANSITION_MATRIX", {})

        # METHOD can be "fixed", "hann" or "adaptative"
        self.transition_matrix_method = transition_matrix_params.get("METHOD", "hann")
        self.transition_matrix_N = transition_matrix_params.get("SIZE", 19)

        cluster_reconstruction_params = settings.get("CLUSTER_RECONSTRUCTION", {})

        self.reconstruction_method = cluster_reconstruction_params.get(
            "METHOD", "burstegard"
        )
        self.reconstruction_thr = cluster_reconstruction_params.get("THR", 0.1)
        self.save_loudest_only = settings.get("SAVE_LOUDEST_ONLY", True)

    def run(self, ftmap):
        """
        Run the Viterbi algorithm on a time-frequency map and extract the most
        likely clusters from that.

        Parameters
        ----------
        ftmap : FTmap
            Time-frequency map to process.

        Returns
        -------
        cluster : FTmap
            FTmap object containing the cluster extracted.

        """
        self.extract_vitmap(ftmap)
        clusters = self.section_clusters(ftmap)

        return clusters

    def extract_vitmap(self, ftmap):
        """
        Run the main Viterbi algorithm on a time-frequency map.

        Parameters
        ----------
        ftmap : FTmap
            Time-frequency map to process.

        Returns
        -------
        vitmap : 2d array
            2d array contaning the probability of each pixel of belonging to a track.

        """
        SNR_array = (
            ftmap.abs()
        ).value  # 2D numpy array corresponding to the autopower SNR ft-map

        if self.transition_matrix_method == "fixed":
            sim_tr = np.ones(self.transition_matrix_N)
            sim_tr = sim_tr / np.sum(sim_tr)
            sim_tr = np.log(sim_tr)
            print(sim_tr)

        elif self.transition_matrix_method == "hann":
            sim_tr = np.hanning(self.transition_matrix_N)
            sim_tr = sim_tr / np.sum(sim_tr)
            sim_tr = np.log(sim_tr)

        else:
            sim_tr = self.construct_tridiag(ftmap)
            sim_tr = sim_tr.diagonal()[::8]

        simp_track = soap.single_detector(sim_tr, SNR_array)

        self.vitmap = simp_track.vitmap
        self.vit_track = simp_track.vit_track

        return self.vitmap

    def calculate_penalty(self, diff, max_slope, penalty_factor):
        """
        Calculate penalty based on the slope difference.

        Args:
            diff (float): Difference in slope.
            max_slope (float): Maximum allowed slope.
            penalty_factor (float): Factor to scale the penalty.

        Returns:
            float: Calculated penalty.
        """
        penalty = 1 + (penalty_factor - 1) * (diff / max_slope)
        return penalty

    def construct_tridiag(self, ftmap, penalty_factor=2):
        """
        Construct a transition matrix with dynamic penalties based on slope.

        Args:
            nfreqs (int): Number of frequency bins.
            penalty_factor (float): Factor to scale the penalty.

        Returns:
            np.ndarray: Logarithm of the transition matrix.
        """
        nfreqs = ftmap.frequencies.value.size
        A = np.zeros((nfreqs, nfreqs))
        max_slope = nfreqs / 2  # Maximum allowed slope, adjust as needed

        for i in range(nfreqs):
            for j in range(nfreqs):
                if abs(i - j) <= 1:
                    A[i, j] = 1  # Neighboring transitions have no penalty
                else:
                    diff = abs(i - j)
                    penalty = self.calculate_penalty(diff, max_slope, penalty_factor)
                    A[i, j] = 1 / penalty

        A /= np.sum(A, axis=1)[:, np.newaxis]  # Normalize rows to sum to 1
        logA = np.log(A)
        return logA

    def section_clusters(self, ftmap):
        """
        Extract PySTAMPAS clusters from Viterbi output.

        Parameters
        ----------
        ftmap : FTmap
            Time-frequency map to process.

        Returns
        -------
        clusters_final: [FTmap]
            List of ftmaps containing extracted clusters.

        """

        vitmap = self.vitmap
        track = self.vit_track
        indexes = np.arange(ftmap.shape[0])
        zero_map = FTmap(
            np.zeros(ftmap.shape),
            times=ftmap.times,
            frequencies=ftmap.frequencies,
            dtype=complex,
        )
        zero_map[indexes, track] = vitmap[indexes, track]
        thr = self.reconstruction_thr * np.max(zero_map)
        mask = np.where(zero_map > thr, 1, 0)
        dotted_ftmap = FTmap(
            mask * ftmap, times=ftmap.times, frequencies=ftmap.frequencies
        )
        ftmap_arr = np.zeros(1, dtype=FTmap)
        ftmap_arr[0] = dotted_ftmap
        clusters = burstegard(ftmap_arr, 0.001, 20, 20, 40)

        if len(clusters) > 0:
            clusters_final = [cl.reconstruct_ftmap() for cl in clusters]
            clusters_final_light = [Cluster(ftmap=cl) for cl in clusters_final]

            if self.save_loudest_only == True:
                l = np.array([cl.compute_Lambda() for cl in clusters_final_light])
                i_max = np.argmax(l)
                clusters_final = [clusters_final[i_max]]
                logger.debug(
                    "Return loudest cluster which has Lambda="
                    + format(np.max(l), ".2f")
                )

        else:
            logger.debug("No cluster found by Viterbi.")
            clusters_final = []
        return clusters_final
