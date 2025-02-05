#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Cluster class representing output of stage 1.
"""

import sys

import numpy as np
from loguru import logger

from pystampas.filters import (compute_polarized_filter_by_pixel,
                               compute_unpolarized_filter_by_pixel)
from pystampas.ftmap import FTmap


class Cluster:
    """
    Represent a cluster of pixels in a ft-map (in practice, a given subset of pixels)

    Parameters
    ----------
    values : [complex]
        Value of each pixel.
    times : [float]
        Time of each pixel [GPS].
    freqs : [float]
        Frequency of each pixel [Hz].
    dt : float
        Time resolution of the pixels
    df : float
        Frequency resolution of the pixels.
    t_start : float
        Start time of the cluster [GPS].
    t_end : float
        End time of the cluster [GPS].
    fmin : float
        Minimal frequency of the cluster [Hz].
    fmax : float
        Maximal frequency of the cluster [Hz].
    """

    def __init__(
        self, ftmap=None, values=None, times=None, freqs=None, dt=None, df=None
    ):
        """
        Instanciate a Cluster object with either a list of pixels or a (sparse) FTmap.
        In the case where an FTmap is given, all non-zero pixels in it will be considered to be part of the Cluster.

        Parameters
        ----------
        ftmap : FTmap, optional
            FTmap from which to build the cluster. The default is None.

        Returns
        -------
        None.

        """
        if ftmap is not None:
            self.build_from_ftmap(ftmap)

        else:
            self.values = values
            self.times = times
            self.freqs = freqs
            self.dt = dt
            self.df = df

        self.t_start = np.min(self.times)
        self.t_end = np.max(self.times)
        self.fmin = np.min(self.freqs)
        self.fmax = np.max(self.freqs)

    def compute_Lambda(self):
        """
        Compute ranking statistic Lambda defined as the sum of the pixels' SNR divided by the square root of the number of pixels.

        Returns
        -------
        Lambda : float
            Lambda statistic.

        """
        
        Lambda = np.sum(np.abs(self.values)**2) / np.sqrt(len(self.values))
        return Lambda

    def build_from_ftmap(self, ftmap):
        """
        Build a Cluster from a sparse FTmap.

        Parameters
        ----------
        ftmap : FTmap, optional
            FTmap from which to build the cluster. The default is None.

        Returns
        -------
        None.

        """
        x_index = np.arange(ftmap.shape[0])
        y_index = np.arange(ftmap.shape[1])
        pixels = ftmap.value.flatten()
        mask = pixels != 0
        new_x_index = np.repeat(x_index, ftmap.shape[1])
        new_y_index = np.tile(y_index, ftmap.shape[0])

        self.values = pixels[mask]
        time_index = new_x_index[mask]
        frequency_index = new_y_index[mask]
        self.times = ftmap.times.value[time_index]
        self.freqs = ftmap.frequencies.value[frequency_index]

        self.dt = ftmap.dt.value
        self.df = ftmap.df.value

    def save(self, filename):
        """
        Save a Cluster in npz format.

        Parameters
        ----------
        filename : str
            Path to output file.

        Returns
        -------
        None.

        """
        try:
            np.savez(
                filename,
                values=self.values,
                times=self.times,
                freqs=self.freqs,
                dt=self.dt,
                df=self.df,
            )
        except Exception as e:
            print(e)

    def compute_snrfrac(self, time_bin=1):
        """
        Compute the statistic SNRfrac that is the maximal fraction of
        power contained in a single time bin. Useful to identify glitches.

        Returns
        -------
        snrfrac : float
            SNRfrac.
        """

        total_power = np.sum(np.abs(self.values))
        u, inv = np.unique(self.times, return_inverse=True)
        sums = np.zeros(len(u))
        np.add.at(sums, inv, np.abs(self.values))

        n_bins = int(time_bin / self.dt)

        frac = sums / total_power
        frac_ordered = np.sort(frac)
        snr_frac = np.sum(frac_ordered[-n_bins:])

        return snr_frac

    def reconstruct_ftmap(self):
        """
        Builds a ft-map back from the Cluster's pixels.

        Returns
        -------
        ft_map : FTmap
            ft-map of the cluster
        """

        t_start = np.min(self.times)
        t_end = np.max(self.times)
        fmin = np.min(self.freqs)
        fmax = np.max(self.freqs)

        n_t = int((t_end - t_start) / self.dt) + 1
        n_f = int((fmax - fmin) / self.df) + 1

        data = np.zeros((n_t, n_f), dtype=self.values.dtype)
        ftmap = FTmap(data, t0=t_start, dt=self.dt, f0=fmin, df=self.df)
        values = self.values

        for i in range(len(values)):
            time_index = int((self.times[i] - t_start) / self.dt)
            freq_index = int((self.freqs[i] - fmin) / self.df)

            ftmap[time_index, freq_index] = values[i]
        return ftmap

    def cross_correlate(
        self, cluster2, ifo1, ifo2, filter_function=None, filter_params=None
    ):
        """Compute cross-correlation between this Cluster and another one.
        A filter function can be passed to account for the detectors' response
        and time delay.

        Parameters
        ----------
        cluster2 : Cluster
            Second cluster to cross-correlate.
        ifo1 : str
            Detector corresponding to this FTmap.
        ifo2 : str
            Detector corresponding to 'ftmap2'.
        filter_function : str, optional
            Type of filter function to use ['polarized'/'unpolarized'].
        filter_params : Dict, optional
            Dictionary containing parameters of the filter function.

        Returns
        -------
        snr : Cluster
            Cluster object containing the real part of the cross-correlated pixels.
        """
        times = self.times
        frequencies = self.freqs

        # Check that the 2 Clusters are compatible
        if len(self.values) != len(cluster2.values):
            logger.error(
                "Error: try to cross-correlate two clusters with a different number of pixels"
            )
            sys.exit(1)

        # Time and frequency array comparison only generate a warning because one can imagine situation where an user would like to do that
        # (time shift for example)
        if np.any(self.freqs != cluster2.freqs):
            logger.warning(
                "Warning: try to cross-correlate two clusters which have different frequencies"
            )

        if np.any(self.times != cluster2.times):
            logger.warning(
                "Warning: try to cross-correlate two clusters which have different times"
            )

        if "T0" in filter_params:
            t0 = filter_params["T0"]
        else:
            t0 = None

        if filter_function == "unpolarized":
            ra = filter_params["RA"]
            dec = filter_params["DEC"]

            Q = compute_unpolarized_filter_by_pixel(
                times, frequencies, ra, dec, ifo1, ifo2, fixed_t0=t0
            )

        elif filter_function == "polarized":
            ra = filter_params["RA"]
            dec = filter_params["DEC"]
            iota = filter_params["IOTA"]
            psi = filter_params["PSI"]
            t0 = filter_params.get("T0", None)
            Q = compute_polarized_filter_by_pixel(
                times, frequencies, ra, dec, iota, psi, ifo1, ifo2, fixed_t0=t0
            )

        else:
            Q = 1
        snr_values = np.real(Q * np.conj(self.values) * cluster2.values)

        trigger = Cluster(
            values=snr_values,
            times=self.times,
            freqs=self.freqs,
            dt=self.dt,
            df=self.df,
        )
        return trigger

    @classmethod
    def load(cls, filename):
        """Load a Cluster from an npz file."""

        try:
            obj = np.load(filename)
        except Exception as e:
            print(e)
            return
        cluster = Cluster(
            values=obj["values"],
            times=obj["times"],
            freqs=obj["freqs"],
            dt=obj["dt"],
            df=obj["df"],
        )

        return cluster

    @classmethod
    def build_from_other_cluster(cls, ftmap, cluster_model, offset=0):
        """
        Build a Cluster from a given FTmap in the shape of another Cluster.
        A mask in the shape of cluster_model is applied to the ftmap.

        Parameters
        ----------
        ftmap : FTmap
            FTmap from which to build the cluster.
        cluster_model : Cluster
            Cluster shape from which to build the cluster.
        offset : float, optional
            Offset to apply [s]. The default is 0.

        Returns
        -------
        cluster : TYPE
            DESCRIPTION.

        """
        # Check compatibility between model cluster and ftmap
        if ftmap.dt.value != cluster_model.dt:
            logger.error("Error: different time resolutions")
            logger.debug("FTmap dt: " + str(ftmap.dt.value) + " s")
            logger.debug("Cluster dt: " + str(cluster_model.dt) + " s")
            sys.exit(1)

        if ftmap.df.value != cluster_model.df:
            logger.error("Error: different frequency resolutions")
            logger.debug("FTmap df: " + str(ftmap.df.value) + " Hz")
            logger.debug("Cluster df: " + str(cluster_model.df) + " Hz")
            sys.exit(1)

        new_time_index = (
            (cluster_model.times - ftmap.t0.value - offset) / cluster_model.dt
        ).astype(int)
        new_freq_index = (
            (cluster_model.freqs - ftmap.f0.value) / cluster_model.df
        ).astype(int)
        new_values = ftmap[new_time_index, new_freq_index].value
        new_times = ftmap.times.value[new_time_index]
        new_freqs = ftmap.frequencies.value[new_freq_index]
        cluster = Cluster(
            values=new_values,
            times=new_times,
            freqs=new_freqs,
            dt=cluster_model.dt,
            df=cluster_model.df,
        )

        return cluster


class BurstegardCluster:
    """
    Represent a cluster of pixels in a ft-map.

    Parameters
    ----------
    start : float
        GPS start time.
    stop : float
        GPS end time
    fmin : float
        Lower frequency.
    fmax : float
        higher frequency.
    dt : float
        Time resolution of the pixels
    df : float
        Frequency resolution of the pixels
    seeds :

    nb_pix : int
        Number of seeds in the cluster.
    duration : float
        Duration of the cluster.

    Methods
    -------
    reconstruct_ftmap() :
        Build a ft-map from the list of seeds.

    Notes
    -----
    This is implemented for burstegard or other seed-based clustering algorithms.
    """

    def __init__(self, seeds, dt, df):
        self.start = np.min(seeds[:, 0])
        self.stop = np.max(seeds[:, 0] + seeds[:, 2])
        self.fmin = np.min(seeds[:, 1])
        self.fmax = np.max(seeds[:, 1] + seeds[:, 3])
        self.dt = dt
        self.df = df
        self.seeds = seeds
        self.nb_pix = len(seeds)
        self.duration = self.stop - self.start

    def update_caracteristics(self):
        """Update cluster caracteristics."""
        self.start = np.min(self.seeds[:, 0])
        self.stop = np.max(self.seeds[:, 0] + self.seeds[:, 2])
        self.fmin = np.min(self.seeds[:, 1])
        self.fmax = np.max(self.seeds[:, 1] + self.seeds[:, 3])
        self.nb_pix = len(self.seeds)
        self.duration = self.stop - self.start

    def compute_snr(self):
        energy = np.sum(self.seeds[:, 4] ** 2 + self.seeds[:, 5] ** 2)
        return energy

    # TODO: Cythonize this method (not urgent - works fine in python)
    def reconstruct_ftmap(self):
        """Builds a ft-map from the cluster seeds.

        The resulting ft-map has resolution min(dt)*min(df). Each pixel has the value of the most
        energetic seed that overlap.

        Returns
        -------
        ft_map : gwpy.spectrogram.Spectrogram
            ft-map of the cluster
        Notes
        -----
        The resulting ft-map has 0 value outside of the pixels that overlap with cluster seeds.
        """

        # Build a Spectrogram with the correct parameters
        n_t = max(int((self.stop - self.start) / self.dt), 2)
        n_f = max(int((self.fmax - self.fmin) / self.df), 2)

        data = np.zeros((n_t, n_f), dtype=complex)
        ft_map = FTmap(data, t0=self.start, dt=self.dt, f0=self.fmin, df=self.df)
        times = np.arange(self.start, self.stop, self.dt)
        freqs = np.arange(self.fmin, self.fmax, self.df)
        seeds = self.seeds
        for i, t in enumerate(times):
            for j, f in enumerate(freqs):
                # Get all seeds that correspond to that time and frequency
                i_good_seeds = np.where(
                    (self.seeds[:, 0] <= t)
                    & (self.seeds[:, 0] + self.seeds[:, 2] >= t + self.dt)
                    & (self.seeds[:, 1] <= f)
                    & (self.seeds[:, 1] + seeds[:, 3] >= f + self.df)
                )
                good_seeds = self.seeds[i_good_seeds]
                value = good_seeds[:, 4] + good_seeds[:, 5] * 1j
                if len(value) == 0:
                    ft_map[i, j] = 0
                else:
                    good_index = np.argmax(np.abs(value))
                    ft_map[i, j] = value[good_index]

        return ft_map

    def merge(self, other):
        """Merge two clusters.

        Parameters
        ----------
        other : gwpy.cluster.Cluster
            Cluster to merge.
        """

        merged_cluster = BurstegardCluster(self.seeds, self.dt, self.df)

        merged_cluster.seeds = np.append(self.seeds, other.seeds, axis=0)
        merged_cluster.update_caracteristics()

        return merged_cluster

    @classmethod
    def merge_clusters(cls, clusters):
        """Merge several clusters into one single cluster.

        Parameters
        ----------
        clusters : [Cluster]
            List / array of Cluster objects to merge

        Return
        ------
        merged_cluster : Cluster
            The big resulting cluster
        """
        n = len(clusters)

        merged_cluster = clusters[0]
        for i in range(1, n):
            merged_cluster = merged_cluster.merge(clusters[i])

        merged_cluster.update_caracteristics()
        return merged_cluster

    def get_dist(self, other):
        y_dist = min(np.abs(self.fmax - other.fmin), np.abs(self.fmin - other.fmax))
        x_dist = min(np.abs(self.stop - other.start), np.abs(self.start - other.stop))

        return x_dist, y_dist

    @classmethod
    def merge_splitted_clusters(cls, clusters, x_radius, y_radius):
        print("Try to regroup clusters that may have been splitted...")
        n = len(clusters)
        print("DEBUG : " + str(n) + " clusters considered.")
        clustered = np.zeros(n)
        final_clusters = np.empty(0, dtype=Cluster)
        for i in range(n):
            if clustered[i] == 1:
                continue

            ref_cluster = clusters[i]
            meta_cluster = np.array([ref_cluster])
            clustered[i] = 1

            i_cl = 0
            while i_cl < len(meta_cluster):
                # Get all unclustered clusters close to i_cl
                current_cluster = meta_cluster[i_cl]
                for j_cl in range(n):
                    if clustered[j_cl] == 1:
                        continue
                    x_dist, y_dist = current_cluster.get_dist(clusters[j_cl])
                    if x_dist <= x_radius and y_dist <= y_radius:
                        meta_cluster = np.append(meta_cluster, clusters[j_cl])
                        clustered[j_cl] = 1
                i_cl += 1
            print("DEBUG : merge " + str(len(meta_cluster)) + " clusters into one.")
            big_cluster = BurstegardCluster.merge_clusters(meta_cluster)
            final_clusters = np.append(final_clusters, big_cluster)

        return final_clusters

    def save(self, filename):
        """Save the Cluster to a  .npz file."""

        try:
            np.savez(filename, seeds=self.seeds, dt=self.dt, df=self.df)
        except OSError as error:
            print(error)

    @classmethod
    def load(cls, filename):
        """Load a Cluster from an npz file."""

        try:
            obj = np.load(filename)
        except OSError as error:
            print(error)
            return
        cluster = Cluster(obj["seeds"], obj["dt"], obj=obj["df"])

        return cluster
