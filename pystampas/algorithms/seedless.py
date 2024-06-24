"""Contains class(es) to run the seedless clustering algorithm for pystampas.

This module contains the :ref:`Seedless <seedless.Seedless>` class which is used for the seedless clustering algorithm for pystampas. This class has been designed for GPUs in addition to CPUs by trying to import the `CuPy <https://cupy.chainer.org/>`_ module.

Clustering algorithms:

    * Seedless clustering algorithm using Bezier curves (`paper <https://journals.aps.org/prd/abstract/10.1103/PhysRevD.88.083010>`_)

    Classes:
        :ref:`Seedless <seedless.Seedless>`
"""

try:
    import cupy as np
except:
    import numpy as np


class Seedless:
    """
    Class to run seedless clustering algorithms.

    Class to run seedless clustering algorithms on time-frequency spectrograms. Defaults to using randomly genreated Bezier curves.

    Attributes:
        bezier_maxdur: Maximum number of pixels of Bezier curve.
        bezier_mindur: Minimum number of pixels of Bezier curve.
        doMaxBand: settings.get("doMaxBand", False)
        doMaxBandPercentage: settings.get("doMaxBandPercentage", False)
        maxBand: settings.get("maxBand", self.n_freq)
        maxBandPercentage: settings.get("maxBandPercentage", 1)
        n_freq: Size of frequency dimension of spectrogram.
        n_time: Size of time dimension of spectrogram.
        normalization: settings.get("normalization", "npix")
        numClustersToSave: settings.get("numClustersToSave", 1)
        numParallelClusterTrials: settings.get("numParallelClusterTrials", 1)
        numTrialSets: settings.get("numTrialSets", 1)
        seed: Seed used to seed the Random methods.
        type: Type of clustering method in use.

        min_saved_snr: -float('inf')
        loudest_snrs: None
        loudest_B1: None
        loudest_B2: None
    """

    def __init__(self, settings):
        """
        Initializes class.

        Initialization sets cluster parameters and resets saved data.

        Args:
            settings: A dictionary containing the clustering analysis parameters.
        """

        self.cluster_settings(settings)

        self.reset_cluster_params()

    def cluster_settings(self, settings):
        """Initialize attributes from settings."""

        self.type = settings.get("cluster_type", "bezier").lower()
        self.seed = settings.get("seed", False)
        self.n_time = settings.get("n_time", 200)  # length of ft-map time array
        self.n_freq = settings.get("n_freq", 200)  # length of ft-map freq array
        self.doMaxBand = settings.get("doMaxBand", False)
        self.maxBand = settings.get("maxBand", self.n_freq)
        self.doMaxBandPercentage = settings.get("doMaxBandPercentage", False)
        self.maxBandPercentage = settings.get("maxBandPercentage", 1)
        self.numParallelClusterTrials = settings.get("numParallelClusterTrials", 1)
        self.numTrialSets = settings.get("numTrialSets", 1)
        self.normalization = settings.get("normalization", "npix")

        self.bezier_mindur = settings.get("bezier_mindur", 10)
        self.bezier_maxdur = settings.get("bezier_maxdur", 100)

        self.numClustersToSave = settings.get("numClustersToSave", 1)

        # Note : all values seem to be given in pixels

    def reset_cluster_params(self):
        """
        Resets tracking attributes for clustering.
        """

        self.min_saved_snr = -float("inf")
        self.loudest_snrs = None
        self.loudest_B1 = None
        self.loudest_B2 = None

    def set_seed(self):
        """
        Set the seed for numpy.random.
        """

        if self.seed is not False:
            # np.random.seed(self.seed)
            print("no")

    def cluster(self, ft_map):
        """Builds a cluster from a cluster template and a ft-map"""
        self.set_seed()
        if self.type == "bezier":
            n_pixels, cluster_template = self.bezier()
        cluster = ft_map * cluster_template
        return n_pixels, cluster

    def bezier_curve(self):
        """
        Generate a bezier curve under the form (t, f(t)).
        """
        dur = (
            np.random.random() * (self.bezier_maxdur - self.bezier_mindur)
            + self.bezier_mindur
        )  # check against using randint
        t_start = (self.n_time - dur) * np.random.random()
        t_stop = t_start + dur
        # doRamp assumed to be false
        f_start = (self.n_freq) * np.random.random()
        if self.doMaxBand or self.doMaxBandPercentage:
            if self.doMaxBandPercentage:
                f_max = np.min(
                    [self.n_freq, f_start + f_start * self.maxBandPercentage]
                )
                f_min = np.max([0, f_start - f_start * self.maxBandPercentage])
            else:
                f_max = np.min([self.n_freq, f_start + self.maxBand])
                f_min = np.max([0, f_start - self.maxBand])
            f_stop = (f_max - f_min) * np.random.random() + f_min
        else:
            f_stop = (self.n_freq) * np.random.random()
        t_mid = dur * np.random.random() + t_start
        f_mid = (f_stop - f_start) * np.random.random() + f_start

        t_start = int(t_start)
        t_mid = int(t_mid)
        t_stop = int(t_stop)

        f_start = int(f_start)
        f_mid = int(f_mid)
        f_stop = int(f_stop)

        B1 = np.array([x for x in range(t_start, t_stop)])

        p0 = t_start * np.ones(B1.shape)
        p1 = t_mid * np.ones(B1.shape)
        p2 = t_stop * np.ones(B1.shape)

        a = p0 - 2 * p1 + p2
        b = 2 * (p1 - p0)
        c = p0 - B1
        radicand = b**2 - 4 * a * c
        radicand = radicand.astype(np.complex)
        parametric_t = (-b + np.sqrt(radicand)) / (2 * a)

        p0 = f_start
        p1 = f_mid
        p2 = f_stop
        B2 = (
            p0 * (1 - parametric_t) ** 2
            + 2 * (1 - parametric_t) * parametric_t * p1
            + p2 * parametric_t**2
        )
        return B1, B2

    def rep_bezier_points(self, points, n_parallel):
        rep_points = np.repeat(points.reshape((1, n_parallel)), self.n_time, 0)
        return rep_points

    def rep_bezier_parameter(self, points, n_parallel):
        rep_points = np.tile(points.reshape((self.n_time, 1)), (1, n_parallel))
        return rep_points

    def bezier_curve_mat(self, n_parallel):
        """
        Calculates the SNR for Bezier clusters.

        Calculates Bezier curves for a speficied number of clusters to be computed in parallel. Selects a specifiied number of these to potentially save (if that number is equal to or greater than the number calculated in parallel, then all of them are kept for this step). Then compares with any previously saved Bezier curves and keeps the loudest clusters up to the selected number to save.

        Args:
            n_parallel: (int) Number of clusters to calculate in parallel in a single batch.
        """

        mindur = self.bezier_mindur
        if mindur < 0:
            mindur = 0
        maxdur = self.bezier_maxdur
        if maxdur > self.n_time:
            maxdur = self.n_time
        durs = (
            np.random.rand(n_parallel) * (maxdur - mindur - 1) + mindur
        )  # check against using randint
        durs = np.round(durs)
        rand_temp = np.random.rand(n_parallel)
        # t_start = (self.n_time - durs) * rand_temp
        t_start = (self.n_time - 1 - durs) * rand_temp
        t_start = np.round(t_start)
        # t_start = (self.n_time - durs) * np.random.rand(n_parallel)
        # t_stop = t_start + durs
        # t_stop = t_start + durs - 1 # the subtraction of 1 ensures that the number of pixels in the track is equal to durs
        t_stop = t_start + durs  # for comparison with matlab version
        t_stop = np.round(t_stop)
        # doRamp assumed to be false
        f_start = (self.n_freq - 1) * np.random.rand(n_parallel)
        f_start = np.round(f_start)
        if self.doMaxBand or self.doMaxBandPercentage:
            if self.doMaxBandPercentage:
                # f_max = np.min([np.tile(self.n_freq-1, self.numParallelClusterTrials), f_start + f_start*self.maxBandPercentage], 0)
                # f_min = np.max([np.tile(0, self.numParallelClusterTrials), f_start - f_start*self.maxBandPercentage], 0)
                ##f_max = np.min([np.tile(self.n_freq-1, self.numParallelClusterTrials), f_start*(1 + self.maxBandPercentage)], 0)
                ##f_min = np.max([np.tile(0, self.numParallelClusterTrials), f_start*(1 - self.maxBandPercentage)], 0)
                # below is for matlab comparison
                f_max = np.min(
                    [
                        np.tile(self.n_freq - 1, self.numParallelClusterTrials),
                        (1 + f_start) * (1 + self.maxBandPercentage) - 1,
                    ],
                    0,
                )
                f_min = np.max(
                    [
                        np.tile(0, self.numParallelClusterTrials),
                        (f_start + 1) * (1 - self.maxBandPercentage) - 1,
                    ],
                    0,
                )
            else:
                # f_max = np.min([self.n_freq-1, f_start + self.maxBand])
                # f_min = np.max([0, f_start - self.maxBand])
                f_max = np.min(
                    [
                        np.tile(self.n_freq - 1, self.numParallelClusterTrials),
                        f_start + self.maxBand,
                    ],
                    0,
                )
                f_min = np.max(
                    [np.tile(0, self.numParallelClusterTrials), f_start - self.maxBand],
                    0,
                )
            f_stop = (f_max - f_min) * np.random.rand(n_parallel) + f_min
        else:
            f_stop = (self.n_freq - 1) * np.random.rand(n_parallel)
        f_stop = np.round(f_stop)
        # t_mid = durs * np.random.random() + t_start
        # t_mid = durs * np.random.rand(n_parallel) + t_start
        # t_mid = np.round(t_mid)
        # f_mid = (f_stop - f_start) * np.random.random() + f_start
        f_mid = (f_stop - f_start) * np.random.rand(n_parallel) + f_start
        # f_mid = np.round(f_mid)
        t_mid = durs * np.random.rand(n_parallel) + t_start
        # t_mid = np.round(t_mid)

        t_start = t_start.astype(np.int)
        # t_mid = t_mid.astype(np.int)
        t_stop = t_stop.astype(np.int)

        f_start = f_start.astype(np.int)
        # f_mid = f_mid.astype(np.int)
        f_stop = f_stop.astype(np.int)

        # t_start = t_start.astype(np.float64)
        # t_mid = t_mid.astype(np.float64)
        # t_stop = t_stop.astype(np.float64)

        # f_start = f_start.astype(np.float64)
        # f_mid = f_mid.astype(np.float64)
        # f_stop = f_stop.astype(np.float64)

        B1 = np.array(range(0, self.n_time))
        B1 = self.rep_bezier_parameter(B1, n_parallel)
        p0 = self.rep_bezier_points(t_start, n_parallel)
        p1 = self.rep_bezier_points(t_mid, n_parallel)
        p2 = self.rep_bezier_points(t_stop, n_parallel)

        a = p0 - 2 * p1 + p2
        b = 2 * (p1 - p0)
        c = p0 - B1

        radicand = b**2 - 4 * a * c
        radicand = radicand.astype(np.complex)
        parametric_t = (-b + np.sqrt(radicand)) / (2 * a)
        nan_cases = np.isnan(parametric_t[0])
        if any(nan_cases):
            for index, linear_case in enumerate(nan_cases):
                if linear_case:
                    parametric_t[:, index] = (B1[:, index] - p0[:, index]) / (
                        p2[:, index] - p0[:, index]
                    )

        p0 = self.rep_bezier_points(f_start, n_parallel)
        p1 = self.rep_bezier_points(f_mid, n_parallel)
        p2 = self.rep_bezier_points(f_stop, n_parallel)

        B2 = (
            p0 * (1 - parametric_t) ** 2
            + 2 * (1 - parametric_t) * parametric_t * p1
            + p2 * parametric_t**2
        )
        B2[B2 > self.n_freq - 1] = self.n_freq - 1
        # B2[(parametric_t < 0) | (parametric_t > 1)] = float('nan')
        # B2[(parametric_t < 0) | (parametric_t > 1)] = 0
        # B2[(B1 < t_start) | (B1 > t_stop)] = 0
        # B2[(B1 < t_start) | (B1 >= t_stop)] = float('nan') # for comparison with matlab
        # B2[(B1 < t_start) | (B1 > t_stop)] = float('nan') # use this after testing
        B2[(parametric_t < 0) | (parametric_t > 1)] = float(
            "nan"
        )  # use this after testing
        return B1, B2

    def bezier(self):
        """Create a mask with the shape of a Bezier curve"""
        B1, B2 = self.bezier_curve()  # Get a random Bezier curve (t, f(t))
        B1 = B1.astype(np.int)
        B2_real = np.real(B2)
        B2_up = np.ceil(B2_real)
        B2_up = B2_up.astype(np.int)
        B2_down = np.floor(B2_real)
        B2_down = B2_down.astype(np.int)
        B2_weight_up = np.mod(B2_real, 1)
        B2_weight_down = 1 - B2_weight_up
        b_cluster = np.zeros(
            [self.n_freq, self.n_time]
        )  # Create an array with ft-map shape
        b_cluster[B1, B2_up] = B2_weight_up
        b_cluster[B1, B2_down] = B2_weight_down
        n_pixels = len(B1)
        return n_pixels, b_cluster

    def select_loudest_clusters_indices(self, cluster_snrs):
        if cluster_snrs.size < self.numClustersToSave:
            limit_index = -cluster_snrs.size
        else:
            limit_index = -self.numClustersToSave
        loudest_snr_indices = cluster_snrs.argpartition(limit_index)[limit_index:]
        loudest_snr_indices = loudest_snr_indices[
            cluster_snrs[loudest_snr_indices] > self.min_saved_snr
        ]
        return loudest_snr_indices

    def b2_cluster_indices_and_weights(self, B2, no_weight=False):
        B2_isnan = np.isnan(B2)
        B2_real = np.real(B2)
        B2_up = np.ceil(B2_real)
        B2_up = B2_up.astype(np.int)
        B2_down = np.floor(B2_real)
        B2_down = B2_down.astype(np.int)
        B2_weight_up = np.mod(B2_real, 1)
        B2_weight_down = 1 - B2_weight_up

        if no_weight == True:
            B2_weight_up = B2_weight_up * 0 + 1
            B2_weight_down = B2_weight_down * 0 + 1

        B2_up[B2_isnan] = 0
        B2_down[B2_isnan] = 0
        B2_weight_up[B2_isnan] = 0
        B2_weight_down[B2_isnan] = 0
        n_pix = np.sum(np.invert(B2_isnan), 0)
        return B2_up, B2_down, B2_weight_up, B2_weight_down, n_pix

    def bezier_normalization_old(self, n_pixels):
        if self.normalization == "npix":
            normalization = np.sqrt(n_pixels)
        elif self.normalization == "mean":
            normalization = n_pixels
        return normalization

    def bezier_normalization(
        self,
        non_nan_map,
        t_indices,
        f_indices_up,
        f_indices_down,
        f_weight_up,
        f_weight_down,
    ):
        n_pixels = np.sum(non_nan_map[t_indices, f_indices_up] * f_weight_up, 0)
        n_pixels += np.sum(non_nan_map[t_indices, f_indices_down] * f_weight_down, 0)
        if self.normalization == "npix":
            normalization = np.sqrt(n_pixels)
        elif self.normalization == "mean":
            normalization = n_pixels
        normalization[normalization == 0] = 1
        return normalization

    def bezier_snr_mat(self, n_parallel, ft_map_0, non_nan_map):
        """Tries 'n_parallel' tracks over an ft-map and return the loudest ones."""

        # Generate 'n_parallel' Bezier curves
        B1, B2 = self.bezier_curve_mat(n_parallel)
        B1 = B1.astype(np.int)
        (
            B2_up,
            B2_down,
            B2_weight_up,
            B2_weight_down,
            n_pix,
        ) = self.b2_cluster_indices_and_weights(B2)

        # List of pixels' value for each track
        b_clusters = (
            ft_map_0[B1, B2_up] * B2_weight_up + ft_map_0[B1, B2_down] * B2_weight_down
        )

        # Sum of the pixels' value along the tracks
        cluster_sums = np.sum(b_clusters, 0)

        # Normalize SNR by e.g sqrt(num_pix in cluster)
        normalization = self.bezier_normalization(
            non_nan_map, B1, B2_up, B2_down, B2_weight_up, B2_weight_down
        )
        cluster_snrs = cluster_sums / normalization

        # Get index of loudest clusters (num cluster to save)
        loudest_snr_indices = self.select_loudest_clusters_indices(cluster_snrs)

        if len(loudest_snr_indices):
            loudest_snrs = cluster_snrs[loudest_snr_indices]
            loudest_B1 = B1[:, loudest_snr_indices]
            loudest_B2 = B2[:, loudest_snr_indices]

            if self.loudest_snrs is not None:
                loudest_snrs = np.concatenate((self.loudest_snrs, loudest_snrs), axis=0)
                loudest_B1 = np.concatenate((self.loudest_B1, loudest_B1), axis=1)
                loudest_B2 = np.concatenate((self.loudest_B2, loudest_B2), axis=1)

                loudest_snr_indices = self.select_loudest_clusters_indices(loudest_snrs)
                self.loudest_snrs = loudest_snrs[loudest_snr_indices]
                self.loudest_B1 = loudest_B1[:, loudest_snr_indices]
                self.loudest_B2 = loudest_B2[:, loudest_snr_indices]
            else:
                self.loudest_snrs = loudest_snrs
                self.loudest_B1 = loudest_B1
                self.loudest_B2 = loudest_B2

        return self.loudest_snrs, self.loudest_B1, self.loudest_B2

    def prepare_ft_map(self, ft_map):
        """Set pixels in ft-map with NaN value to 0."""
        # non_nan_map = np.where(np.isnan(ft_map), 0, 1)
        non_nan_map = np.invert(np.isnan(ft_map))
        # ft_map_0 = np.zeros(ft_map.shape)
        # ft_map_0[non_nan_map] = ft_map
        ft_map_0 = np.where(non_nan_map, ft_map, 0)
        return ft_map_0, non_nan_map

    def bezier_clusters(self, ft_map):
        """Extract loudest clusters from ft-map."""
        ft_map_0, non_nan_map = self.prepare_ft_map(ft_map)

        self.set_seed()
        self.reset_cluster_params()
        print("Running clusters....")
        for num in range(self.numTrialSets):
            loudest_snrs, loudest_B1, loudest_B2 = self.bezier_snr_mat(
                self.numParallelClusterTrials, ft_map_0, non_nan_map
            )
            if num + 1 % 100 == 0:
                print(num)
        print("done running clusters.")
        return loudest_snrs, loudest_B1, loudest_B2

    def reconstruct_bezier_clusters(self, reference_ft_map=None):
        if reference_ft_map is None:
            reference_ft_map = np.ones([self.n_time, self.n_freq])
        b_clusters = np.zeros([self.numClustersToSave, self.n_time, self.n_freq])

        ft_map_0, non_nan_map = self.prepare_ft_map(reference_ft_map)

        B1 = self.loudest_B1
        (
            B2_up,
            B2_down,
            B2_weight_up,
            B2_weight_down,
            n_pixels,
        ) = self.b2_cluster_indices_and_weights(self.loudest_B2, no_weight=True)

        b_clusters[(0, 1), B1, B2_up] = B2_weight_up
        b_clusters[(0, 1), B1, B2_down] = B2_weight_down
        normalization = self.bezier_normalization(
            non_nan_map, B1, B2_up, B2_down, B2_weight_up, B2_weight_down
        )
        un_normed_b_clusters = np.copy(b_clusters) * reference_ft_map
        for index, norm in enumerate(normalization):
            b_clusters[index, :, :] = b_clusters[index, :, :] / norm
        b_clusters = b_clusters * ft_map_0

        return normalization, un_normed_b_clusters, b_clusters, non_nan_map

    def reconstruct_clusters_no_weights(self, reference_ft_map=None):
        if reference_ft_map is None:
            reference_ft_map = np.ones([self.n_time, self.n_freq])
        b_clusters = np.zeros([self.numClustersToSave, self.n_time, self.n_freq])

        B1 = self.loudest_B1
        B2 = self.loudest_B2
        B2_up = np.ceil(np.real(B2))
        B2_down = np.floor(np.real(B2))

        print(B2_up)

        b_clusters[(0, 1), B1, B2_up] = 1
        b_clusters[(0, 1), B1, B2_down] = 1

        clusters = b_clusters * reference_ft_map

        return clusters

    def calculate_snr(self, n_pixels, cluster, ft_map):
        if self.normalization == "npix":
            cluster_snr = np.sum(cluster * ft_map) / np.sqrt(n_pixels)
        elif self.normalization == "mean":
            cluster_snr = np.sum(cluster * ft_map) / n_pixels
        return cluster_snr
