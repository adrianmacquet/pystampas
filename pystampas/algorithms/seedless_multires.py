"""
Contains the SeedlessMultires class, which is used to run seedless clustering
algorithms ("Stochtrack") on time-frequency spectrograms.

Reference paper for seedless clustering: Thrane & Coughlin, 2013, PRD	
https://doi.org/10.1103/PhysRevD.88.083010

This implementation is adapted to the hierarchical method ("Lonetrack") 
described in Thrane & Couhlin, 2015, PRL:
https://doi.org/10.1103/PhysRevLett.115.181102

Main author: Ryan Quitzow-James
"""


import numpy as np
from tqdm import tqdm


class SeedlessMultires:
    """
    Class to run seedless clustering algorithms (default using Bezier curves).

    Attributes
    ----------
    bezier_maxdur : float
        Maximum duration of Bezier curve [s].
    bezier_mindur : float
        Minimum duration of Bezier curve [s].
    n_freq : int
        Size of frequency dimension of spectrogram.
    n_time : int
        Size of time dimension of spectrogram.
    numClustersToSave: int
        Number of clusters to save per ft-map.
    numParallelClusterTrials: int
        Number of curves to test in parallel
    numTrialSets: int
        Number of parallel tests to run
    dt : float
        Time resolution of ft-map [s]
    df : float
        Frequency resolution of ft-map [Hz]
    normalization : str, optional
        Normalization to use for cluster statistic (default sqrt(npix))
    type : str, optional
        Type of curve to use (default Bezier curves)

    """

    def __init__(self, settings):
        """
        Instanciate a new SeedlessMultires object from a parameters dictionary.

        Parameters
        ----------
        settings : dict
            Dictionary containing the clustering analysis parameters.
        """

        self.cluster_settings(settings)
        self.reset_cluster_params()

    def cluster_settings(self, settings):
        """
        Initialize attributes from settings.

        Parameters
        ----------
        settings : dict
            Dictionary containing the clustering analysis parameters.
        """

        self.type = settings["cluster_type"].lower()
        self.n_time = settings["n_time"]  # length of ft-map time array
        self.n_freq = settings["n_freq"]  # length of ft-map freq array
        self.dt = settings["delta_t"]
        self.df = settings["delta_f"]
        self.doMaxBand = settings.get("doMaxBand", False)
        self.maxBand = settings.get("maxBand", self.n_freq)
        self.doMaxBandPercentage = settings.get("doMaxBandPercentage", False)
        self.maxBandPercentage = settings.get("maxBandPercentage", 1)
        self.numParallelClusterTrials = settings["numParallelClusterTrials"]
        self.numTrialSets = settings["numTrialSets"]
        self.normalization = settings["normalization"]

        self.bezier_mindur = settings["bezier_mindur"]
        self.bezier_maxdur = settings["bezier_maxdur"]

        self.numClustersToSave = settings.get("numClustersToSave", 1)
        self.save_threshold = settings.get("save_threshold", 0)
        self.f0 = settings.get("fmin", 20)

    # Main method
    def bezier_clusters(self, ft_map):
        """Extract loudest Bezier cluster clusters from a tf-map

        Parameters
        ----------
        ft_map: 2d array of float
            Array containing the values of I_I(t;f) (eq)
        """

        # ft_map_0, non_nan_map = self.prepare_ft_map(ft_map)
        self.reset_cluster_params()

        n_tries = int(self.numParallelClusterTrials * self.numTrialSets)

        print("Try " + str(n_tries) + " " + self.type + " Bezier curves...")
        for num in tqdm(range(self.numTrialSets)):
            loudest_snrs, loudest_B1, loudest_B2 = self.bezier_snr_mat(
                self.numParallelClusterTrials, ft_map
            )
        print("Done trying Bezier curves.")

        return loudest_snrs, loudest_B1, loudest_B2

    def bezier_snr_mat(self, n_parallel, ft_map_0):
        """
        Tries 'n_parallel' curves over an ft-map and return the loudest ones.

        Parameters
        ----------
        n_parallel : int
            Number of curves to try in parallel
        ft_map_0 : 2d array of float
            ft-map containing values of I(t;f) (eq.4 from Thrane&Coucghlin 2015)
        non_nan_map : 2d array of bool
            array describing the position of nan pixels (for frequency notch)

        Return
        ------
        loudest_snrs : [float]
            List of SNRs of loudest clusters (eq. 5 from Thrane & Coughlin 2015)
        loudest_B1 : [1d array of int]
            List of time indexes of loudest clusters
        loudest_B2 : [1d array of int]
            List of frequency indexes of loudest clusters
        """

        # Generate 'n_parallel' Bezier curves
        B1, B2 = self.bezier_curve_mat(n_parallel)
        # Manage weigths for non-integer values
        B1 = B1.astype(np.int64)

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
        non_nan_map = ft_map_0 * 0 + 1  # Array of ones in the shape of the ftmap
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

    def reconstruct_bezier_clusters(self, reference_ft_map=None):
        """
        Reconstruct ft-map of loudest clusters.
        Time and frequency indexes of loudest clusters are used as a mask over
        the reference ft-map. The output is a copy of the reference ft-map with
        pixels outside the cluster set to 0.

        Parameters
        ----------
        reference_ft_map : FTmap, optional (or 2d array of complex)
            Reference ft-map. If none, it is an array of 1.

        Returns
        -------
        b_clusters : [2d array of complex]
            List of 2d arrays representing clusters.
        """

        if reference_ft_map is None:
            reference_ft_map = np.ones([self.n_time, self.n_freq])

        b_clusters = np.zeros([self.numClustersToSave, self.n_time, self.n_freq])

        B1 = self.loudest_B1

        (
            B2_up,
            B2_down,
            B2_weight_up,
            B2_weight_down,
            n_pixels,
        ) = self.b2_cluster_indices_and_weights(self.loudest_B2, no_weight=True)

        if self.numClustersToSave > 1:
            y = np.arange(self.numClustersToSave).astype(int)
            b_clusters[y, B1, B2_up] = B2_weight_up
            b_clusters[y, B1, B2_down] = B2_weight_down
        else:
            b_clusters[0, B1, B2_up] = B2_weight_up
            b_clusters[0, B1, B2_down] = B2_weight_down

        b_clusters = np.copy(b_clusters) * reference_ft_map

        return b_clusters

    def bezier_curve_mat(self, n_parallel, verbose=False):
        """
        Generate 'n_parallel' Bezier curves.

        Parameters
        ----------
        n_parallel : int
            Number of curves to generate
        verbose : bool, optional
            Print various quantities for debugging.

        Return
        ------
        B1 : [1d array of int]
            List of time indexes for each curve
        B2 : [1d array of float]
            List of frequency indexes for each curve
        """

        # Generate n_parallel durations between mindur and maxdur (in seconds)
        mindur = self.bezier_mindur
        if mindur < 0:
            mindur = 0
        maxdur = self.bezier_maxdur
        map_dur = self.n_time * self.dt
        if maxdur > map_dur:
            maxdur = map_dur

        durs = np.random.rand(n_parallel) * (maxdur - mindur - 1) + mindur
        durs = np.round(durs)

        # Convert duration in seconds to pixels
        durs_in_pixels = np.round(durs / self.dt)

        # Generate random starting times (in pixels)
        rand_temp = np.random.rand(n_parallel)

        t_start = (self.n_time - 1 - durs_in_pixels) * rand_temp
        t_start = np.round(t_start)

        t_stop = t_start + durs_in_pixels

        # Generate random start frequency (in pixels starting from 0)
        f_start = (self.n_freq - 1) * np.random.rand(n_parallel)
        f_start = np.round(f_start)

        # Manage MaxBand option
        if self.doMaxBand or self.doMaxBandPercentage:
            true_f_start = self.f0 + f_start * self.df  # True f_start in Hz

            if self.doMaxBandPercentage:
                if verbose == True:
                    print(
                        "Max Band required in percentage: "
                        + str(self.maxBandPercentage)
                    )
                f_max = np.min(
                    [
                        np.tile(self.n_freq - 1, n_parallel),
                        (1 + true_f_start) * (1 + self.maxBandPercentage) - 1,
                    ],
                    axis=0,
                )
                f_min = np.max(
                    [
                        np.tile(0, n_parallel),
                        (true_f_start + 1) * (1 - self.maxBandPercentage) - 1,
                    ],
                    axis=0,
                )
            else:
                if verbose == True:
                    print("Max band required: " + str(self.maxBand) + " Hz")
                f_max = np.min(
                    [np.tile(self.n_freq - 1, n_parallel), true_f_start + self.maxBand],
                    axis=0,
                )
                f_min = np.max(
                    [np.tile(0, n_parallel), true_f_start - self.maxBand], axis=0
                )

            f_max = (f_max - self.f0) / self.df  # Get f_max back in pixels
            f_min = (f_min - self.f0) / self.df
            f_stop = (f_max - f_min) * np.random.rand(n_parallel) + f_min

        else:
            f_stop = (self.n_freq - 1) * np.random.rand(n_parallel)
        f_stop = np.round(f_stop)
        f_mid = (f_stop - f_start - 1) * np.random.rand(n_parallel) + f_start + 1
        t_mid = (durs_in_pixels - 1) * np.random.rand(n_parallel) + t_start + 1

        t_start = t_start.astype(np.int64)
        t_mid = t_mid.astype(np.int64)
        t_stop = t_stop.astype(np.int64)

        f_start = f_start.astype(np.int64)
        f_mid = f_mid.astype(np.int64)
        f_stop = f_stop.astype(np.int64)

        if verbose == True:
            df = (f_stop - f_start) * self.df
            dur = (t_stop - t_start) * self.dt
            print("Frequency range of curves (in Hz): ")
            print(df)
            print("Duration of curves (in s): ")
            print(dur)
            print("Index of starting times:")
            print(t_start)
            print("Index of mid times:")
            print(t_mid)
            print("Index of end times:")
            print(t_stop)

        # Generate bezier curves from sets of 3 points
        B1 = np.array(range(0, self.n_time))
        B1 = self.rep_bezier_parameter(B1, n_parallel)
        p0 = self.rep_bezier_points(t_start, n_parallel)
        p1 = self.rep_bezier_points(t_mid, n_parallel)
        p2 = self.rep_bezier_points(t_stop, n_parallel)

        a = p0 - 2 * p1 + p2
        b = 2 * (p1 - p0)
        c = p0 - B1

        radicand = b**2 - 4 * a * c
        radicand = radicand.astype(np.complex128)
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
        B2[B2 < 0] = 0

        B2[(parametric_t < 0) | (parametric_t > 1)] = float("nan")

        return B1, B2

    def select_loudest_clusters_indices(self, cluster_snrs):
        """
        Find indices of loudest clusters

        Parameters
        ----------
        cluster_snrs : [float]
            List of clusters' SNR (eq. 5 from Thrane & Coughlin 2015)

        Returns
        -------
        loudest_snr_indices : [int]
            Indices of loudest clusters
        """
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
        """Compute weights of pixels (to manage non-int y values)."""

        B2_isnan = np.isnan(B2)
        B2_real = np.real(B2)
        B2_up = np.ceil(B2_real)
        B2_up = B2_up.astype(np.int64)
        B2_down = np.floor(B2_real)
        B2_down = B2_down.astype(np.int64)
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

    def reset_cluster_params(self):
        """Reset tracking attributes for clustering."""

        self.min_saved_snr = -float("inf")
        self.loudest_snrs = None
        self.loudest_B1 = None
        self.loudest_B2 = None

    def rep_bezier_points(self, points, n_parallel):
        rep_points = np.repeat(points.reshape((1, n_parallel)), self.n_time, 0)
        return rep_points

    def rep_bezier_parameter(self, points, n_parallel):
        rep_points = np.tile(points.reshape((self.n_time, 1)), (1, n_parallel))
        return rep_points

    def bezier_normalization(
        self,
        non_nan_map,
        t_indices,
        f_indices_up,
        f_indices_down,
        f_weight_up,
        f_weight_down,
    ):
        """
        Compute normalization factor for cluster statistic (typically the
        squared root of the total number of pixels).
        """
        n_pixels = np.sum(non_nan_map[t_indices, f_indices_up] * f_weight_up, 0)
        n_pixels += np.sum(non_nan_map[t_indices, f_indices_down] * f_weight_down, 0)
        if self.normalization == "npix":
            normalization = np.sqrt(n_pixels)
        elif self.normalization == "mean":
            normalization = n_pixels
        elif self.normalization == "ansatz":
            normalization = n_pixels**0.75
        normalization[normalization == 0] = 1
        return normalization

    def prepare_ft_map(self, ft_map):
        """Set pixels in ft-map with NaN value to 0."""
        # non_nan_map = np.where(np.isnan(ft_map), 0, 1)
        non_nan_map = np.invert(np.isnan(ft_map))

        # ft_map_0 = np.zeros(ft_map.shape)
        # ft_map_0[non_nan_map] = ft_map
        ft_map_0 = np.where(non_nan_map, ft_map, 0)
        return ft_map_0, non_nan_map

    # def cluster(self, ft_map):
    #     """Builds a cluster from a cluster template and a ft-map"""
    #     self.set_seed()
    #     if self.type == "bezier":
    #         n_pixels, cluster_template = self.bezier()
    #     cluster = ft_map*cluster_template
    #     return n_pixels, cluster

    # def bezier_curve(self):
    #     """
    #     Generate a bezier curve under the form (t, f(t)).
    #     """

    #     # Pick random duration (in s) and convert it to pixels
    #     dur = np.random.random()*(self.bezier_maxdur-self.bezier_mindur) + self.bezier_mindur
    #     duration_in_pixels = np.floor(dur / self.dt)

    #     print('Duration in s: ' + str(dur))
    #     print('Duration in pixels:' + str(duration_in_pixels))

    #     # Pick random start time
    #     i_t_start = np.floor((self.n_time - duration_in_pixels) * np.random.random())
    #     i_t_stop = np.ceil(i_t_start + duration_in_pixels)
    #     # doRamp assumed to be false

    #     print('Start time bin: ' + str(i_t_start))
    #     print('End time bin: ' + str(i_t_stop))

    #     f_start = (self.n_freq) * np.random.random()

    #     if self.doMaxBand or self.doMaxBandPercentage:
    #         if self.doMaxBandPercentage:
    #             f_max = np.min([self.n_freq, f_start + f_start*self.maxBandPercentage])
    #             f_min = np.max([0, f_start - f_start*self.maxBandPercentage])
    #         else:
    #             f_max = np.min([self.n_freq, f_start + self.maxBand])
    #             f_min = np.max([0, f_start - self.maxBand])
    #         f_stop = (f_max - f_min) * np.random.random() + f_min
    #     else:
    #         f_stop = (self.n_freq) * np.random.random()
    #     i_t_mid = duration_in_pixels * np.random.random() + i_t_start
    #     f_mid = (f_stop - f_start) * np.random.random() + f_start

    #     t_start = int(i_t_start)
    #     t_mid = int(i_t_mid)
    #     t_stop = int(i_t_stop)

    #     f_start = int(f_start)
    #     f_mid = int(f_mid)
    #     f_stop = int(f_stop)

    #     print('Index of start freq: ' + str(f_start))
    #     print('Index of end freq: ' + str(f_stop))

    #     B1 = np.array([x for x in range(t_start, t_stop)])

    #     p0 = t_start*np.ones(B1.shape)
    #     p1 = t_mid*np.ones(B1.shape)
    #     p2 = t_stop*np.ones(B1.shape)

    #     a = p0 - 2*p1 + p2
    #     b = 2*(p1-p0)
    #     c = p0 - B1
    #     radicand = b**2 - 4*a*c
    #     radicand = radicand.astype(np.complex128)
    #     parametric_t = (-b + np.sqrt(radicand))/(2*a)

    #     p0 = f_start
    #     p1 = f_mid
    #     p2 = f_stop
    #     B2 = p0*(1-parametric_t)**2+2*(1-parametric_t)*parametric_t*p1 + p2*parametric_t**2
    #     return B1, B2

    # def rep_bezier_points(self, points, n_parallel):
    #     rep_points = np.repeat(points.reshape((1, n_parallel)), self.n_time, 0)
    #     return rep_points

    # def rep_bezier_parameter(self, points, n_parallel):
    #     rep_points = np.tile(points.reshape((self.n_time, 1)), (1, n_parallel))
    #     return rep_points

    # def bezier(self):
    #     """Create a mask with the shape of a Bezier curve"""
    #     B1, B2 = self.bezier_curve()    # Get a random Bezier curve (t, f(t))
    #     B1 = B1.astype(np.int64)
    #     B2_real = np.real(B2)
    #     B2_up = np.ceil(B2_real)
    #     B2_up = B2_up.astype(np.int64)
    #     B2_down = np.floor(B2_real)
    #     B2_down = B2_down.astype(np.int64)
    #     B2_weight_up = np.mod(B2_real, 1)
    #     B2_weight_down = 1 - B2_weight_up
    #     b_cluster = np.zeros([self.n_freq, self.n_time]) # Create an array with ft-map shape
    #     b_cluster[B1, B2_up] = B2_weight_up
    #     b_cluster[B1, B2_down] = B2_weight_down
    #     n_pixels = len(B1)
    #     return n_pixels, b_cluster

    # def bezier_normalization_old(self, n_pixels):
    #     if self.normalization == "npix":
    #         normalization = np.sqrt(n_pixels)
    #     elif self.normalization == "mean":
    #         normalization = n_pixels
    #     return normalization

    # def reconstruct_clusters_no_weights(self, reference_ft_map = None):
    #     if reference_ft_map is None:
    #         reference_ft_map = np.ones([self.n_time, self.n_freq])
    #     b_clusters = np.zeros([self.numClustersToSave, self.n_time, self.n_freq])

    #     B1 = self.loudest_B1
    #     B2 = self.loudest_B2
    #     B2_up = np.ceil(np.real(B2))
    #     B2_down = np.floor(np.real(B2))

    #     print(B2_up)

    #     b_clusters[(0, 1), B1, B2_up] = 1
    #     b_clusters[(0, 1), B1, B2_down] = 1

    #     clusters = b_clusters * reference_ft_map

    #     return clusters

    # def calculate_snr(self, n_pixels, cluster, ft_map):
    #     if self.normalization == "npix":
    #         cluster_snr = np.sum(cluster*ft_map)/np.sqrt(n_pixels)
    #     elif self.normalization == "mean":
    #         cluster_snr = np.sum(cluster*ft_map)/n_pixels
    #     return cluster_snr
