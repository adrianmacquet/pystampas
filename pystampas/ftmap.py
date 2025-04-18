#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
This module contains the FTmap class and functions to compute and manipulate 
time-frequency maps.
"""


import numpy as np
from loguru import logger

try:
    import matplotlib.pyplot as plt  # Sometimes bug at CIT
except:
    pass
from gwpy.spectrogram import Spectrogram
from gwpy.time import tconvert

from pystampas.filters import (compute_delay_filter, compute_polarized_filter,
                               compute_unpolarized_filter)
from pystampas.psd import (average_over_times, median_over_freqs,
                           median_over_map)

# from pystampas.supermap.concatenate import merge_ftmaps


class FTmap(Spectrogram):
    """Container for time-frequency maps. Inherits from gwpy Spectrogram."""

    def __init__(self, data=None, **kwargs):
        """
        Parameters
        ----------
        data : [float] or [complex], optional
            2d array containing the ft-map data
        **kwargs
            Metadata such as t0, f0, sampling rate...
        """
        super().__init__()

    def crop(self, t_start=None, t_end=None):
        """
        Crop FTmap to the given 't_start' and 't_end'.

        Parameters
        ----------
        t_start : float, optional
            GPS start time. The default is None.
        t_end : float, optional
            GPS end time. The default is None.

        Returns
        -------
        cropped_ftmap : FTmap
            FTmap cropped to the given start and end times.
        """

        t_start = max(t_start, self.t0.value)
        t_end = min(t_end, self.xspan[1])

        if t_end < t_start or t_start < self.t0.value or t_end > self.xspan[1]:
            logger.warning("Crop : times given outside the ftmap. No effect.")
            logger.debug(
                "Segment of time required : [" + str(t_start) + " " + str(t_end) + "]"
            )
            logger.debug("FT-map time segment : [" + str(self.xspan) + "]")
            return self

        if t_start != None:
            t_before = t_start - self.t0.value
            i_start = int(t_before / self.dt.value)

        else:
            i_start = 0

        if t_end != None:
            t_after = t_end - self.t0.value
            i_end = int(t_after / self.dt.value)
        else:
            i_end = -1

        cropped_ftmap = self[i_start:i_end, :]

        return cropped_ftmap

    def crop_frequencies(self, low=None, high=None):
        """Crop frequencies outside the band defined by 'low' and 'high'.
        Redefine GWpy Spectrogram function.

        Parameters
        ----------
        low : float
            Minimal frequency [Hz].
        high : float
            Maximal frequency [Hz].

        Returns
        -------
        cropped_ftmap : FTmap
            FTmap cropped to the given low and high frequencies.
        """

        if high < low or low < self.f0.value or high > self.yspan[1]:
            logger.warning("Crop : frequencies given outside the ftmap. No effect.")
            logger.debug(str(low), str(high))
            return self

        if low != None:
            f_before = low - self.f0.value
            i_start = int(f_before / self.df.value)

        else:
            i_start = 0

        if high != None:
            f_after = high - self.f0.value
            i_end = int(f_after / self.df.value)
        else:
            i_end = -1
        try:
            cropped_ftmap = self[:, i_start:i_end]
        except IndexError:
            print(i_start, i_end)
            cropped_ftmap = self
        return cropped_ftmap

    def crop_zeros(self):
        # Find real starting time
        big_map = self.value
        nan_map = np.where(np.isnan(big_map))
        big_map[nan_map] = 0
        r, c = np.where(big_map != 0)

        i_start = np.min(r)
        i_stop = np.max(r)
        i_fmin = np.min(c)
        i_fmax = np.max(c)

        start = self.t0.value + self.dt.value * i_start
        stop = self.t0.value + self.dt.value * i_stop
        fmin = self.f0.value + self.df.value * i_fmin
        fmax = self.f0.value + self.df.value * i_fmax

        start = start - 2
        stop = stop + 2
        fmin = max(fmin - 2, self.f0.value)
        fmax = min(fmax + 2, self.yspan[1])

        if fmax <= fmin:
            print(fmin, fmax)
            fmax = fmin + 1

        cropped_ftmap = self.crop(start, stop)
        cropped_ftmap = cropped_ftmap.crop_frequencies(fmin, fmax)

        return cropped_ftmap

    def compute_snrfrac(self, nbins=4):
        """Compute the statistic SNRfrac that is the maximal fraction of
        power contained in a single time bin. Used to identify glitches.

        Parameters
        ----------
        nbins : int, optional
            Number of adjacent time bins to coarse grain. The default is 4.

        Returns
        -------
        snrfrac : float
        """

        nbins = int(nbins)
        frac = np.sum(self.abs().value, axis=1) / np.sum(self.abs().value)
        frac = np.sort(frac)
        snrfrac = np.sum(frac[-nbins:])
        return snrfrac

    def compute_fpeak(self):
        """I don't know what this method does (Adrian)"""

        norm = np.sum(self.abs().value)
        fpeak = np.sum(np.dot(self.abs().value, self.frequencies.value)) / norm

        return fpeak

    def plot(self, figsize=(12, 6), **kwargs):
        """Plot the FTmap. Redefine GWpy Spectrogram.plot()."""

        fig = plt.figure(figsize=figsize)
        t0 = tconvert(self.t0.value)
        ax = fig.gca()
        f = ax.imshow(
            self,
            origin="lower",
            extent=(0, self.xspan[1] - self.xspan[0], self.yspan[0], self.yspan[1]),
            aspect="auto",
            **kwargs
        )
        ax.grid()
        ax.set_xlabel("Time [s] from " + str(t0))
        ax.set_ylabel("Frequency [Hz]")
        plt.colorbar(f, ax=ax, label=r"$\tilde{y}(t;f)$")

        return fig, ax

    def apply_hot_pixel_cut(self, threshold):
        """
        Apply an upper limit on the value of the pixels.

        Parameters
        ----------
        threshold : float
            Upper limit on the SNR.

        Returns
        -------
        None.

        """
        abs_ftmap = self.abs().value
        above_thr = np.where(abs_ftmap >= threshold)
        try:
            self[above_thr] = self[above_thr] * threshold / abs_ftmap[above_thr]
        except:
            pass

    def notch_frequencies(self, freqs, fill_value=0):
        """
        Notch the given frequency bins.

        Frequency notch works with 1Hz bins, e.g [60] will mask all freq bins
        between 60 and 61 Hz, no matter the frequency resolution of the FTmap.

        Parameters
        ----------
        freqs : array of float
            1-D array containing frequency bins to be notched
        fill_value : float, optional
            Value set to the notched pixels. Default is 0.
        """

        # good_freqs = freqs[(freqs >= fmin)&(freqs<fmax)]
        bins = np.floor(self.frequencies.value)
        mask = np.in1d(bins, freqs)

        self[:, mask] = fill_value

    def notch_times(self, segments, fill_value=0):
        """
        Notch the given time segments.

        Parameters
        ----------
        segments : 2d array of float
            List of segments to notch.
        fill_value : float, optional
            Value set to the notched pixels. The default is 0.

        Returns
        -------
        None.

        """

        for seg in segments:
            t_start = seg[0]
            t_end = seg[1]
            i_start = np.floor((t_start - self.t0.value) / self.dt.value)
            i_start = int(i_start)

            i_stop = np.ceil((t_end - self.t0.value) / self.dt.value)
            i_stop = int(i_stop)
            self[i_start:i_stop, :] = fill_value

    def psd(self, method="mmedian", window=20):
        """
        Estimate the PSD for each pixel of the FTmap.

        Parameters
        ----------
        method : str, optional
            PSD estimation method to use. The default is 'mmedian'.
        window : int, optional
            Size of the window over which the average / median is computed.

        Returns
        -------
        psd : 2-D array of float
            2-D array containing the value of the PSD for each pixel.
        """
        if method == "null":
            return self * 0 + 1

        elif method == "mmedian":
            return median_over_freqs(self.value, window, self.df.value)

        elif method == "mean":
            return average_over_times(self.value, window)

        elif method == "fullMedian":
            return median_over_map(self.value)

    def save(self, filename):
        """Save the FTmap to a  .npz file."""

        data = self[:].value
        times = self.times.value
        freqs = self.frequencies.value

        try:
            np.savez(filename, data=data, times=times, freqs=freqs)
        except OSError as error:
            print(error)

    def cross_correlate(
        self, ftmap2, ifo1, ifo2, filter_function=None, filter_params=None
    ):
        """Compute cross-correlation between this FTmap and another one.
        A filter function can be passed to account for the detectors' response
        and time delay.

        Parameters
        ----------
        ftmap2 : FTmap
            Second FTmap to cross-correlate.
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
        snr : FTmap
            FTmap containing the real part of the cross-correlated pixels.
        """
        times = self.times.value
        frequencies = self.frequencies.value

        if "T0" in filter_params:
            t0 = filter_params["T0"]
        else:
            t0 = None

        if filter_function == "unpolarized":
            ra = filter_params["RA"]
            dec = filter_params["DEC"]

            Q = compute_unpolarized_filter(
                times, frequencies, ra, dec, ifo1, ifo2, fixed_t0=t0
            )

        elif filter_function == "polarized":
            ra = filter_params["RA"]
            dec = filter_params["DEC"]
            iota = filter_params["IOTA"]
            psi = filter_params["PSI"]
            t0 = filter_params.get("T0", None)
            Q = compute_polarized_filter(
                times, frequencies, ra, dec, iota, psi, ifo1, ifo2, fixed_t0=t0
            )

        elif filter_function == "delay":
            tau = filter_params["TAU"]
            Q = compute_delay_filter(times, frequencies, tau, ifo1, ifo2, fixed_t0=t0)

        elif filter_function == "abs":
            # To use for coincident but not coherent searches
            snr = np.abs(self.conjugate() * ftmap2)
            snr.t0 = self.t0
            snr.times = self.times
            snr.f0 = self.f0
            snr.frequencies = self.frequencies
            return snr

        else:
            Q = 1
        snr = np.real(Q * self.conjugate() * ftmap2)
        snr.t0 = self.t0
        snr.times = self.times
        snr.f0 = self.f0
        snr.frequencies = self.frequencies
        return snr

    def coarse_grain_frequencies(self, new_delta_f):
        value = self.value

        factor = new_delta_f / self.df.value
        value = np.apply_along_axis(
            coarse_grain, axis=1, arr=value, coarsening_factor=factor
        )
        new_freqs = coarse_grain(self.frequencies.value, coarsening_factor=factor)

        output = FTmap(value, times=self.times.value, frequencies=new_freqs)
        return output

    @classmethod
    def load(cls, filename):
        """Load a FTmap from a hdf5 or npz file."""

        if filename[-2:] == "h5":
            ftmap = Spectrogram.read(filename)
            return ftmap

        try:
            obj = np.load(filename)
        except OSError as error:
            print(error)
            return
        ftmap = FTmap(obj["data"], times=obj["times"], frequencies=obj["freqs"])

        return ftmap

    @classmethod
    def build(
        cls,
        tsd,
        t_start,
        t_end,
        dt,
        df,
        fmin,
        fmax,
        statistic="SNR",
        psd_method="mmedian",
        psd_win=20,
    ):
        """Build a ft-map from a time series and parameters.

        Parameters
        ----------
        tsd : gwpy.timeseries.TimeSeries
            Strain time-series from which to build the ft-map.
        start : float
            GPS start time.
        stop : float
            GPS end time.
        dt : float
            Time resolution of the ft-map.
        df : float
            frequency resolution of the ft-map.
        p : dict
            Dictionary of parameters.

        Return
        ------
        ftmap : FTmap
            FTmap build from this time series and parameters.

        Notes
        -----
        'dt' is the length of the time segments over which the FFT is computed. Because of the 50 %
        overlap, 'ftmap' has in fact a time resolution of dt/2.
        """
        # Compute spectrogram (FFT) with hann windowing and 50% overlap

        ftmap = FTmap(tsd.fftgram(dt, overlap=dt / 2)[:])

        # Coarse grain frequency bins if required
        if df != ftmap.df.value:
            logger.info("Coarse grain ft-map")
            logger.debug("FTmap df = " + str(ftmap.df.value))
            logger.debug("Required df = " + str(df))

            if df < ftmap.df.value:
                logger.warning(
                    "Impossible to build ft-map with frequency\
resolution lower than the inverse of its time resolution."
                )

            else:
                logger.debug("Coarse grain frequencies...")
                ftmap = ftmap.coarse_grain_frequencies(df)
                logger.debug("new df = " + str(ftmap.df.value))

        # Estimate PSD

        if statistic == "SNR":
            sigma = ftmap.psd(psd_method, psd_win)
            sigma[sigma == 0] = 1  # Avoid divide by zero (happens only in the buffer)

            ftmap[:] = ftmap[:] / np.sqrt(2 * sigma**2)

        ftmap = ftmap.crop(t_start, t_end)
        ftmap = ftmap.crop_frequencies(fmin, fmax)

        return ftmap

    @classmethod
    def concatenate(cls, ftmaps):
        """Concatenates FTmaps of different resolutions into a single "supermap".

        Parameters
        ----------
        ft_maps : Array of gwpy.spectrogram.Spectrogram
            Array of gwpy Spectrogram objects representing ft-maps for each resolution.

        Returns
        -------
        supermap : gwpt.spectrogram.Spectrogram
            Spectrogram object containing the concatenated ft-map.

        Notes
        -----
        This function calls pystampas.supermap.merge_ftmaps() which is written in Cython.
        """

        logger.info("Build multi-resolution ft-map from single resolutions...")
        if len(ftmaps) == 1:
            return ftmaps[0]

        res = ftmaps[0].value
        dt = min([ftmap.dt.value for ftmap in ftmaps])
        df = min([ftmap.df.value for ftmap in ftmaps])

        for i in range(1, len(ftmaps)):
            # Call cython function
            res = merge_ftmaps(res, ftmaps[i].value)

        supermap = FTmap(res, t0=ftmaps[0].t0, f0=ftmaps[0].f0, dt=dt, df=df)
        return supermap


def merge_ftmaps(ftmap1: np.ndarray, ftmap2: np.ndarray) -> np.ndarray:
    nt1, nf1 = ftmap1.shape
    nt2, nf2 = ftmap2.shape

    nt = max(nt1, nt2)
    nf = max(nf1, nf2)

    rt1 = nt / nt1
    rt2 = nt / nt2
    rf1 = nf / nf1
    rf2 = nf / nf2

    # Precompute index mappings
    i_indices = np.arange(nt)
    j_indices = np.arange(nf)

    i1 = np.minimum((i_indices / rt1).astype(int), nt1 - 1)
    i2 = np.minimum((i_indices / rt2).astype(int), nt2 - 1)
    j1 = np.minimum((j_indices / rf1).astype(int), nf1 - 1)
    j2 = np.minimum((j_indices / rf2).astype(int), nf2 - 1)

    # Create index grids
    I1, J1 = np.meshgrid(i1, j1, indexing="ij")
    I2, J2 = np.meshgrid(i2, j2, indexing="ij")

    # Extract values using advanced indexing
    ft1_values = ftmap1[I1, J1]
    ft2_values = ftmap2[I2, J2]

    # Compare magnitudes and choose
    abs1 = np.abs(ft1_values)
    abs2 = np.abs(ft2_values)

    merged_ftmap = np.where(abs1 >= abs2, ft1_values, ft2_values)

    return merged_ftmap


def coarse_grain_exact(data, coarsening_factor):
    """
    Coarse grain an array using any coarsening factor

    Each bin will contain the integral of the input array covering
    `coarsening_factor` bins.

    This is done by evaluating the difference between the cumulative integral
    of the data at the beginning and end of each bin.

    The i'th bin covers
    `[coarsening_factor * (ii - 0.5), coarsening_factor * (ii + 0.5)]`
    indexed for `1 <= ii < len(data) / coarsening_factor`.

    Parameters
    ==========
    data: array-like
        The data to coarse grain
    coarsening_factor: float
        The factor by which to coarsen the data

    Returns
    =======
    output: array-like
        The coarse-grained data
    """
    from scipy.integrate import cumtrapz

    n_input = len(data)
    first_full_bin_start = coarsening_factor / 2

    x_inputs = np.arange(n_input)
    x_values = np.arange(first_full_bin_start, n_input, coarsening_factor)

    cumulative_y = cumtrapz(data, x_inputs, initial=0)
    y_values = np.interp(x_values, x_inputs, cumulative_y)
    output = np.diff(y_values) / coarsening_factor

    return output


def coarse_grain(data, coarsening_factor):
    """
    Coarse grain a frequency series by an integer factor.

    If the coarsening factor is even, there are coarsening_factor + 1 entries
    in the input data that contribute to each coarse frequency bin, however,
    the first and last contribute only a half to the frequency below and half
    to the frequency above.

    If the coarsening factor is odd, there are no edge effects that have to be
    considered.

    The length of the output is len(data) // coarsening_factor - 1

    If the coarsening factor is not an integer, :code:`coarse_grain_exact` is
    used.

    Parameters
    ==========
    data: array-like
        The data to coarse grain
    coarsening_factor: float
        The factor by which to coarsen the data

    Returns
    =======
    coarsened: array-like
        The coarse-grained data
    """
    if coarsening_factor == 1:
        return data
    elif coarsening_factor % 1 != 0:
        return coarse_grain_exact(data, coarsening_factor)
    elif coarsening_factor % 2:
        data = data[:-1]
    coarsening_factor = int(coarsening_factor)
    coarsened = coarse_grain_naive(
        data=data[coarsening_factor // 2 + 1 : -(coarsening_factor // 2)],
        coarsening_factor=coarsening_factor,
    )
    if not coarsening_factor % 2:
        left_edges = data[coarsening_factor // 2 :: coarsening_factor][:-1]
        right_edges = data[int(coarsening_factor * 1.5) :: coarsening_factor]
        coarsened += (left_edges - right_edges) / 2 / coarsening_factor
    return coarsened


def coarse_grain_naive(data, coarsening_factor):
    """
    Naive implementation of a coarse graining factor that ignores edge effects.

    This is equivalent to the process performed for a Welch average

    Parameters
    ==========
    data: array-like
        The data to coarse grain
    coarsening_factor: int
        The factor by which to coarsen the data

    Returns
    =======
    coarsened:array-like
        The coarse-grained data
    """
    coarsening_factor = int(coarsening_factor)
    n_remove = len(data) % coarsening_factor
    if n_remove > 0:
        data = data[:-n_remove]
    coarsened = np.mean(data.reshape(-1, coarsening_factor), axis=-1)
    return coarsened


def running_mean(data, coarsening_factor=1, axis=-1):
    """
    Compute the running mean of an array, this uses the default axis of numpy
    cumsum.

    Parameters
    ----------
    data: array-like
        Array of size M to be average
    coarsening_factor: int
        Number of segments to average, default=1
    axis:
        Axis to apply the mean over, default=-1

    Returns
    -------
    array-like: the averaged array of size M - coarsening factor
    """
    coarsening_factor = int(coarsening_factor)
    if axis != -1:
        data = np.swapaxes(axis, -1)
    cumsum = np.cumsum(np.insert(data, 0, 0))
    return (
        np.swapaxes(cumsum[coarsening_factor:] - cumsum[:-coarsening_factor], axis, -1)
        / coarsening_factor
    )


def coarse_grain_spectrogram(
    spectrogram,
    delta_t=None,
    delta_f=None,
    time_method="naive",
    frequency_method="full",
):
    """
    Coarsen a spectrogram in time and/or frequency, e.g., Welch averaging /
    coarse-graining

    The coarsening methods are either:
      - naive: this is equivalent to a Welch average
      - full: the full coarse-grain method
      - running_mean:

    Parameters
    ==========
    spectrogram: gwpy.spectrogram.Spectrogram
        Spectrogram object to be coarsened
    delta_t: float
        Output time spacing
    delta_f: float
        Output frequency spacing
    time_method: str
        Should be one of the coarsening methods listed above
    frequency_method: str
        Should be one of the coarsening methods listed above

    Returns
    =======
    output: gwpy.spectrogram.Spectrogram
    """
    from gwpy.spectrogram import Spectrogram

    methods = dict(
        naive=coarse_grain_naive,
        full=coarse_grain,
        running_mean=running_mean,
    )

    value = spectrogram.value

    if delta_t is not None:
        factor = delta_t / spectrogram.dt.value
        func = methods[time_method]
        value = np.apply_along_axis(func, axis=0, arr=value, coarsening_factor=factor)
        coarse_times = func(spectrogram.times.value, coarsening_factor=factor)
        coarse_times += spectrogram.times.value[0] - coarse_times[0]
    else:
        coarse_times = spectrogram.times

    if delta_f is not None:
        factor = delta_f / spectrogram.df.value
        func = methods[frequency_method]
        value = np.apply_along_axis(func, axis=1, arr=value, coarsening_factor=factor)
        coarse_frequencies = func(
            spectrogram.frequencies.value, coarsening_factor=factor
        )
    else:
        coarse_frequencies = spectrogram.frequencies

    output = Spectrogram(value, times=coarse_times, frequencies=coarse_frequencies)
    return output
