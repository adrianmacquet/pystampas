#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Jun  4 13:28:44 2019

@author: amacquet
"""

import hickle
import numpy as np

from gwpy.spectrogram import Spectrogram


class Pixel:
    """Represents a single pixel of a ft-map."""

    def __init__(self, t, f, dt, df, v):
        self.t = t
        self.f = f
        self.dt = dt
        self.df = df
        self.v = v

class PixelMap:
    """Represents a map of pixels from ft-maps with different resolutions."""

    def __init__(self, times, freqs, dt, df, values):

        # times, freq and values : numpy 1d arrays of same length and resp. type 'float', 'float', 'complex'
        # dt and df : numpy 1d array of same length than times, freq and values OR single 'float'
        #TODO add verifications for parameters format

        self.t = times
        self.f = freqs
        self.v = values

        if type(dt) == type(df) == float:
            self.dt = np.full(len(times), dt)
            self.df = np.full(len(times), df)
        else:
            self.dt = dt
            self.df = df

    def append(self, other):
        """Merges two PixelMap"""

        self.t = np.append(self.t, other.t)
        self.f = np.append(self.f, other.f)
        self.dt = np.append(self.dt, other.dt)
        self.df = np.append(self.df, other.df)
        self.v = np.append(self.v, other.v)

    def select(self, index):
        """Returns the PixelMap object that corresponds to this index.
        Parameters
        ----------
        index : 'numpy.ndarray'
            indexes of the pixels to return
        Returns
        ----------
        PixelMap
        """
        # Could be optimized ?
        return PixelMap(self.t[index], self.f[index], self.dt[index], self.df[index], self.v[index])
    def select_pixel(self,index):
        """Returns a Pixel object corresponding to this index.
        Parameters
        ----------
        index : 'int'
            index of the pixel to return
        Returns
        ----------
        Pixel
        """
        # Could be optimized ?
        return Pixel(self.t[index], self.f[index], self.dt[index], self.df[index], self.v[index])

    def delete(self, index):
        """Deletes a specific seed from the SeedMap.
        Parameters
        ----------
        index : 'int' or 'numpy.ndarray'
            index or indexes of seed(s) to remove
        """

        self.t = np.delete(self.t, index)
        self.f = np.delete(self.f, index)
        self.dt = np.delete(self.dt, index)
        self.df = np.delete(self.df, index)
        self.v = np.delete(self.v, index)



    @classmethod
    def concatenate(cls, pixelmap_array):
        """Concatenates several PixelMap into a single one.
        Parameters
        ---------
        pixelmap_array : 'numpy.ndarray'
            array of PixelMap
        """
        res = pixelmap_array[0]
        for pixs in pixelmap_array[1:]:
            res.append(pixs)

        return res

class Cluster:
    """Represents a (single-ifo) cluster.
    A Cluster consists in an array of Pixels plus other informations such are t_start, t_stop,
    fmin, fmax...
    """
    # Could inherit from PixelMap (Cluster is basically a PixelMap + boundaries)
    def __init__(self, seeds):
        self.start = np.min(seeds.t)
        self.stop = np.max(seeds.t + seeds.dt)
        self.fmin = np.min(seeds.f)
        self.fmax = np.max(seeds.f + seeds.df)
        self.dt = np.min(seeds.dt)
        self.df = np.min(seeds.df)
        self.seeds = seeds
        self.nb_pix = len(seeds.t)

    def reconstruct_ftmap(self):
        """Reconstructs a ft-map from that cluster.
        Returns
        ----------
        ft-map : 'gwpy.spectrogram.Spectrogram'
            a Spectrogram object containing the reconstructed ft-map.
        """

        # Build a Spectrogram with the correct parameters
        n_t = int((self.stop - self.start) / self.dt)
        n_f = int((self.fmax - self.fmin) / self.df)

        data = np.zeros((n_t, n_f)) # Check if params are in the right orger
        ft_map = Spectrogram(data, t0=self.start, dt=self.dt, f0=self.fmin, df=self.df, dtype=np.complex)

        # Fill the spectrogram
        for i in range(self.nb_pix):
            start = self.seeds.t[i]
            stop = self.seeds.t[i] + self.seeds.dt[i]
            fmin = self.seeds.f[i]
            fmax = self.seeds.f[i] + self.seeds.df[i]
            value = self.seeds.v[i]

            # Get index of pixels that correspond to that seed
            x_0 = int((start - self.start) / self.dt)
            y_0 = int((fmin - self.fmin) / self.df)
            x_1 = int((stop - self.start) / self.dt)
            y_1 = int((fmax - self.fmin) / self.df)



            ft_map[x_0:x_1,y_0:y_1] = value


        return ft_map

    def save(self, fname):
        hickle.dump(self, fname)

    @classmethod
    def load(cls, fname):
        cl = hickle.load(fname)
        return cl
