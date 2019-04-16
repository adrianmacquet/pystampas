#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr  9 11:00:58 2019

@author: amacquet
"""
from gwpy.spectrogram import Spectrogram


def copySpectrogram(spec, data):
    """
    Returns a Spectrogram with the same metadata than spec and filled with data
    """
    return Spectrogram(data, unit = spec.unit, t0 = spec.t0, dt = spec.dt, f0 = spec.f0, df = spec.df, times = spec.times, frequencies=spec.frequencies,name=spec.name, channel=spec.channel)


