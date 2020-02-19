#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Oct 18 13:53:55 2019

@author: amacquet
"""

import numpy as np
import matplotlib.pyplot as plt
from gwpy.spectrogram import Spectrogram

ftmap = Spectrogram.read('/home/amacquet/preprocH1.h5')
ftmap.abs().plot(vmin=0, vmax=5)