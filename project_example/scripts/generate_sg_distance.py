#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Converts a waveform file formated in 3 columns (t, h+, hx) to a 2-column file (hp, hx).
"""

import os
import sys
import yaml

import numpy as np

waveforms = ['sg150', 'sg200', 'sg250', 'sg300', 'sgB', 'sgC']
distance = (sys.argv[1])

for wvf in waveforms:
    print('Set distance for ' + wvf + ' to ' + str(distance) + ' Mpc.')
    dic = yaml.load(open(os.environ['STAMPASDIR'] + '/waveforms/' + wvf + '.yml', 'r'))
    dic['DISTANCE'] = distance

    with open(os.environ['STAMPASDIR'] + '/waveforms/' + wvf + '.yml', 'w') as f:
        yaml.dump(dic, f)


