#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Oct 12 13:41:33 2020

@author: amacquet
"""

import sys

import yaml
import numpy as np

from pystampas.utils import compute_hrss, compute_energy

group = sys.argv[1]
waveform = sys.argv[2]

waveforms_dic = yaml.load(open('/home/amacquet/PyStampas/dic.yml', 'r'), Loader=yaml.FullLoader)

fname = 'waveforms/' + waveform + 'test.yml'
dic =  {k.upper(): v for k, v in waveforms_dic[group][waveform].items()}
dic['TYPE'] = 'file'
dic['DATA'] = 'data/' + waveform + '.dat'

# Check hrss and energy values

data = np.loadtxt('waveforms/' + dic['DATA'])
hrss = compute_hrss(data, 4096)
energy = compute_energy(data, 4096, dic['DISTANCE'])

print('hrss reported in dictionary : ' + format(dic['HRSS'], '.2e') + '.')
print('hrss computed from data : ' + format(hrss, '.2e') + '.\n')

print('Energy reported in dictionary : ' + format(dic['ENERGY'], '.2e') + '.')
print('Eneergy computed from data : ' + format(energy, '.2e') + '.\n')

with open(fname, 'w') as f:
    yaml.dump(dic, f)

