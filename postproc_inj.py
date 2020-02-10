#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Nov  8 09:26:52 2019

@author: amacquet
"""

import os


import numpy as np
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt

from postprocessing import extract_trigger, efficiency, html

print('Running pystampas INJ post-processing...')

# Select results folder
go = False
while go == False:
    results_folder = input('Select results directory ')
    if os.path.exists(results_folder):
        go = True
    else:
        print(results_folder + ' not found.')

# Select ifo pair
go = False
while go == False:
    ifos = input('Select ifo pair (H1L1 / V1H1 / L1V1) ')
    if os.path.exists(results_folder + '/' + ifos):
        go = True
    else:
        print(results_folder + '/' + ifos + ' not found.')

# Extract triggers

skip = input('Skip extract triggers (y/n) ? ')
if skip == 'y' or skip == 'yes' or skip == True:
    skip = True
else:
    extract_trigger.extract(results_folder, 'INJ', ifos)

# Efficiency estimation

thr = input('Select statistic threshold ')
thr = float(thr)

report_folder = 'report/' + results_folder
os.makedirs(report_folder, exist_ok=True)
efficiency.estimate_efficiency(results_folder, report_folder, ifos, thr)

# Generate html pages
#html_folder = 'html'
#os.makedirs(html_folder, exist_ok=True)
#html.generate_html_bkg(report_folder)
#os.popen('cp -r ' + report_folder + ' ' + html_folder)

























