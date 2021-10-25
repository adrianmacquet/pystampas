#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Oct 18 16:47:11 2021

@author: amacquet
"""

import os
import yaml
import sys
import argparse
from gwpy.segments import DataQualityDict

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('run', type=str, help='Run')
    parser.add_argument('calibration', type=str, help='Calibration')

    args=parser.parse_args()

    return args

args = parse_input()
run = args.run
calibration = args.calibration
# Open config file
with open(os.environ['STAMPASDIR'] + '/config/run.yml') as f:
    runs_cfg = yaml.load(f, Loader=yaml.FullLoader) 

try:
    run_cfg = runs_cfg[run]
except KeyError:
    print('No configuration found for run ' + run + '.')
    print('Check config file pystampas/config/run.yml')
    sys.exit(1)

try:
    calib_cfg = run_cfg[calibration]
except KeyError:
    print('No configuration found for calibration ' + calibration + '.')
    print('Check config file pystampas/config/run.yml')
    sys.exit(1)

veto_definer_file = 'veto-definitions/' + calib_cfg['VETO_DEFINER']
print('Query segments database for veto definer file ' + veto_definer_file)
print('This may take a while...')
vetos = DataQualityDict.from_veto_definer_file(veto_definer_file)
try:
    vetos.populate()
except RuntimeError as e:
    print(e)
    print('Init proxy to access the database.')
    
filename = veto_definer_file + '_populated.h5'
os.remove(filename)
vetos.write(filename)