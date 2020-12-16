#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Script for running post-processing.
"""

import os
import sys

import yaml

from postproc_bkg import run_background_postprocessing
from postproc_inj import run_injections_postprocessing
from postproc_stage1 import run_stage1_postprocessing
from postproc_zerolag import run_zerolag_postprocessing

print('\n-- PySTAMPAS postprocessing --\n')

print('Remember to edit the vetos configuration file postprocessing/vetos.yml if necessary.\n')

# Get inputs
analysis_type = input('Select the type of analysis (STAGE1 / BKG / INJ / ZL) : ')
if analysis_type not in ['STAGE1', 'BKG', 'INJ', 'ZL']:
    print('Unknown analysis type ' + analysis_type + '. Please select between\
STAGE1 / BKG / INJ / ZL.')
    sys.exit(1)

ifos = input('Select detector pair (format H1L1/V1H1...) : ')
ifo1 = ifos[:2]
ifo2 = ifos[2:]
ifo_list = ['H1', 'H2', 'L1', 'V1', 'K1', 'G1']
if (ifo1 not in ifo_list) or (ifo2 not in ifo_list) :
    print('Unknown detector pair. Known detectors are H1, H2, L1 and V1.')
    print('Expected input format : H1L1/V1H1/L1V1...')
    sys.exit(1)

with open('analysis.yml', 'r') as f:
    analysis = yaml.load(f, Loader=yaml.FullLoader)

default_html = '/home/' + os.environ['USER'] + '/public_html/PySTAMPAS/' +  \
os.path.split(os.getcwd())[-1]
html_dir = analysis.get('HTML_DIR', default_html)

# Centralize all informations about the project into one file
with open('meta.yml', 'r') as f:
    meta = yaml.load(f, Loader=yaml.FullLoader)

analysis['DETECTORS'] = ifos
analysis['USER'] = meta['USER']
analysis['PIPELINE VERSION'] = meta['PIPELINE VERSION']
analysis['PROJECT DIRECTORY'] = os.getcwd()

with open('report/dag_infos.yml', 'w') as f:
    yaml.dump(analysis, f, sort_keys=False)

# Copy parameter files into report directory
os.popen('cp -r params/ report/' )
os.popen('cp postprocessing/vetos.yml report/params')

# Run main postprocessing script
if analysis_type == 'BKG':
    run_background_postprocessing(ifos, html_dir)

elif analysis_type == 'INJ':
    run_injections_postprocessing(ifos, html_dir)

elif analysis_type == 'STAGE1' :
    run_stage1_postprocessing(ifos, html_dir)

elif analysis_type == 'ZL' :
    run_zerolag_postprocessing(ifos, html_dir)

print('\nPost-processing done. Results are located in : ' + html_dir + '.\n')