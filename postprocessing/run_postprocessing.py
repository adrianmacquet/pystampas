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
from generate_html import set_html_dir

print('Running PySTAMPAS postprocessing...\n')

# Get inputs
analysis_type = input('Select the type of analysis (STAGE1 / BKG / INJ / ZL) : ')
if analysis_type not in ['STAGE1', 'BKG', 'INJ', 'ZL']:
    print('Unknown analysis type.')
    sys.exit(1)

ifos = input('Select detector pair (between H1/H2/L1/V1) : ')
ifo1 = ifos[:2]
ifo2 = ifos[2:]
ifo_list = ['H1', 'H2', 'L1', 'V1', 'K1', 'G1']
if (ifo1 not in ifo_list) or (ifo2 not in ifo_list) :
    print('Unknown detector pair. Known detectors are H1, H2, L1 and V1.')
    sys.exit(1)

default_html_dir = '/home/' + os.environ['USER'] + '/public_html/PySTAMPAS/' + \
                    os.path.split(os.getcwd())[1]
html_dir = input('Select html directory (default ' + default_html_dir +') : ')
if html_dir == '':
    html_dir = default_html_dir
os.makedirs(html_dir, exist_ok=True)

set_html_dir(html_dir, ifos)

# Copy dag informations into report directory
with open('analysis.yml', 'r') as f:
    analysis = yaml.load(f, Loader=yaml.FullLoader)

with open('meta.yml', 'r') as f:
    meta = yaml.load(f, Loader=yaml.FullLoader)

analysis['DETECTORS'] = ifos
analysis['USER'] = meta['USER']
analysis['PIPELINE VERSION'] = meta['PIPELINE VERSION']
with open('report/dag_infos.yml', 'w') as f:
    yaml.dump(analysis, f, sort_keys=False)

# Copy parameter files into report directory
os.popen('cp -r params/ report/' )

# Run postprocessing
if analysis_type == 'BKG':
    run_background_postprocessing(ifos, html_dir)

elif analysis_type == 'INJ':
    run_injections_postprocessing(ifos, html_dir)

elif analysis_type == 'STAGE1' :
    run_stage1_postprocessing(ifos, html_dir)

elif analysis_type == 'ZL' :
    run_zerolag_postprocessing(ifos, html_dir)


print('Post-processing done. Results are located in : ' + html_dir + '.')
