#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jul  9 13:37:58 2020

@author: amacquet
"""

import yaml

from postproc_bkg import run_background_postprocessing
from postproc_inj import run_injections_postprocessing
from postproc_stage1 import run_stage1_postprocessing

print('Running PySTAMPAS postprocessing...')

ifos = input('Select ifo pair (H1L1 / V1H1 / L1V1) ')
if ifos not in ['H1L1', 'L1H1', 'H1V1', 'V1H1', 'V1L1', 'L1V1']:
    print('Unknown detector pair')
    exit(1)

analysis_type = input('Select the type of analysis (STAGE1 / BKG / INJ) : ')

print('Copying dag information into report/')

with open('analysis.yml', 'r') as f:
    analysis = yaml.load(f, Loader=yaml.FullLoader)

with open('meta.yml', 'r') as f:
    meta = yaml.load(f, Loader=yaml.FullLoader)

dag_infos = {**analysis, **meta}
with open('report/dag_infos.yml', 'w') as f:
    yaml.dump(dag_infos, f)


if analysis_type == 'BKG':
    run_background_postprocessing(ifos)

elif analysis_type == 'INJ':
    run_injections_postprocessing(ifos)

elif analysis_type == 'STAGE1' :
    run_stage1_postprocessing(ifos)

else:
    print('Wrong analysis type')
    exit(1)




print('Post-processing done.')
