#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jul  9 13:37:58 2020

@author: amacquet
"""

from postproc_bkg import run_background_postprocessing
from postproc_inj import run_injections_postprocessing
from postproc_stage1 import run_stage1_postprocessing

print('Running PySTAMPAS postprocessing...')

analysis = input('Select the type of analysis : STAGE1, BKG or INJ')

if analysis == 'BKG':
    run_background_postprocessing()

elif analysis == 'INJ':
    run_injections_postprocessing()

elif analysis == 'STAGE1' :
    run_stage1_postprocessing()

else:
    print('Wrong analysis type')
    exit(1)
