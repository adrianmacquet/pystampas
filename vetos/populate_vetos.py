#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Oct 18 16:47:11 2021

@author: amacquet
"""

import os
import argparse
from gwpy.segments import DataQualityDict

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('file', type=str, help='Path to veto definer file')

    args=parser.parse_args()

    return args

args = parse_input()

veto_definer_file = args.file
print('Query segments database for veto definer file ' + veto_definer_file)
print('This may take a while...')
vetos = DataQualityDict.from_veto_definer_file(veto_definer_file)
try:
    vetos.populate()
except RuntimeError as e:
    print(e)
    print('Init proxy to access the database.')
    
filename = veto_definer_file + '.h5'
if os.path.exists(filename):
    os.remove(filename)
vetos.write(filename)