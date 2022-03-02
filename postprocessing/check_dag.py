#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Feb 11 15:36:41 2022

@author: amacquet
"""

import os
import sys
import argparse

import pprint

from pystampas.params import read_yaml

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('dag', type=str, help='Path to dag file')

    args=parser.parse_args()

    return args

args = parse_input()


if not os.path.exists(args.dag):
    print(args.dag + ' not found.')
    sys.exit(1)
    
dag_metrics = args.dag + '.metrics'
metrics = read_yaml(dag_metrics)

print('Dag metrics:\n')
pp = pprint.PrettyPrinter(depth=4)
pp.pprint(metrics)

# Checks

if metrics['jobs_failed'] > 0 or metrics['jobs'] != metrics['jobs_succeeded']:
    print('Some jobs failed. The output of the dag is incomplete. You should \
consult the logs and re-run the rescue dag before going further.')

