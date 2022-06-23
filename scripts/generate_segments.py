#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jun 23 14:21:52 2022

@author: amacquet
"""

import argparse

from pystampas.segments import generate_intersected_segments

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('run', type=str)
    parser.add_argument('t_start', type=float)
    parser.add_argument('t_end', type=float)
    parser.add_argument('paramsFile', type=str)

    parser.add_argument('--ifos', type=str, nargs='+')
    parser.add_argument('--calibration', type=str, nargs='+')
    parser.add_argument('--outputFile', type=str, default=None)

    args=parser.parse_args()

    return args

args = parse_input()
generate_intersected_segments(args.paramsFile, args.run, args.ifos, \
                              args.calibration, args.t_start, args.t_end, \
                                  args.output_file)
