#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Script to generate analysis segments.

Informations regarding science flags, veto definer files, veto categories to use, etc should
be defined in a run parameters file (by default params/run.yml).

Arguments
---------
run : str
    Run name (e.g O3)
t_start : float
    GPS start time.
t_end : float
    GPS end time.
runFile : str
    Path to run parameters file (e.g params/run.yml).
--ifos : [str]
    List of detectors to ude (e.g --ifos H1 L1). Segments for from each detector are intersected.
--calibration : [str]
    Calibration to use for each detector (in the same order than --ifos, e.g --calibration C00 C00).
--outputFile : str
    Path to output segments file. Default is segments/segments-ifos.txt
--minDur : float
    Minimal duration of a segment [s]
"""

import argparse

from pystampas.segments import generate_intersected_segments

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('run', type=str)
    parser.add_argument('t_start', type=float)
    parser.add_argument('t_end', type=float)
    parser.add_argument('paramsFile', type=str, help="params/run.yml")

    parser.add_argument('--ifos', type=str, nargs='+')
    parser.add_argument('--calibration', type=str, nargs='+')
    parser.add_argument('--outputFile', type=str, default=None)
    parser.add_argument('--minDur', type=float, default=None)

    args=parser.parse_args()

    return args

args = parse_input()

if len(args.calibration) < len(args.ifos):
    print('Error: please specify calibration to use for each detector \
of the array.')
    exit(1)

generate_intersected_segments(args.paramsFile, args.run, args.ifos, \
                              args.calibration, args.t_start, args.t_end, \
                                  args.outputFile, min_dur=args.minDur)
