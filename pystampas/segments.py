#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Functions to generate and manage analysis segments.
"""
import os
import numpy as np
import yaml
import sys
from gwpy.segments import DataQualityFlag, DataQualityDict


def generate_segments(ifo, run, calibration, min_duration, t_start=None, t_end=None):
    """Generate segments for a (single) given detector, run and calibration.
    Save segments in segments/segments-$ifo.txt
    
    Parameters
    ----------
    ifo : str
        Detector name
    run : str
        Run
    calibration : str
        Calibration
    t_start : float, optional
        GPS start time
    t_end : float, optional
        GPS end time
    min_duration : float, optional
        minimal duration for each segment
    """

    print('Generate segments for')
    print('IFO: ' + ifo)
    print('RUN: ' + run)
    print('CALIBRATION: ' + calibration + '\n')
    
    
    # Open config file run.yml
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

    if t_start == None:
        t_start = run_cfg['START']
    if t_end == None:
        t_end = run_cfg['STOP']
        
    # Get science segments corresponding to the flag defined in run.yml for the given ifo, run and calibration
    i_det = run_cfg['DET'].index(ifo)
    science_flag = calib_cfg['IFOS_SCIENCE_FLAG'][i_det]
    try:
        print('\nQuery science segments from ' + science_flag + '...')
        science_segments = DataQualityFlag.query(science_flag, t_start, t_end)
    except Exception as e:
        print('Error when querying science segments for ifo ' + ifo)
        print(e)
        sys.exit(1)
    print('Livetime of science segments: ' + format(float(science_segments.livetime)/86400, '.2f') + \
        ' days.\n')


    # Get veto definer file
    print('Get CAT1 and CAT4 vetos...')
    
    veto_definer_file = os.environ['STAMPASDIR'] + '/' + calib_cfg['VETO_DEFINER_FILE']
    print('Veto definer file: ' + veto_definer_file)
    try:
        vetos = DataQualityDict.read(veto_definer_file)
    except Exception as e:
        print('Error: impossible to read vetos file ' + veto_definer_file + '.')
        print('Please check that this file exists or generate it with stampas --get_vetos.')
        print(e)
        sys.exit(1)
        
    my_vetos = DataQualityFlag()
    for v in vetos:
        if vetos[v].ifo == ifo and vetos[v].category in [1, 4]:
            my_vetos = my_vetos | vetos[v]
    segments = science_segments - my_vetos
    print('Livetime after CAT1 and CAT4 removal: ' + format(float(segments.livetime)/86400, '.2f') + \
        ' days.')
    
    if min_duration is not None:
        i_short_segments = []
        for i in range(len(segments)):
            dur = segments[i, 1] - segments[i, 0]
            if dur < min_duration:
                i_short_segments.append(i)

        print('Delete ' + str(len(i_short_segments)) + ' which have duration \
less than ' + str(min_duration) + ' s.')
        segments = np.delete(segments, i_short_segments)
    return segments

def generate_intersected_segments(ifos, run, calibration, min_duration, t_start=None, t_end=None, save=True):
    """Generate segments for a given detector network, run and calibration.
    Save segments in segments/segments-$ifos.txt
    
    Parameters
    ----------
    ifos : [str]
        List of detectors
    run : str
        Run
    calibration : str
        Calibration
    t_start : float, optional
        GPS start time
    t_end : float, optional
        GPS end time
    save : bool, optional
        Save segments in file 'segments/segments-ifos.txt'
    """

    print('Generate segments for')
    print('IFOS: ' + ' '.join(ifos))
    print('RUN: ' + run)
    print('CALIBRATION: ' + calibration)
    
    # Open config file
    with open(os.environ['STAMPASDIR'] + '/config/run.yml') as f:
        runs_cfg = yaml.load(f, Loader=yaml.FullLoader) 

    try:
        run_cfg = runs_cfg[run]
    except KeyError:
        print('No configuration found for run ' + run + '.')
        print('Check config file pystampas/config/run.yml')
        sys.exit(1)


    if t_start == None:
        t_start = run_cfg['START']
    if t_end == None:
        t_end = run_cfg['STOP']

    intersected_segments = DataQualityFlag(known=[(t_start, t_end)], active=[(t_start, t_end)])

    for ifo in ifos:
        segments = generate_segments(ifo, run, calibration, min_duration, t_start, t_end)
        
        intersected_segments = intersected_segments & segments

    print('\n Total livetime: ' + format(float(intersected_segments.livetime)/86400, '.2f') +\
          ' days.')

    filename = 'segments/segments-' + ''.join(ifos) + '.txt'
    os.makedirs('segments', exist_ok=True)
    
    if save==True:
        intersected_segments.active.write(filename)
        print('Segments saved in ' + filename + '.')
    else:
        return intersected_segments
