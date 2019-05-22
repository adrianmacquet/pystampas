#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Apr 11 12:15:51 2019

@author: amacquet

Contains functions that create dag files
"""
from pystampas import windows
import yaml, os

    

def dag_preproc():
    """Creates the preprocessing dag file.
    """

    # Read parameters
    cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
    with open(cfg_file, 'r') as fp:
        cfg = yaml.load(fp, Loader=yaml.FullLoader)
    
    params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['PREPROC']
    with open(params_file, 'r') as f :
        p = yaml.load(f, Loader=yaml.FullLoader)
    
    analysis_file = os.getcwd() + '/' + cfg['ANALYSIS_FILE']
    with open(analysis_file, 'r') as f :
        analysis = yaml.load(f, Loader=yaml.FullLoader)
    
    det = analysis['DET']
    
    
    # check preproc params    
    
    
    # Create windows file from segments    
    
    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + det + '.txt'
    segments_file = os.getcwd() + '/' + cfg['DIRECTORIES']['SEGMENTS_DIR'] + '/segments-' + det + '.txt'
    wins = windows.windows_from_segments(segments_file, win_file, p, start = analysis['START'], stop = analysis['STOP'])
    N_win = len(wins)
    
    # Create logs and results subdirectories
    
        
    # Create and write the dag file : 1 job = JOB_SIZE windows to preprocess
    jobId = 1
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stamp_as_preproc.dag'
    with open(dag_file,'w') as f:
        wstart = 0
        wstop = -1
        while wstop < N_win :
            wstop = min(wstop + p['JOB_SIZE'], N_win)

            print(wstop,N_win)
            f.write('JOB '+ str(jobId) + ' dag/stamp_as_preproc.sub \n')
            f.write('RETRY ' + str(jobId) + ' 1 \n')
            f.write('VARS '+ str(jobId) + ' ')
            f.write('CMD=\"--dag_preproc_job\" ')
            f.write('DET=\"' + str(det) + '\" ')
            f.write('WSTART=\"' + str(wstart) + '\" ')
            f.write('WSTOP=\"' + str(wstop) + '\" ')
            f.write('\n \n')
            jobId = jobId + 1
            wstart = wstop + 1
    
    print('Dag file created : ' + dag_file + '\n')
    
def dag_stage1():
    """Creates the stage1 dag file.
    """

    # Read parameters
    cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
    with open(cfg_file, 'r') as fp:
        cfg = yaml.load(fp, Loader=yaml.FullLoader)
    
    params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['STAGE1']
    with open(params_file, 'r') as f :
        p = yaml.load(f, Loader=yaml.FullLoader)
    
    analysis_file = os.getcwd() + '/' + cfg['ANALYSIS_FILE']
    with open(analysis_file, 'r') as f :
        analysis = yaml.load(f, Loader=yaml.FullLoader)
    
    det = analysis['DET']
        
    # Create windows file from segments    
    
    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + det + '.txt'
    segments_file = os.getcwd() + '/' + cfg['DIRECTORIES']['SEGMENTS_DIR'] + '/segments-' + det + '.txt'
    wins = windows.windows_from_segments(segments_file, win_file, p, start = analysis['START'], stop = analysis['STOP'])
    N_win = len(wins)
    
    # Create and write the dag file : 1 job = JOB_SIZE windows to process
    jobId = 1
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stamp_as_stage1.dag'
    with open(dag_file,'w') as f:
        wstart = 0
        wstop = -1
        while wstop < N_win :
            wstop = min(wstop + p['JOB_SIZE'], N_win)

            print(wstop,N_win)
            f.write('JOB '+ str(jobId) + ' dag/stamp_as_stage1.sub \n')
            f.write('RETRY ' + str(jobId) + ' 1 \n')
            f.write('VARS '+ str(jobId) + ' ')
            f.write('CMD=\"--dag_stage1_job\" ')
            f.write('DET=\"' + str(det) + '\" ')
            f.write('WSTART=\"' + str(wstart) + '\" ')
            f.write('WSTOP=\"' + str(wstop) + '\" ')
            f.write('\n \n')
            jobId = jobId + 1
            wstart = wstop + 1
    
    print('Dag file created : ' + dag_file + '\n')

    
def dag_bkg():
    """Creates the bkg dag file.
    """

    # Read parameters
    cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
    with open(cfg_file, 'r') as fp:
        cfg = yaml.load(fp, Loader=yaml.FullLoader)
    
    params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['BKG']
    with open(params_file, 'r') as f :
        p = yaml.load(f, Loader=yaml.FullLoader)
    
    analysis_file = os.getcwd() + '/' + cfg['ANALYSIS_FILE']
    with open(analysis_file, 'r') as f :
        analysis = yaml.load(f, Loader=yaml.FullLoader)
    
    start_lag = p['START_LAG']
    stop_lag = p['STOP_LAG']
    det = analysis['DET']
    
    # TODO : Generate segment file (intersection of both ifos segments)
    
    # Create windows file from segments, accounting for overlap
    
    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + det[0] + det[1] + '.txt' # ex :dag/windows-H1L1.txt
    segment_file = os.getcwd() + '/' + cfg['DIRECTORIES']['SEGMENTS_DIR'] + '/segments-' + det[0] + det[1] + '.txt' # ex : segments/segments-H1L1.txt
    wins = windows.windows_from_segments(segment_file, win_file, p, start = analysis['START'], stop = analysis['STOP'])
    N_win = len(wins)
    
    print('Windows file created : ' + win_file + '.\n' + str(len(wins)) + ' window(s) to process.')
    
    # Create and write the dag file : 1 job = JOB_SIZE windows to process and one lag
    jobId = 1
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stamp_as_stage1.dag'
    with open(dag_file,'w') as f:
        for lag in range(start_lag, stop_lag + 1):
            wstart = 0
            wstop = -1
            while wstop < N_win :
                wstop = min(wstop + p['JOB_SIZE'], N_win)

                f.write('JOB '+ str(jobId) + ' dag/stamp_as_stage1.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--dag_bkg_job\" ')
                f.write('LAG=\"' + str(lag) + '\" ')
                f.write('WSTART=\"' + str(wstart) + '\" ')
                f.write('WSTOP=\"' + str(wstop) + '\" ')
                f.write('\n \n')
                jobId = jobId + 1
                wstart = wstop + 1
    
    print('Dag file created : ' + dag_file + '.\nDag contains ' + str(jobId) + ' jobs.')
    
    
    
    
    
    
    
    

    
