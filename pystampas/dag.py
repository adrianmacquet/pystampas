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
    

def dag_bkg():
    """Creates the background dag file.
    """
    
    # Read parameters
    
    cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
    with open(cfg_file, 'r') as fp:
        cfg = yaml.load(fp, Loader=yaml.FullLoader)
    
    params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['BKG']
    with open(params_file, 'r') as f :
        p = yaml.load(f, Loader=yaml.FullLoader)
    
    # Create windows file from segments
    # Note : use the same segments file for bkg and preproc
    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + p['DET'][0] + p['DET'][1] + '.txt'
    N_win = windows.windows_from_segments(p['SEGMENTS_FILE'], win_file, p)[0]    
    
    # Create and write the dag file
    jobId = 1
    dag_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/stamp_as_preproc.dag'
    with open(dag_file,'w') as f:
        for det in p['DET']:
            wstart = 0
            wstop = min(p['JOB_SIZE'], N_win)
            while wstop < N_win :
                f.write('JOB '+ str(jobId) + ' dag/stamp_as_preproc.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + '\n')
                f.write('CMD=\"python3 stdag_preproc_job\" ')
                f.write('DET=\"' + str(det) + '\" ')
                f.write('WSTART=\"' + str(wstart) + '\" ')
                f.write('WSTOP=\"' + str(wstop) + '\" ')
                f.write('\n \n')
                
                jobId = jobId + 1
                wstart = wstop
                wstop = min(wstop + p['JOB_SIZE'], N_win)
    
    print('Dag file created : ' + dag_file + '\n')
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    

    
