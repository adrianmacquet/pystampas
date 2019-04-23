#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Apr 11 12:15:51 2019

@author: amacquet

Contains functions that create dag files
"""
from pystampas import windows
import yaml, os

    

def dag_preproc(start, stop):
    """Creates the preprocessing dag file.
    
    Parameters
    ----------
    start : `float`
        beggining of the analysis
    stop : `float`
        end of the analysis
    p    :
        a parameters object
    """

    # Read parameters
    cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
    with open(cfg_file, 'r') as fp:
        cfg = yaml.load(fp)
    
    params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['PREPROC']
    with open(params_file, 'r') as f :
        p = yaml.load(f)
    
    # check preproc params    
    
    #
    
    # Create windows file from segments
    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + p['DET'][0] + p['DET'][1] + '.txt'
    N_win = windows.windows_from_segments(p['SEGMENTS_FILE'], win_file, p)[0]
    
    print('Windows file created :' + win_file + '.\n')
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
                f.write('CMD=\"dagPreprocJob\" ')
                f.write('DET=\"' + str(det) + '\" ')
                f.write('WSTART=\"' + str(wstart) + '\" ')
                f.write('WSTOP=\"' + str(wstop) + '\" ')
                f.write('\n \n')
                
                jobId = jobId + 1
                wstart = wstop
                wstop = min(wstop + p['JOB_SIZE'], N_win)
    
    print('Dag file created : ' + dag_file)
    

    
    
    
    
    
    
    