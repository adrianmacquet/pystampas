#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Jun 21 12:46:32 2019

@author: amacquet
"""
import yaml
import os

def read_params(analysis_type, waveform=None):

    cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
    with open(cfg_file, 'r') as fp:
        cfg = yaml.load(fp, Loader=yaml.FullLoader)

    analysis_file = os.getcwd() + '/analysis.yml'
    with open(analysis_file, 'r') as f :
        analysis = yaml.load(f, Loader=yaml.FullLoader)

    if analysis_type == 'preproc':

        params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['PREPROC']
        with open(params_file, 'r') as f :
            p = yaml.load(f, Loader=yaml.FullLoader)

    elif analysis_type == 'background':
        params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['BKG']
        with open(params_file, 'r') as f :
            p = yaml.load(f, Loader=yaml.FullLoader)

    elif analysis_type == 'injections':
        params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['INJ']
        with open(params_file, 'r') as f :
            p = yaml.load(f, Loader=yaml.FullLoader)

    elif analysis_type == 'tuning':
        params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/tuning.yml'
        with open(params_file, 'r') as f :
            p = yaml.load(f, Loader=yaml.FullLoader)

    if waveform != None:
        inj_file = cfg['WVF_FOLDER'] + '/' + waveform + '.yml'
        with open(inj_file, 'r') as f:
            inj_params = yaml.load(f, Loader=yaml.FullLoader)
        return cfg, analysis, p, inj_params

    return cfg, analysis, p

