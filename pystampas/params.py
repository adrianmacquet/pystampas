#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Jun 21 12:46:32 2019

@author: amacquet
"""
import os
import sys

import yaml

def read_params(analysis_type, waveform=None):

    cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
    with open(cfg_file, 'r') as fp:
        cfg = yaml.load(fp, Loader=yaml.FullLoader)

    analysis_file = os.getcwd() + '/analysis.yml'
    with open(analysis_file, 'r') as f :
        analysis = yaml.load(f, Loader=yaml.FullLoader)

    if analysis_type == 'preproc':

        params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['PREPROC']
        default_file = os.environ['STAMPASDIR'] + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['PREPROC']
        with open(params_file, 'r') as f :
            p = yaml.load(f, Loader=yaml.FullLoader)
        with open(default_file, 'r') as f :
            default = yaml.load(f, Loader=yaml.FullLoader)
        check_params(p, default)

    elif analysis_type == 'stage1':
        params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['STAGE1']
        default_file = os.environ['STAMPASDIR'] + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['STAGE1']
        with open(params_file, 'r') as f :
            p = yaml.load(f, Loader=yaml.FullLoader)
        with open(default_file, 'r') as f :
            default = yaml.load(f, Loader=yaml.FullLoader)
        check_params(p, default)

    elif analysis_type == 'stage2':
        params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['STAGE2']
        default_file = os.environ['STAMPASDIR'] + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['STAGE2']
        with open(params_file, 'r') as f :
            p = yaml.load(f, Loader=yaml.FullLoader)
        with open(default_file, 'r') as f :
            default = yaml.load(f, Loader=yaml.FullLoader)
        check_params(p, default)


    elif analysis_type == 'background':
        params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['BKG']
        default_file = os.environ['STAMPASDIR'] + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['BKG']
        with open(params_file, 'r') as f :
            p = yaml.load(f, Loader=yaml.FullLoader)
        with open(default_file, 'r') as f :
            default = yaml.load(f, Loader=yaml.FullLoader)
        check_params(p, default)

    elif analysis_type == 'injections':
        params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['INJ']
        default_file = os.environ['STAMPASDIR'] + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['INJ']
        with open(params_file, 'r') as f :
            p = yaml.load(f, Loader=yaml.FullLoader)
        with open(default_file, 'r') as f :
            default = yaml.load(f, Loader=yaml.FullLoader)
        check_params(p, default)

        wvf_file = 'waveforms.txt'
        #with open(wvf_file, 'r') as f:
        #    wvf_dic = yaml.load(wvf_file, Loader=yaml.FullLoader)

        #return cfg, analysis, p
#    elif analysis_type == 'tuning':
#        params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/tuning.yml'
#        with open(params_file, 'r') as f :
#            p = yaml.load(f, Loader=yaml.FullLoader)

    if waveform != None:
        inj_file = cfg['WVF_FOLDER'] + '/' + waveform + '.yml'
        with open(inj_file, 'r') as f:
            inj_params = yaml.load(f, Loader=yaml.FullLoader)
        return cfg, analysis, p, inj_params

    return cfg, analysis, p

def read_inj_params(waveform):

    cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
    with open(cfg_file, 'r') as fp:
        cfg = yaml.load(fp, Loader=yaml.FullLoader)

    inj_file = cfg['WVF_FOLDER'] + '/' + waveform + '.yml'
    with open(inj_file, 'r') as f:
        inj_params = yaml.load(f, Loader=yaml.FullLoader)

    return inj_params


def read_yaml(fname):

    with open(fname, 'r') as f:
        dic = yaml.load(f, Loader=yaml.FullLoader)

    return dic

def check_params(params, default):

    params_ok = True
    for key, value in default.items():
        if key in params.keys():
            if type(value) != type(params[key]):
                print('Error in the parameters file : ' + key + ' has type ' + \
                      str(type(params[key])) + ' instead of ' + str(type(value)) + '.')
                params_ok = False
        else :
            print('Error in the parameters file : ' + key + ' is not defined.')
            params_ok = False

    if params_ok == True:
        print('parameters checked successfuly')
        return
    else:
        print('One or more parameters are wrong. Please check the parameters file')
        sys.exit(1)












