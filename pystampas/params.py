#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Jun 21 12:46:32 2019

@author: amacquet

Manages parameters files (loading, checks ...)
"""
import os

import yaml

def read_params(analysis_type):
    """Reads the parameter file for the specified analysis (preproc, bkg or inj), checks if they
    are consistent, reads the config and analysis files and returns the whole as a dictionary.
    """
    cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
    with open(cfg_file, 'r') as fp:
        cfg = yaml.load(fp, Loader=yaml.FullLoader)

    analysis_file = 'analysis.yml'
    with open(analysis_file, 'r') as f :
        analysis = yaml.load(f, Loader=yaml.FullLoader)

    if analysis_type == 'preproc':
        params_file = 'params/preproc.yml'
        p = read_yaml(params_file)

        check_preproc_params(p)

    elif analysis_type == 'bkg':
        params_file = 'params/bkg.yml'
        p = read_yaml(params_file)

        check_bkg_params(p)

    elif analysis_type == 'inj':
        params_file = 'params/inj.yml'
        p = read_yaml(params_file)

        check_inj_params(p)

    elif analysis_type == 'postproc':
        params_file = 'params/postproc.yml'
        p = read_yaml(params_file)


    full_params = {**p, **analysis, **cfg}

    return full_params

def read_inj_params(waveform):
    """Reads parameters for the specified waveform."""

    cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
    with open(cfg_file, 'r') as fp:
        cfg = yaml.load(fp, Loader=yaml.FullLoader)

    inj_file = os.environ.get("STAMPASDIR") + '/' + cfg['WVF_FOLDER'] + '/' + waveform + '.yml'
    with open(inj_file, 'r') as f:
        inj_params = yaml.load(f, Loader=yaml.FullLoader)

    return inj_params


def read_yaml(fname):
    """Generic function to read yaml files."""

    with open(fname, 'r') as f:
        dic = yaml.load(f, Loader=yaml.FullLoader)

    return dic

def check_preproc_params(p):

    return True


def check_bkg_params(p):

    return True

def check_inj_params(p):

    return True

import numpy as np







