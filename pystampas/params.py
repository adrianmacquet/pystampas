#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Load and check parameters.
"""

import os

import yaml

# Comment ok

def read_params(analysis_type):
    """Read parameter file for a given type of analysis.

    Parameters
    ----------
    analysis_type : str
        Type of analysis (preproc/bkg/inj).
    Return
    ------
    full_params : dict
        A dictionary containing all the relevant parameters for the analysis.
    """

    cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
    with open(cfg_file, 'r') as fp:
        cfg = yaml.load(fp, Loader=yaml.FullLoader)

    analysis_file = 'analysis.yml'
    if os.path.exists(analysis_file):
        with open(analysis_file, 'r') as f :
            analysis = yaml.load(f, Loader=yaml.FullLoader)
    else:
        print('Warning : analysis.yml not found')
        analysis = {}
    if analysis_type == 'preproc':
        params_file = 'params/bkg.yml'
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
    
    elif analysis_type == 'seedtrack':
        params_file = 'params/seedtrack.yml'
        p = read_yaml(params_file)

    p.update(analysis)
    p.update(cfg)
    full_params = p
    return full_params

def read_inj_params(waveform):
    """Reads parameters for the specified waveform.

    Parameters
    ----------
    waveform : str
        Name of the waveform.
    Returns
    -------
    waveform_params : dict
        Dictionary containing informations about the waveform.
    """

    cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
    with open(cfg_file, 'r') as fp:
        cfg = yaml.load(fp, Loader=yaml.FullLoader)

    inj_file = os.environ.get("STAMPASDIR") + '/' + cfg['WVF_FOLDER'] + '/' + waveform + '.yml'
    with open(inj_file, 'r') as f:
        waveform_params = yaml.load(f, Loader=yaml.FullLoader)

    return waveform_params


def read_yaml(fname):
    """Read a yaml file and export it into a dictionary.
    Parameters
    ----------
    fname : str
        Path to yaml file.

    Returns
    -------
    dic : dict
        Dictionary built from the yaml file.
    """

    with open(fname, 'r') as f:
        dic = yaml.load(f, Loader=yaml.FullLoader)

    return dic

#TODO implement check parameters
def check_preproc_params(p):

    return True


def check_bkg_params(p):

    return True

def check_inj_params(p):

    return True








