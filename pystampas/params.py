#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import sys
import numpy as np
import yaml

# Comment ok

def read_yaml(fname):
    """Read a yaml file and parse it into a dictionary.
    The 'safe_load' method is used to avoid any code being executed while
    reading the yaml file.
    
    Parameters
    ----------
    fname : str
        Path to yaml file.

    Return
    ------
    dic : dict
        Dictionary built from the yaml file.
    """

    with open(fname, 'r') as f:
        dic = yaml.safe_load(f)

    return dic


def read_params(analysis_type):
    """Read parameter file for a given type of analysis.

    Parameters
    ----------
    analysis_type : str 
        Type of analysis ['preproc'/'bkg'/'inj'].
        
    Return
    ------
    full_params : dict
        A dictionary containing all the relevant parameters for the analysis.
    """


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
        check_params(p)

    elif analysis_type == 'bkg':
        params_file = 'params/bkg.yml'
        p = read_yaml(params_file)
        check_params(p)

    elif analysis_type == 'inj':
        params_file = 'params/inj.yml'
        p = read_yaml(params_file)
        check_params(p)
    
    p.update(analysis)
    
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

    inj_file = os.environ.get("STAMPASDIR") + '/waveforms/' + waveform + '.yml'
    with open(inj_file, 'r') as f:
        waveform_params = yaml.load(f, Loader=yaml.FullLoader)

    return waveform_params


def check_params(p):
    """
    Check parameters dictionary for inconsistent values.
    Raise an error if at least one test fails.

    Parameters
    ----------
    p : dict
        Parameters dictionary.
        
    Notes
    -----
    Checks are hard-coded for now.
    Only the most dangerous and/or tricky things are checked for now. 
    """
    
    try:
        assert p['OVERLAP'] < p['MAP_DUR']
        assert p['FMAX'] > p['FMIN']
        assert p['FMAX'] <= p['SAMPLE_RATE'] / 2 # Nyquist frequency
    
        if p.get('DO_MINILAGS', False) == True:
            assert p['MINILAG_DT'] > np.max(p['DELTA_T'])
            assert p['MAP_DUR'] % p['MINILAG_DT'] == 0
    
        if p.get('DO_ZEROLAG', False) == True:
            assert p['START_LAG'] > 1
    except AssertionError:
        print('Assertion tests failed. Some parameters are inconsistent.\
Please check your parameter files and verify that all parameters are consistent\
relative to the conditions written in params/params_requirements.txt.')
        sys.exit(1)
    except NameError:
        print('Error: one or several required parameters are not defined.\
Please check your parameter files.')
        sys.exit(1)
    
    print('Parameters checked successfuly. Proceed to the next step.')
    

#TODO implement check parameters
def check_preproc_params(p):

    return True


def check_bkg_params(p):

    return True

def check_inj_params(p):

    return True








