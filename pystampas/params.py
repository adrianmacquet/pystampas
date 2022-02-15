#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import sys
import pprint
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
        check_common_parameters(p, 'bkg')

    elif analysis_type == 'bkg':
        params_file = 'params/bkg.yml'
        p = read_yaml(params_file)
        check_common_parameters(p, 'bkg')
        check_bkg_params(p)

    elif analysis_type == 'inj':
        params_file = 'params/inj.yml'
        p = read_yaml(params_file)
        check_common_parameters(p, 'inj')
    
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

    
    

def check_bkg_params(p):
    """
    Check parameters dictionary for inconsistent values in time slides.
    Raise an error if at least one test fails.

    Parameters
    ----------
    p : dict
        Parameters dictionary.
    """
    
    print('Check parameters relative to time-slides')
    
    if 'DO_ZEROLAG' not in p:
        default = False
        print('Warning. DO_ZEROLAG not defined. Set to default: False.')
        p['DO_ZEROLAG'] = default
    
    assert type(p['DO_ZEROLAG']) == bool
    
    if p['DO_ZEROLAG'] == False:
        if 'N_LAG' not in p:
            print('Error: N_LAG not defined while DO_ZEROLAG is False.')
            sys.exit(1)
        assert type(p['N_LAG']) == int
        assert p['N_LAG'] > 0
        
        if 'START_LAG' not in p:
            default = 3
            print('Warning. START_LAG (minimal time shift) not defined. Set \
to default value of ' + str(default) + ' windows.')
            p['START_LAG'] = default
            
        assert type(p['START_LAG']) == int
        if p['START_LAG'] < 2:
            print('Warning. START_LAG is lower than 2. Risk of accidental zero-lag.')
            
        if 'DO_MINILAGS' not in p:
            p['DO_MINILAGS'] = False
            
        assert type(p['DO_MINILAGS']) == bool
        
        if p['DO_MINILAGS'] == True:
            if 'MINILAG_DT' not in p:
                print('Error. MINILAG_DT not defined.')
                sys.exit(1)
            assert type(p['MINILAG_DT']) in [int, float]
            assert p['MINILAG_DT'] > np.max(p['DELTA_T'])
            assert p['MAP_DUR'] % p['MINILAG_DT'] == 0

    print('Check OK.')    

def check_common_parameters(p, analysis_type):
    """Check parameters common to any kind of analysis.
    
    If some fields are missing, they are set to a default standard value or 
    returns an error if there is no default value.

    If some fields are inconsistent, returns an error.
    
    Parameters
    ----------
    p : dict
        Parameters dictionary.
    analysis_type : str
        Type of analysis (bkg/inj).

    Returns
    -------
    None.

    """
    
    p_init = p.copy()    
    
    print('Check parameters\n')
    
    if 'MAP_DUR' not in p:
        default = 512
        print('Warning: MAP_DUR not defined. Set to default value of ' \
              + str(default) + ' s.')
        p['MAP_DUR'] = default
    
    assert p['MAP_DUR'] > 0
    
    if 'OVERLAP' not in p:
        default = 0
        print('Default: no overlap between windows')
        p['OVERLAP'] = default
    
    assert p['OVERLAP'] < p['MAP_DUR']
    assert p['OVERLAP'] >= 0
    
    if 'WINDOWS_FILE' not in p:
        if analysis_type == 'bkg':
            default = 'dag/BKG/windows.txt'
        elif analysis_type == 'inj':
            default = 'dag/INJ/windows.txt'
            
        print('Warning: WINDOWS_FILE not defined. Set to default value of '\
              + default + '.')
        p['WINDOWS_FILE'] = default
        
    if 'SEGMENTS_FILE' not in p:
        print('Warning: SEGMENTS_FILE not defined.')
        if p.get('DO_MC', False) == True: # Ok to have no segments file for MC
            print('Will use continuous segment for Monte Carlo analysis')
        else:
            # No default value for segments: returns an error if not present
            print('Please indicate the path to segments file in the parameters.')
            sys.exit(1)

    if p.get('DO_MC', False) == False and not os.path.exists(p['SEGMENTS_FILE']):
        print('Error: segments file ' + p['SEGMENTS_FILE'] + ' not found.')
        sys.exit(1)
            
    if 'SAMPLE_RATE' not in p:
        default = 4096
        print('Warning: SAMPLE_RATE not defined. Set to default value of '\
              + str(default) + ' Hz.')
            
        p['SAMPLE_RATE'] = default

    assert type(p['SAMPLE_RATE']) == int  
    assert p['SAMPLE_RATE'] > 0

    if 'DO_MC' not in p:
        print('DO_MC not defined. Set to False (real data analysis).')
        p['DO_MC'] = False
           
    assert type(p['DO_MC']) == bool
    
    if 'DO_HP' not in p:
        print('DO_HP not defined. No high-pass filter will be applied.')
        p['DO_HP'] = False
    
    assert type(p['DO_HP']) == bool

    if p['DO_HP'] == True:
        if 'HP_FREQ' not in p:
            default = 22
            print('Warning: HP_FREQ not defined. Set to default value of '\
                  + str(default) + ' Hz.')
            p['HP_FREQ'] = default
        
        assert type(p['HP_FREQ']) == float or type(p['HP_FREQ']) == int
        assert p['HP_FREQ'] > 0
        
    if 'DO_GATING' not in p:
        print('DO_GATING not defined. No gating will be applied.')
        p['DO_GATING'] = False
    
    assert type(p['DO_GATING']) == bool

    if p['DO_GATING'] == True:
        if 'GATING_THR' not in p:
            default = 10
            print('Warning: GATING_THR not defined. Set to default value of '\
                  + str(default) + '.')
            p['GATING_THR'] = default
            
        assert type(p['GATING_THR']) == float or type(p['GATING_THR']) == int
        assert p['GATING_THR'] > 1
    
    # Frequency notch
    if 'DO_FREQUENCY_NOTCH' not in p:
        print('DO_FREQUENCY_NOTCH not defined. Will not do frequency notch.')
        p['DO_FREQUENCY_NOCH'] = False
        
    assert type(p['DO_FREQUENCY_NOTCH']) == bool
    
    if p['DO_FREQUENCY_NOTCH'] == True:
        if 'FREQUENCY_NOTCH_FILE' not in p:
            print('Error: please specify a frequency notch file.')
            sys.exit(1)
        if not os.path.exists(p['FREQUENCY_NOTCH_FILE']):
            print('Error: frequency notch file ' + p['FREQUENCY_NOTCH_FILE'] \
                  + ' not found.')
            sys.exit(1)
        
    # CALIBRATION
    if p['DO_MC'] == False:
        if 'CALIBRATION' not in p:
            print('Error. Please specify calibration to use for each detector.')
            sys.exit(1)
        
        for ifo in p['CALIBRATION'].keys():
            assert type(p['CALIBRATION'][ifo]) == str
    
    if p['DO_MC'] == True:
        if 'PSD_FILES' not in p:
            print('Error. Please specify PSD files to color Gaussian noise.')
            sys.exit(1)
        
        for ifo in p['PSD_FILES'].keys():
            psd_file = p['PSD_FILES'][ifo]
            if not os.path.exists(os.environ['STAMPASDIR'] + '/' + psd_file):
                print('Error. PSD file ' + psd_file + ' not found.')
                sys.exit(1)
            
    # Frequency range
    if 'FMIN' not in p:
        default = 22
        print('Warning: FMIN not defined. Set to default value of '\
              + str(default) + ' Hz.')
        p['FMIN'] = default
        
    assert type(p['FMIN']) in [float, int]
    assert p['FMIN'] > 0
    
    if 'FMAX' not in p:
        default = 2000
        print('Warning: FMAX not defined. Set to default value of '\
              + str(default) + ' Hz.')
        p['FMAX'] = default
    
    assert type(p['FMAX']) in [float, int]
    assert p['FMAX'] > p['FMIN']
    assert p['FMAX'] <= p['SAMPLE_RATE'] / 2 # Nyquist frequency
    
    # FT-map resolution
    if 'DELTA_T' not in p:
        default = [1.0]
        print('Warning. DELTA_T not defined. Set to default value of '\
              + str(default) + ' s.')
        p['DELTA_T'] = default
        
        # Convert to list if single value given
    if type(p['DELTA_T']) == float or type(p['DELTA_T'] == int):
        p['DELTA_T'] = list(p['DELTA_T'])
    
    assert type(p['DELTA_T'] == list)
    
        # Check compatibility with windows duration
    for dt in p['DELTA_T']:
        assert p['MAP_DUR'] % dt == 0
        
    if 'DELTA_F' not in p:
        default = [1 / dt for dt in p['DELTA_T']]
        print('Warning: DELTA_F not defined. Set to default value of 1 / DELTA_T.')
        p['DELTA_F'] = default
    
    if type(p['DELTA_F']) == float or type(p['DELTA_F'] == int):
        p['DELTA_F'] = list(p['DELTA_F'])

    assert type(p['DELTA_F'] == list)

    # Time buffer
    if 'TIME_BUFFER' not in p:
        default = 0
        print('Warning. TIME_BUFFER not defined. Set t0 default value of '\
              + str(default) + ' time bins.')
        p['TIME_BUFFER'] = default
        
    assert type(p['TIME_BUFFER']) == int
    assert p['TIME_BUFFER'] >= 0
    
    
    # PSD
    if 'PSD_ESTIMATION' not in p:
        default_method = 'mean'
        default_window = '512'
        print('Warning: PSD_ESTIMATION not defined. Set to default value: \
average over ' + str(default_window) + ' adjacent time bins.')
        p['PSD_ESTIMATION']['METHOD'] = default_method
        p['PSD_ESTIMATION']['WINDOW'] = default_window
    
    accepted_psd_methods = ['mean', 'mmedian']
    assert p['PSD_ESTIMATION']['METHOD'] in accepted_psd_methods
    
    # Clustering algorithm
    if 'CLUSTERING_ALGORITHM' not in p:
        default = 'burstegard'
        print('Warning: CLUSTERING_ALGORITHM not defined. Set to default \
value: ' + default + '.')
        p['CLUSTERING_ALGORITHM'] = default
        
    accepted_clustering_algorithms = ['burstegard', 'seedless']
    assert p['CLUSTERING_ALGORITHM'] in accepted_clustering_algorithms
    
    if 'CLUSTER_PARAMS_FILE' not in p:
        default = 'params/' + p['CLUSTERING_ALGORITHM'] + '.yml'
        print('Warning: CLUSTER_PARAMS_FILE not defined. Set to default \
value: ' + default + '.')
        p['CLUSTER_PARAMS_FILE'] = default

    if not os.path.exists(p['CLUSTER_PARAMS_FILE']):
        print('Error: ' + p['CLUSTER_PARAMS_FILE'] + ' not found.')
        sys.exit(1)
        
    # Type of search
    if 'SEARCH' not in p:
        print('Error: SEARCH not defined. Set to allsky or targeted.')
        sys.exit(1)
    
    if p['SEARCH'] not in ['allsky', 'targeted']:
        print('Error: SEARCH must be allsky or targeted')
        sys.exit(1)

    # Polarized filter    
    if 'USE_POLARIZED_FILTER' not in p:
        default = False
        print('Warning: USE_POLARIZED_FILTER not defined. Set to default value: '\
              + str(default) + '.')
        p['USE_POLARIZED_FILTER'] = default
        
    assert type(p['USE_POLARIZED_FILTER']) == bool

    # Polarization values
    if 'IOTA' not in p and p['USE_POLARIZED_FILTER'] == True:
        print('Warning: IOTA not defined while USE_POLARIZED_FILTER is True. \
Set to default value: random.')
        p['IOTA'] = 'random'
    
    if 'IOTA' in p:
        assert p['IOTA'] == 'random' or type(p['IOTA']) in [int, float]
        if p['IOTA'] != 'random':
            assert p['IOTA'] >= 0
            assert p['IOTA'] <= np.pi
    
    if 'PSI' not in p and p['USE_POLARIZED_FILTER'] == True:
        print('Warning: PSI not defined while USE_POLARIZED_FILTER is True. \
Set to default value: random.')
        p['PSI'] = 'random'
    
    if 'PSI' in p:
        assert p['PSI'] == 'random' or type(p['PSI']) in [int, float]
        if p['PSI'] != 'random':
            assert p['PSI'] >= 0
            assert p['PSI'] <= 2* np.pi

    # Sky location    
    if 'RA' not in p:
        if p['SEARCH'] == 'targeted':
            print('Error: RA not defined for targeted search.')
            sys.exit(1)
        else:
            default = 'random'
            print('Warning: RA not defined. Set to default value: '\
                  + str(default) + '.')
            p['RA'] = default
    
    if p['RA'] != 'random':
        assert type(p['RA']) in [float, int]
        assert p['RA'] >= 0
        assert p['RA'] <= 24
        
    if 'DEC' not in p:
        if p['SEARCH'] == 'targeted':
            print('Error: DEC not defined for targeted search.')
            sys.exit(1)
        else:
            default = 'random'
            print('Warning: DEC not defined. Set to default value: '\
                  + str(default) + '.')
            p['RA'] = default
    
    if p['DEC'] != 'random':
        assert type(p['DEC']) in [float, int]
        assert p['DEC'] >= -90
        assert p['DEC'] <= 90

    if 'DETECTION_STATISTIC' not in p:
        default = 'p_lambda'
        print('Warning: DETECTION_STATISTIC not defined. Set to default value: '\
              + str(default) + '.')
        p['DETECTION_STATISTIC'] = default
        
    accepted_statistics = ['p_lambda', 'L_lambda', 'SNR_gamma']
    assert p['DETECTION_STATISTIC'] in accepted_statistics

    # Save output
    if 'SAVE_FTMAPS' not in p:
        p['SAVE_FTMAPS'] = False
        p['PREPROC_DIR'] = 'onthefly'

    if 'SAVE_CLUSTERS' not in p:
        if analysis_type == 'inj':
            p['SAVE_CLUSTERS'] = False
        else:
            p['SAVE_CLUSTERS'] = True
            p['CLUSTERS_DIR'] = 'stage1/clusters'

    if 'SAVE_TRIGGERS' not in p:
        p['SAVE_TRIGGERS'] = True
    
    if 'TRIGGERS_DIR' not in p:
        p['TRIGGERS_DIR'] = analysis_type + '/triggers'



    # Jobs
    if analysis_type == 'inj':
        if 'JOB_SIZE' not in p:
            default = 10
            print('Warning: JOB_SIZE not defined. Set to default value of '\
                  + str(default) + ' injections per job.')
            p['JOB_SIZE'] = default
        assert type(p['JOB_SIZE']) == int
        assert p['JOB_SIZE'] > 0
        
    if analysis_type == 'bkg':
        if 'JOB_SIZE_STAGE1' not in p:
            default = 10
            print('Warning: JOB_SIZE_STAGE1 not defined. Set to default value of '\
                  + str(default) + ' windows per job.')
            p['JOB_SIZE_STAGE1'] = default
        assert type(p['JOB_SIZE_STAGE1']) == int
        assert p['JOB_SIZE_STAGE1'] > 0

        if 'N_CLUSTER_JOB' not in p:
            default = 10
            print('Warning: N_CLUSTER_JOB not defined. Set to default value of '\
                  + str(default) + ' clusters per job.')
            p['N_CLUSTER_JOB'] = default
        assert type(p['N_CLUSTER_JOB']) == int
        assert p['N_CLUSTER_JOB'] > 0

        if 'N_LAG_JOB' not in p:
            default = 10
            print('Warning: N_LAG_JOB not defined. Set to default value of '\
                  + str(default) + ' big lags per job.')
            p['N_LAG_JOB'] = default
        assert type(p['N_LAG_JOB']) == int
        assert p['N_LAG_JOB'] > 0


    print('Done checking parameters.')
    
    if p != p_init:
        print('WARNING: some fields have been filled with default values.\
Please carefully check the list of parameters to verify that all is OK.')
        pprint.pprint(p)
    
    else:
        print('All parameters seem correct.')






