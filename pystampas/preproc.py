# -*- coding: utf-8 -*-
"""
Functions related to pre-processing, i.e read data, pre-process them and build
ft-maps.
"""
import os
import glob
import re
import time
import sys 
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat

import numpy as np
from gwpy.spectrogram import Spectrogram

from pystampas.params import read_params
from pystampas.ftmap import FTmap
from pystampas.windows import generate_windows_from_segments, compute_total_time, intersect_segments
from pystampas.timedata import get_tsd
def dag_preproc(params_file='params/bkg.yml', windows_file=None):
    """Set up Condor for pre-processing data (build ft-maps).
    
    Read segments file.
    Split segments into windows.
    Group windows into jobs.
    Write .dag file.

    Parameters
    ----------
    ifo : str
        Detector name (H1, L1, V1...)
    """

    print('Set-up PREPROC dag... \n')
    
    p = read_params(params_file, analysis_type='bkg')
    ifos = p['IFOS']

    # Create subdirectories
    dag_dir = p.get('PREPROC_DAG_DIR', 'dag/PREPROC')
    os.makedirs(dag_dir, exist_ok=True)
    
    output_dir = p.get('PREPROC_DIR', 'preproc')
    
    os.makedirs(output_dir, exist_ok=True)
    project_dir = os.path.split(os.getcwd())[-1]
    scratchPath = '/scratch/' + os.environ.get('USER') + '/' + project_dir
    
    try:
        os.makedirs(scratchPath + '/logs/preproc', exist_ok=True)
    except PermissionError:
        print('Cannot access /scratch directory. Logs will be written in the current directory.')
        os.makedirs('log/preproc', exist_ok=True)

    # Create windows file from segments
    win_file = p['WINDOWS_FILE']
    if windows_file == None:
        print('Generate windows from segments...')
        
        segments_file = p.get('SEGMENTS_FILE', None)
    
        try:
            segments = np.loadtxt(segments_file, ndmin=2, usecols=(1,2))
        except Exception:
            print('Error : segments file ' + str(segments_file) + ' not found.')
            
            if p['DO_MC'] == True:
                print('A continuous data segment will be taken for Monte Carlo analysis.')
                segments = np.array([[p['START'] - 16.0, p['STOP'] + 16.0]])
            else:
                print('A segments file is mandatory to analyze real data.')
                sys.exit(1)
                
        buffer = p['TIME_BUFFER'] * np.max(p['DELTA_T'])
        
        if 'EXCLUDE_SEGMENTS' in p:
            exclude_segments = np.array(p['EXCLUDE_SEGMENTS'])
        else:
            exclude_segments = None
        wins = generate_windows_from_segments(segments, p['MAP_DUR'], start=p['START'],\
                                              stop=p['STOP'], overlap=p['OVERLAP'], \
                                                  buffer=buffer, exclude=exclude_segments)
    else:
        print('Use windows defined in ' + windows_file + '.')
        wins = np.loadtxt(windows_file, usecols=(0,1))
    np.savetxt(win_file, wins, fmt='%.0f')

    N_win = len(wins)
    total_time = compute_total_time(wins)
    print('Windows file created : ' + win_file + ' contains ' + str(len(wins)) + ' windows.')
    print('Duration of data processed : ' + format(total_time / 86400, '.2f') + ' day(s).')

    # Create and write the dag file : 1 job = JOB_SIZE windows to preprocess
    print('\nWrite dag file...')
    jobId = 1
    dag_file = dag_dir + '/' + p.get('DAG_FILE_PREPROC', 'pystampas_preproc.dag')
    with open(dag_file,'w') as f:

        for ifo in ifos:
            wstart = 0
            wstop = -1
            while wstop < N_win - 1:
                wstop = min(wstop + p['JOB_SIZE_PREPROC'], N_win - 1)

                f.write('JOB '+ str(jobId) + ' dag/pystampas_preproc.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + ' ')
                f.write('CMD=\"--job_preproc\" ')
                f.write('IFO= \"' + str(ifo) + '\" ')
                f.write('START_WIN=\"' + str(wstart) + '\" ')
                f.write('STOP_WIN=\"' + str(wstop) + '\" ')
                f.write('JOB_ID=\"' + str(jobId) + '\" ')
                f.write('PARAMS_FILE=\"' + str(params_file) + '\" ')

                f.write('scratchPath=\"' + scratchPath + '\" ')

                f.write('\n \n')
                jobId = jobId + 1
                wstart = wstop + 1
    print('Dag file created : ' + dag_file + ' contains ' + str(jobId - 1) + ' jobs.')
    print('Run dag : condor_submit_dag ' + dag_file + '.\n')

def job_preproc(ifo, wstart, wstop, jobId, params_file):
    """Function called by PREPROC HTCondor jobs.

    One preproc job builds and saves a given number of ft-maps from a given detector data.

    Parameters
    ----------
    ifo : str
        Name of the detector.
    wstart : int
        Index of the first window to process.
    wstop :  int
        Index of the last window to process.

    Notes
    -----
    Windows index refer to a windows list located in dag/PREPROC.
    """

    t0 = time.time()
    print('Start PREPROC job for detector ' + ifo + ' and windows ' + str(wstart) + ' to ' + \
          str(wstop) + '...')

    print('Parameters file: ' + params_file)
    p = read_params(params_file, analysis_type='bkg')
    folder = p['CLUSTERS_DIR'] + '/' + ifo
    os.makedirs(folder, exist_ok=True) 

    # Read windows file (generated by dag_bkg)
    win_file = p['WINDOWS_FILE']
    try:
        wins = np.loadtxt(win_file, ndmin=2)
    except OSError as error:
        print(error)
        print('Error : impossible to read windows file ' + win_file + '.')
        sys.exit(1)


    # Loop over windows to analyze and call main preproc function
    for start, stop in zip(wins[wstart:wstop + 1 , 0], wins[wstart:wstop + 1 , 1]):
        preproc_for_one_window(ifo, start, stop, p)

    t1 = time.time()
    print('Job done in ' + format((t1 - t0) / 60, '.0f') + ' min.')


def preproc_for_one_window(ifo, start, stop, params, inj=None, offset=0, event_id=None):
    """Build and save ft-maps for one window and multiple resolutions.

    Parameters
    ----------
    ifo : str
        Name of the detector.
    start : float
        GPS start time of the window.
    stop : float
        GPS end time of the window.
    params : dict
        Dictionnary containing preprocessing parameters.
    injs : pystampas.injections.Injection, optional
        Injection object.

    Returns
    -------
    ft_maps : [gwpy.spectrogram.Spectrogram]
        Array of gwpy Spectrogram objects representing ft-maps for each resolution.

    """

    print('Run preprocessing for window ' + ifo + ' [' + str(int(start)) +' '\
          + str(int(stop)) + ']...\n')
    if offset !=0:
        print('Offset required: will use data from ' + str(start + offset) +\
              ' to ' + str(stop + offset))

    dt = params['DELTA_T']
    df = params['DELTA_F']
    fmin = params['FMIN']
    fmax = params['FMAX']
    buffer = params['TIME_BUFFER'] * np.max(dt)
    n_res = len(dt)
    params['ifo'] = ifo
    # Get time series
    tsd = get_tsd(ifo, start - buffer, stop + buffer, params, inj, offset, event_id)
    
    # Build and save ft-maps of autopower SNR (FFT/sqrt(2*PSD**2))
    ft_maps = np.zeros(n_res, dtype=Spectrogram)
    method = params['PSD_ESTIMATION']['METHOD']
    window = params['PSD_ESTIMATION']['WINDOW']
    with ProcessPoolExecutor() as executor: #Parallel processing
        res = executor.map(FTmap.build, repeat(tsd), repeat(start), repeat(stop), dt, df, \
                           repeat(fmin), repeat(fmax), repeat('SNR'), repeat(method), repeat(window))
    
    # Manage output
    for i, ftmap in enumerate(res):
        ft_maps[i] = ftmap
            
    # Apply frequency notch if requested
    if params['DO_FREQUENCY_NOTCH'] == True:
        freqnotch_file = params['FREQUENCY_NOTCH_FILE']
        bad_freqs = np.loadtxt(freqnotch_file)

        for i, ft_map in enumerate(ft_maps):
            if len(bad_freqs) > 0:
                ft_map.notch_frequencies(bad_freqs)

    # Apply hot pixel cut if requested
    if params.get('DO_HOT_PIXEL_CUT', False) == True:
        thr = params['HOT_PIXEL_THR']
        for ftmap in ft_maps:
            ftmap.apply_hot_pixel_cut(thr)
      
    # Save ft-maps if requested
    if params.get('SAVE_FTMAPS', True) == True:
        print('Save ft-maps on disk in ' + params['PREPROC_DIR'])
        for i, ft_map in enumerate(ft_maps):
            save_dir = params['PREPROC_DIR'] + '/' + ifo + '/' + 'RES-' + \
                str(dt[i]) + 's-' + str(df[i]) + 'Hz'
            os.makedirs(save_dir, exist_ok=True)
            filename = save_dir + '/PREPROC-' + '{:10.0f}'.format(start) + '-'\
            + '{:10.0f}'.format(stop) + '.h5'
            try:
                ft_maps[i].write(filename, path='ABSOLUTE')
            except Exception as e:
                print('Error occured when trying to save FTmap on the disk :')
                print(e)
                print('FTmap not saved.')
                        

    # Save png image of ft-maps (optional but sometimes useful feature)
    if params.get('SAVE_FTMAPS_PNG', False) == True:
        for i, ftmap in enumerate(ft_maps):
            save_dir = params['PREPROC_DIR'] + '/' + ifo + '/' + 'RES-' + str(dt[i]) + 's-' + \
            str(df[i]) + 'Hz'
            os.makedirs(save_dir, exist_ok=True)
            filename = save_dir + '/PREPROC-' + '{:10.0f}'.format(start) + '-' + \
            '{:10.0f}'.format(stop) + '.png'

            fig, _ = ftmap.abs().plot()
            fig.savefig(filename)
           
    # Search for instrumental lines
    # Save the mean value of each frequency bin for each resolution for further outlier detection.
    if params.get('FIND_LINES', False) == True:
        print('Analyze ft-map for instrumental lines...')
         
        for i, ftmap in enumerate(ft_maps):
            freqs = ftmap.frequencies.value
            median = np.median(ftmap.abs().value, axis=0) # average over time
            mean = np.mean(ftmap.abs().value, axis=0)
            save_dir = params['PREPROC_DIR'] + '/psd/' + ifo + '/' + 'RES-' + str(dt[i]) + 's-' + \
            str(df[i]) + 'Hz'
            os.makedirs(save_dir, exist_ok=True)
            filename = save_dir + '/PSD-' + '{:10.0f}'.format(start) + '-' + \
                '{:10.0f}'.format(stop) + '.npy'
            if not os.path.exists(filename):
                np.save(filename, np.column_stack((freqs, median, mean)))

    return ft_maps

# Main function to get single-detector ft-maps
def load_preproc(det, start, stop, params, idx):
    """Load preproc files (single-detector ft-maps).

    Depending on the case, either the ft-maps are read from disk or they are
    built on-the-fly.

    Parameters
    ----------
    det : str
        Name of the detector.
    start : float
        Start GPS time.
    stop : float
        End GPS time.
    params : dict
        Parameters dictionnary.

    Returns
    -------
    ft_maps : [FTmap]
        List of FTmap objects containing ft-maps of several resolutions for
        the detector and times requested.
    """

    print('Get ft-maps for ' + det + ' [' + str(start) + ' ' + str(stop) +']')

    n_res = len(params['DELTA_T'])
    ft_maps = np.zeros(n_res, dtype=Spectrogram)

    # Load or build ft-map for each resolution
    if params['PREPROC_DIR'] == 'onthefly' or \
        params.get('RUN_PREPROC_ON_THE_FLY', False) == True:
            
        print('Run preprocessing on-the-fly...')
        preproc_params = params
        ft_maps = preproc_for_one_window(det, start, stop, preproc_params)
        
    else:
        print('Read ft-maps from disk...')
        for i in range(n_res):
            ftmap = load_ftmap(params['PREPROC_DIR'], det, start, stop, params['DELTA_T'][i], params['DELTA_F'][i], idx)
            ft_maps[i] = ftmap

    # Notch frequencies if requested
    if params['DO_FREQUENCY_NOTCH'] == True:
        print('Apply frequency notch...')
        for i, ft_map in enumerate(ft_maps):
            freqnotch_file = params['FREQUENCY_NOTCH_FILE']
            bad_freqs = np.loadtxt(freqnotch_file)
            if len(bad_freqs) > 0:
                ft_map.notch_frequencies(bad_freqs)
                
    # Notch times if requested
    if params.get('DO_REMOVE_SEGMENTS', False) == True:
        timenotch_file = params['TIME_NOTCH_FILE']
        print('Check for segments to remove in ' + timenotch_file)
        bad_segments = np.loadtxt(timenotch_file)
        
        ftmap_segment = np.array([[start, stop]])
        segs = intersect_segments(bad_segments, ftmap_segment)
        
        if len(segs) > 0:
            print('Notching segments: ')
            print(segs)
            for i, ft_map in enumerate(ft_maps):
                ft_map.notch_times(segs)

    print('Done getting ft-maps.\n')
    return ft_maps

def load_preproc_coincident(preproc_dir, ifo , start, stop, params, idx):
    print('Get ft-maps for ' + ifo + ' [' + str(start) + ' ' + str(stop) +']')

    n_res = len(params['DELTA_T'])
    ft_maps = np.zeros(n_res, dtype=FTmap)

    for i in range(n_res):
        ftmap = load_ftmap(preproc_dir, ifo, start, stop, params['DELTA_T'][i], params['DELTA_F'][i], idx)
        #print(type(ftmap))
        ft_maps[i] = ftmap
        
    # Notch frequencies if requested
    if params.get('DO_FREQUENCY_NOTCH', False) == True:
        print('Apply frequency notch...')
        for i, ft_map in enumerate(ft_maps):
            freqnotch_file = params['FREQUENCY_NOTCH_FILE']
            bad_freqs = np.loadtxt(freqnotch_file)
            if len(bad_freqs) > 0:
                ft_map.notch_frequencies(bad_freqs)
                
    # Notch times if requested
    if params.get('DO_REMOVE_SEGMENTS', False) == True:
        timenotch_file = params['TIME_NOTCH_FILE']
        print('Check for segments to remove in ' + timenotch_file)
        bad_segments = np.loadtxt(timenotch_file)
        
        ftmap_segment = np.array([[start, stop]])
        segs = intersect_segments(bad_segments, ftmap_segment)
        
        if len(segs) > 0:
            print('Notching segments: ')
            print(segs)
            for i, ft_map in enumerate(ft_maps):
                ft_map.notch_times(segs)

    print('Done getting ft-maps.\n')
    return ft_maps


def load_ftmap(preproc_dir, det, start, stop, delta_t, delta_f, idx):
    """
    Loads a gwpy Spectrogram object (single-resolution ft-map)
    """

    good_files = np.empty(0)
    folder = preproc_dir + '/' + det + '/' + 'RES-' + str(delta_t) + 's-' + str(delta_f) + 'Hz'
    #print(folder)
    files= sorted(glob.glob(folder + '/PREPROC*'))
    #print(files)
    for f in files:
        t_1, t_2 = re.findall('[0-9]{10}', f)
        #print(t_1, t_2)
        if float(t_1) <= stop and float(t_2) >= start:
            good_files = np.append(good_files,f)

    # Remove double  files
    good_files = np.unique(good_files)
    if len(good_files) == 0:
        print('Error : could not find files')

    ft_map = FTmap.load(good_files[0])

    for f in good_files[1:]:
        print('Loading ft-map from file ' + f + '...')
        ftmap = FTmap.load(f)
        ft_map = ft_map.append(ftmap, inplace=False)

    ft_map = ft_map.crop(start=start, end=stop)
    if ft_map.xspan[0] == start and ft_map.xspan[1] == stop:
        print('Ftmap read correctly.')
    else:
        print('Warning : ftmap start and end do not correspond to requested start and end :')
        print(ft_map.xspan[0], start)
        print(ft_map.xspan[1], stop)

    return FTmap(ft_map)

