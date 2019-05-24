# -*- coding: utf-8 -*-
"""
Created on Mon Apr  8 10:39:58 2019

@author: amacquet
"""

from gwpy.spectrogram import Spectrogram
from gwpy.timeseries import TimeSeries
import numpy as np
import yaml,os, h5py
from pystampas import psd
from pystampas import injections as inj
from pystampas.utils import copySpectrogram


class MResFTmap:
    """Multi-resolution FT-Map.
    
    Attributes
    ----------
    ftmaps : 'Spectrogram'
        array of Spectrogram objects (one for each resolution)
    start, stop, fmin, fmax : 'float'
        boundaries of the FT-Map
    det : 'str'
        detector
    data : 'TimeSeries' 
        TimeSeries associated to this FT-map
        
    """
    def __init__(self):
        self.start = 0.0
        self.stop = 0.0
        self.fmin = 0.0
        self.fmax = 0.0
        self.dt = []
        self.df = []
       

    def get_data(self, p):
        
        if not p['DO_MC'] :
            self.data = get_real_data(p, self.start, self.stop)
        else :
            print("MC not implemented yet")
            exit(1)

    
    
                
    def build(self, p):
        """Builds the multi-resolution ft-map from its TimeSeries.
        TODO :
            - step 1 : implement filters
            - step 2 : implement injection
            - step 3 : loop on resolutions - buildOneResolution
        """
        # Filters
        
        # Injection
        #if p['DO_INJ']:
         #   t, h = inj.new_injection(p)
        # Interpolate injection t-axis with data t-axis
        
        
        # Build ft-map for each resolution 
        for i in range(len(p['DELTA_T'])) :
            dt = p['DELTA_T'][i]
            df = p['DELTA_F'][i]
            self.ftmaps[i] = buildOneResolution(self.data, dt, df, p)
            # Remove buffers
            self.ftmaps[i] = self.ftmaps[i].crop_frequencies(p['FMIN'], p['FMAX'])
            self.ftmaps[i] = self.ftmaps[i].crop(start = self.start, end = self.stop)


    def save(self, filename):
        """Saves a MResFTmap in a hdf5 file.
            
        Parameters
        ----------
        filename : `str`
            name of hdf5 file
       
        Notes
        -----"""

        with h5py.File(filename, 'w') as f :
            
            grp = f.create_group("preproc")
            grp.attrs['start'] = self.start
            grp.attrs['stop'] = self.stop
            grp.attrs['fmin'] = self.fmin
            grp.attrs['fmax'] = self.fmax
            grp.attrs['Nres'] = len(self.dt)

            for i in range(len(self.dt)):
                dset = grp.create_dataset("ft-map "+ str(i), data = self.ftmaps[i].value)
                dset.attrs['dt'] = self.ftmaps[i].dt
                dset.attrs['df'] = self.ftmaps[i].df
   
    def append(self, other):    
        """Connects another MResFtmap onto the end of the current one.
        Raises a ValueError if maps are not contiguous.
        """
        print('append:')
        print(self.start,self.stop, other.start,other.stop)
        for i in range(len(self.ftmaps)):
            self.ftmaps[i] = self.ftmaps[i].append(other.ftmaps[i], inplace = False, gap = 'raise')
            
        self.stop = other.stop
    
    @classmethod
    def load(cls, filename): 
        """Loads a MResFTmap from a hdf5 file
        
        Parameters
        ----------
        filename : 'str'
            path to the file
            
        Returns
        ----------
        preprocList : 'MResFTmap'
        
        Example
        ----------
        myFtmap = MResFTmap.load('file.h5')
        """
        
        preprocList = MResFTmap()
    
        with h5py.File(filename, 'r') as f :
            metadata = f['preproc'].attrs
            preprocList.start = metadata['start']
            preprocList.stop = metadata['stop']
            preprocList.fmin = metadata['fmin']
            preprocList.fmax = metadata['fmax']
    
            NRes = metadata['Nres']
            preprocList.ftmaps = [Spectrogram]*NRes
            preprocList.dt = [float]*NRes
            preprocList.df = [float]*NRes
    
            for i in range(NRes):
    
                dt = f['preproc']['ft-map ' + str(i)].attrs['dt']
                df = f['preproc']['ft-map ' + str(i)].attrs['df']
                t = np.arange(preprocList.start, preprocList.stop, dt)
                fr = np.arange(preprocList.fmin, preprocList.fmax, df)
                data = f['preproc']['ft-map ' + str(i)][:]
                preprocList.ftmaps[i] = Spectrogram(data, times = t, frequencies = fr)
                preprocList.dt[i] = dt
                preprocList.df[i] = df
    
    
        return preprocList

    @classmethod
    def concatenate(cls, MResFTmap_array):
        

        final_MResFtmap = MResFTmap_array[0]
       
        for i in range(1, len(MResFTmap_array)):

            final_MResFtmap.append(MResFTmap_array[i])
            
        return final_MResFtmap

    def crop_time(self, start, stop):
        
        if start < self.start:
            print('WARNING in MResFtmap.crop_time : start time is lower that the current map start time.')
            start = self.start
        
        if stop > self.stop:
            print('WARNING in MResFtmap.crop_time : end time is higher that the current map end time.')
            stop = self.stop
            
        self.start = start
        self.stop = stop
        
        for i in range(len(self.ftmaps)):
            self.ftmaps[i] = self.ftmaps[i].crop(start,stop)
                       
    def cat_map(self):
        print('todo')
        


def buildOneResolution(data, dt, df, p):
    """Builds and returns a single-resolution ft-map from a TimeSeries.

    Parameters
    ----------
    data : 'TimeSeries'
        The TimeSeries to build the ft-map
    dt, df : 'float'
        Time and frequency resolution of the ft-map
    p : 'dict'
        A parameters dictionnary
        
    Returns
    ----------
    ftmap : 'Spectrogram'
        A Spectrogram object containing the ft-map
    """
    
    # Overlap for FFT segments
    overlap = None    
    if p['OVERLAP_SEGMENTS'] :
        overlap = dt / 2
    
    # Compute FFT
    # The method fftgram computes the FFT for each time segment and returns a Spectrogram with frequency range [0 fs/2].
    fft = data.fftgram(dt, overlap = overlap, window = 'hann')
    fft = fft.crop_frequencies(p['FMIN'] - p['FREQUENCY_BUFFER'], p['FMAX']+ p['FREQUENCY_BUFFER'])
    
    # Estimate PSD
    sigma = psd.psd_estimation(fft, p)
    Y = fft.value/np.sqrt(2*sigma**2)

    ftmap = copySpectrogram(fft,Y)
    #ftmap = fft
    
    return ftmap


def preproc_for_one_window(det, start, stop, p):
    """Builds a MResFTmap for one window and saves it if requested.
    
    Parameters
    ----------
    start : `float`
        starting time of the map
    stop : `float`
        ending time of the map
    p : 'parameters'
        a parameters object 
    """
    if stop - start != p['MAP_DUR']:
        print("Warning : maps might not have the right duration")
        
    p['DET'] = det 
    preproc = new_MResFTmap_from_params(start, stop, p)
    preproc.get_data(p)
    preproc.build(p)
    
    # NAMING FORMAT 
    # directory : PREPROC_DIR/DET/DET-PREPROC-Start/10000/
    # file : DET-PREPROC-START-DURATION.h5
    # Example : analysis_dir/preproc/H1/H1-PREPROC-123456/H1-PREPROC-1234567890-1234567891.h5
    if p['SAVE_PREPROC']:
        folder = p['PREPROC_DIR'] + '/' + det + '/' + det + '-PREPROC-' + '{:6.0f}'.format(start//10000) 
        fname = folder + '/' + p['DET'] + '-PREPROC-' + '{:10.0f}'.format(start) + '-' + '{:10.0f}'.format(stop) + '.h5'
        if not os.path.exists(folder):
            os.makedirs(folder)
        preproc.save(fname)
        
    return preproc

    


def plotFTmap(ftmap):
    
    Y = np.abs(ftmap.value)
    ftmap2 = copySpectrogram(ftmap, Y)
    plot = ftmap2.plot(vmin=0, vmax=10)
    ax = plot.gca()
    ax.set_ylim(30, 2000)

    ax.colorbar(label='SNR ratio $Y / \sigma$')
    plot.show()


        
def get_real_data(p, start, stop):
        """Gets the TimeSeries object associated to the FT-map.
        TODO : 
            - manage the 2 cases MC/Real data
            - manage channels
        """
        
        buffer = np.max(p['DELTA_T'])*p['TIME_BUFFER']
        
        # Get run configuration
        with open(os.environ['STAMPASDIR'] + '/config/run.yml') as f:
            run_config = yaml.load(f)
        
        
        with open(os.getcwd() + '/' + 'analysis.yml') as f:
            analysis = yaml.load(f)
            
        run_config = run_config[analysis['RUN']]
        
        
        i_det = run_config['DET'].index(p['DET'])
        frames_type = run_config[analysis['CALIBRATION']]['FRAMES_TYPE'][i_det]
        channel = run_config[analysis['CALIBRATION']]['CHANNELS'][i_det]
        
        # Get data
        data = TimeSeries.find(channel, start - buffer, stop + buffer, frametype = frames_type)

        # Resample data to the requiref frequency rate
        resampled_data = data.resample(p['SAMPLE_RATE'])
        
        return resampled_data

def new_MResFTmap_from_params(start, stop, p):
    duration = stop - start
    frequency_band = p['FMAX'] - p['FMIN']
    N_res = len(p['DELTA_T'])
    ftmaps = [Spectrogram]*N_res
    
    for i in range(N_res):
        dt = p['DELTA_T'][i]
        df = p['DELTA_F'][i]

        data = np.zeros((int(duration/ dt) , int(frequency_band / df)))
        t = np.arange(start, stop, dt)
        f = np.arange(p['FMIN'], p['FMAX'], df)
        
        ftmaps[i] = Spectrogram(data, times = t, frequencies = f)
    
    preprocList = MResFTmap()   
     
    preprocList.ftmaps = ftmaps
    preprocList.start = start
    preprocList.stop = stop
    preprocList.fmin = p['FMIN']
    preprocList.fmax = p['FMAX']
    preprocList.det = p['DET']
    preprocList.data = TimeSeries(np.zeros(int(duration*p['SAMPLE_RATE'])))
    preprocList.dt = p['DELTA_T']
    preprocList.df = p['DELTA_F']

    return preprocList


             
def randomftmap():
    
    res = MResFTmap()
    res.start = 0.0
    res.stop = 400.0
    res.fmin = 30.0
    res.fmax = 2000.0
    res.dt = [1.0,2.0]
    res.df = [1.0,0.5]
    
    ftmaps = [Spectrogram]*2
    for i in range(2):
        t = np.arange(0,400,res.dt[i])
        f = np.arange(30,2000, res.dt[i])
        data = np.random.random((len(t), len(f)))*3.0
        ftmaps[i] = Spectrogram(data,times = t, frequencies = f)
    
    res.ftmaps = ftmaps
    return res
        



        
