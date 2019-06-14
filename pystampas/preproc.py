# -*- coding: utf-8 -*-
"""
Created on Mon Apr  8 10:39:58 2019

@author: amacquet
"""


import numpy as np
import yaml
import h5py
import os


from scipy.interpolate import interp1d
from gwpy.timeseries import TimeSeries
from gwpy.spectrogram import Spectrogram

from pystampas import psd




class MResFTmap:
    """Multi-resolution FT-Map.
    Attributes
    ----------
    start : 'float'
        start time (GPS time)
    stop : 'float'
        end time (GPS time)
    fmin : 'float'
        lowest frequency (Hz default = 30 Hz)
    fmax : 'float'
        highest frequency (Hz, default = 2000 Hz)
    dt : '[float]'
        list of time resolutions (s, default = [16, 8, 4, 2, 1, 0.5])
    dt : '[float]'
        list of frequency resolutions (Hz, default = 1/dt)
    context : 'bool'
        overlap segments or not when computing fft
    ftmaps : '[Spectrogram]'
        list of ftmaps (one for each resolution)
    """

    def __init__(self, start=0.0, stop=0.0, params=None):

        if params != None:
            fmin = params['FMIN']
            fmax = params['FMAX']
            dt = params['DELTA_T']
            df = params['DELTA_F']
            ftmaps = [Spectrogram]*len(dt)
            context = params['OVERLAP_SEGMENTS']

        else:
            fmin = 0.0
            fmax = 0.0
            dt = [float]
            df = [float]
            ftmaps = [Spectrogram]
            context = False

        self.start = start
        self.stop = stop
        self.fmin = fmin
        self.fmax = fmax
        self.dt = dt
        self.df = df
        self.ftmaps = ftmaps
        self.context = context


    def get_data(self, p, det):
        """Gets h(t) for this MResFTmap.
        Parameters
        ----------
        p : 'dict'
            parameters dictionnary
        det : 'float'
            detector name
        Notes
        ----------
        Manages both real data and simulated data.
        """
        p['DET'] = det

        if not p['DO_MC']:
            data = get_real_data(p, self.start, self.stop)
        else:
            data = get_dummy_data(p, self.start, self.stop)

        return data


    def build(self, p, tsd):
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
        for i in range(len(p['DELTA_T'])):
            dt = p['DELTA_T'][i]
            df = p['DELTA_F'][i]
            self.ftmaps[i] = build_one_resolution(tsd, dt, df, p)
            # Remove buffers
            self.ftmaps[i] = self.ftmaps[i].crop_frequencies(p['FMIN'], p['FMAX'])
            self.ftmaps[i] = self.ftmaps[i].crop(start=self.start, end=self.stop)


    def save(self, filename):
        """Saves a MResFTmap in a hdf5 file.

        Parameters
        ----------
        filename : `str`
            name of hdf5 file

        Notes
        -----"""

        with h5py.File(filename, 'w') as f:

            grp = f.create_group("preproc")
            grp.attrs['start'] = self.start
            grp.attrs['stop'] = self.stop
            grp.attrs['fmin'] = self.fmin
            grp.attrs['fmax'] = self.fmax
            grp.attrs['Nres'] = len(self.dt)
            grp.attrs['context'] = self.context

            for i in range(len(self.dt)):
                dset = grp.create_dataset("ft-map "+ str(i), data=self.ftmaps[i].value)
                dset.attrs['dt'] = self.ftmaps[i].dt
                dset.attrs['df'] = self.ftmaps[i].df

    def append(self, other):
        """Connects another MResFtmap onto the end of the current one.
        Raises a ValueError if maps are not contiguous.
        """
        print('append:')
        print(self.start, self.stop, other.start, other.stop)
        for i in range(len(self.ftmaps)):
            self.ftmaps[i] = self.ftmaps[i].append(other.ftmaps[i], inplace=False, gap='raise')

        self.stop = other.stop

    def get_max_value(self, t, f):

        max_value = 0+0j

        for spec in self.ftmaps:
            tt = t - spec.times.value
            time = spec.times[np.argmin(tt)]

            ff = f - spec.frequencies.value
            freq = spec.frequencies[np.argmin(ff)]
            v = spec.value_at(time, freq).value
            if np.abs(v) > max_value:
                max_value = v
        return max_value

    def notch_frequencies(self, freqs):
        for ft_map in self.ftmaps:
            notch_frequency_segment(ft_map, freqs, fill_value = 1000)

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

        with h5py.File(filename, 'r') as f:
            metadata = f['preproc'].attrs
            preprocList.start = metadata['start']
            preprocList.stop = metadata['stop']
            preprocList.fmin = metadata['fmin']
            preprocList.fmax = metadata['fmax']
            preprocList.context = metadata['context']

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
                preprocList.ftmaps[i] = Spectrogram(data, times=t, frequencies=fr)
                preprocList.dt[i] = dt
                preprocList.df[i] = df

        if preprocList.context == True:
            preprocList.dt = [dt*2 for dt in preprocList.dt]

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
            self.ftmaps[i] = self.ftmaps[i].crop(start, stop)

    def cat_map(self):

        # Build Spectrogram
        start = self.start
        fmin = self.fmin
        delta_t = np.min(self.dt)
        delta_f = np.min(self.df)
        if self.context == True:
            delta_t = delta_t / 2



        data_cube = np.zeros((len(self.dt), int(400/delta_t), int(1970 / delta_f)))
        for i in range(len(self.dt)):
            print(self.ftmaps[i])
            data_cube[i] = increase_resolution(self.ftmaps[i], delta_t, delta_f)

        final_data = np.max(data_cube, axis=0)

        ft_map = Spectrogram(final_data, t0=start, dt=delta_t, f0=fmin, df=delta_f)

        return ft_map



def value(spec, t, f):

    tt = t - spec.times.value
    time = spec.times[np.argmin(tt[tt>=0])]

    ff = f - spec.frequencies.value
    freq = spec.frequencies[np.argmin(ff[ff>=0])]

    return spec.value_at(time, freq).value

#-- MAIN PREPROC FUNCTION --##

def preproc_for_one_window(det, start, stop, p):
    """Builds a MResFTmap for one window and saves it if requested.

    Parameters
    ----------
    det : 'str'
        detector name (H1, L1 or V1)
    start : `float`
        start time of the map
    stop : `float`
        end time of the map
    p : 'parameters'
        a parameters object
    Notes
    ----------

    Start and end times do not take account of buffer.
    """
    if stop - start != p['MAP_DUR']:
        print("Warning : maps might not have the right duration")

    preproc = MResFTmap(start=start, stop=stop, params=p)
    tsd = preproc.get_data(p, det)
    preproc.build(p, tsd)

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

#-- FETCH DATA FUNCTIONS --##

def get_real_data(p, start, stop):
    """Returns a TimeSeries containing real data.
    Parameters
    ----------
    p : 'dict'
        parameters dictionnary
    start : 'float'
        start time
    stop : 'float'
        end time
    Notes
    -----------
    Calibration and detector are set in 'analysis.yml', in the project directory.
    Run, frames type and channels are defined in 'run.yml' in the STAMPAS /config directory.
    """


    buffer = np.max(p['DELTA_T'])*p['TIME_BUFFER']

    # Get run configuration
    with open(os.environ['STAMPASDIR'] + '/config/run.yml') as f:
        run_config = yaml.load(f, Loader=yaml.FullLoader)


    with open(os.getcwd() + '/' + 'analysis.yml') as f:
        analysis = yaml.load(f, Loader=yaml.FullLoader)

    run_config = run_config[analysis['RUN']]


    i_det = run_config['DET'].index(p['DET'])
    frames_type = run_config[analysis['CALIBRATION']]['FRAMES_TYPE'][i_det]
    channel = run_config[analysis['CALIBRATION']]['CHANNELS'][i_det]

    # Get data
    tsd = TimeSeries.find(channel, start - buffer, stop + buffer, frametype=frames_type)

    # Resample data to the requiref frequency rate
    resampled_tsd = tsd.resample(p['SAMPLE_RATE'])

    return resampled_tsd

def get_simulated_data(p, start, stop):
    """Returns a TimeSeries containing simulated data.
    """

    # Read PSD file
    psd_file = os.environ['STAMPASDIR'] + '/' + p['PSD_MODEL'][0]
    asd = np.loadtxt(psd_file)

    psd_func = interp1d(asd[:,0], np.sqrt(asd[:,1]), bounds_error=False, fill_value=0)

    #
    buffer = np.max(p['DELTA_T'])*p['TIME_BUFFER']

    f_s = p['SAMPLE_RATE']
    duration = stop - start + 2 * buffer

    freq = np.arange(0, duration, 1/f_s)

    psd = psd_func(freq)

    amp = np.random.normal(loc = 0.0, scale = psd)
    phase = np.random.random(len(amp)) * 2 * np.pi
    norm = 0.5 * np.sqrt(1 / f_s)

    res = norm* amp*np.exp(phase * 1j)

    # Back to time domain

    h = np.fft.ifft(res)

    tsd = TimeSeries(h, t0=start - buffer, sample_rate=f_s)

    return tsd

def get_dummy_data(p, start, stop):
    """Returns a TimeSeries containing simulated data.
    """

    buffer = np.max(p['DELTA_T'])*p['TIME_BUFFER']

    f_s = p['SAMPLE_RATE']
    duration = stop - start + 2 * buffer
    N = int(duration * f_s)

    data = np.random.normal(size=N)

    tsd = TimeSeries(data, t0=start - buffer, sample_rate=f_s)

    return tsd


def build_one_resolution(data, dt, df, p):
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
    if p['OVERLAP_SEGMENTS']:
        overlap = dt / 2

    # Compute FFT
    # The method fftgram computes the FFT for each time segment and returns a Spectrogram with frequency range [0 fs/2].
    fft = data.fftgram(dt, overlap=overlap, window='hann')
    fft = fft.crop_frequencies(p['FMIN'] - p['FREQUENCY_BUFFER'], p['FMAX']+ p['FREQUENCY_BUFFER'])

    # Estimate PSD
    sigma = psd.psd_estimation(fft, p)
    fft[:] = fft[:]/np.sqrt(2*sigma**2)

    return fft

def increase_resolution(ft_map, new_dt, new_df):

    t_mult = int(ft_map.dt.value / new_dt)
    f_mult = int(ft_map.df.value / new_df)
    data = ft_map[:].value

    new_data = np.repeat(data, repeats=t_mult, axis = 1)
    new_data = np.repeat(new_data, repeats=f_mult, axis = 0)

    new_ftmap = Spectrogram(new_data, t0=ft_map.t0, dt=new_dt, f0=ft_map.f0, df=new_df)

    return new_data



def random_ftmap():

    with open('/home/amacquet/PyStampas/pystampas/params/preproc.yml') as f:
        p = yaml.load(f, Loader=yaml.FullLoader)
    p['DO_MC'] == True
    f = MResFTmap(start=400, stop=800, params=p)
    tsd = f.get_data(p,'H1')
    f.build(p,tsd)

    return f

def notch_frequency_segment(specgram, freqs, fill_value=0.0+0j):

    i_start = int(np.floor((freqs[0] - specgram.f0.value) / specgram.df.value))
    i_stop = int(np.ceil((freqs[1] - specgram.f0.value) / specgram.df.value))
    i_notch = np.arange(i_start, i_stop, 1, dtype=int)

    specgram[:, i_notch] = fill_value



