#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Functions related to injections.
"""

import os

import yaml
import numpy as np

from pystampas.detectors import Detector
from pystampas.params import read_inj_params, read_yaml

class Injection:
    """Represents an injection.

    An Injection consists in a waveform and its localization and orientation parameters.

    Attributes
    ----------
    waveform : str
        Waveform name
    start : float
        GPS start time of the injection
    alpha : float
        amplitude factor
    ra : float
        right ascension [hr]
    dec : float
        declination [deg]
    iota : float
        inclination of the source [rad]
    psi : float
        polarization angle of the source [rad]
    realstart : float
        GPS time for which antenna factors and delay are computed
    Methods
    -------
    generate_time_series(str)
        Generate the strain time series that is seen in a detector
    save(str)
        Save the injection attributes into a yaml file.
    """
    def __init__(self, params):

        self.waveform = params['WVF']
        self.start = params['START']
        self.alpha = params['ALPHA']
        self.ra = params['RA']
        self.dec = params['DEC']
        self.iota = params['IOTA']
        self.psi = params['PSI']
        self.f_p = dict()
        self.f_x = dict()
        self.time_delay = dict()
        self.realstart = params.get('T0', self.start)

    def generate_time_series(self, ifo):
        """Generate the strain time series injected in the detector data for a given injection.

        This function generates the strain time series h(t) injected in the data from a given
        waveform (h_p(), h_x(t)), for a given source location and polarization.

        Returns
        -------
        times : numpy array of floats
            Array of times index
        h_strain : numpy array of floats
            Strain time-series to inject

        Notes
        -----
        Also add time delay and mean antenna response to attributes.
        """

        # Read parameters
        cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
        with open(cfg_file, 'r') as fp:
            cfg = yaml.load(fp, Loader=yaml.FullLoader)

        inj_params = read_inj_params(self.waveform)


        print('Setting up an injection at GPS time ' + str(self.start) + '...')

        det = Detector(ifo)

        # Get injection data : h_p, h_x
        if inj_params['TYPE'] == 'file':
            data_file = os.environ.get('STAMPASDIR') + '/' + cfg['WVF_FOLDER'] + '/' + inj_params['DATA']
            try:
                h = np.loadtxt(data_file)
                if h.shape[1] == 3: # Some wvf files have a time column
                    h = h[:, 1:3]
            except OSError:
                print('Error : cannot read injection file ' + data_file + '.')
        else :
            h = np.transpose(generate_adhoc_waveform(self.waveform))
        # Compute h_p and h_x in the equatorial basis
        c_psi = np.cos(2.0 * self.psi)
        s_psi = np.sin(2.0 * self.psi)
        a_p = (1.0 + np.cos(self.iota)**2) / 2.0
        a_x = np.cos(self.iota)

        h_p = a_p * c_psi * h[:,0] - a_x * s_psi * h[:,1]
        h_x = a_p * s_psi * h[:,0] + a_x * c_psi * h[:,1]

        h_p = h[:,0]
        h_x = h[:,1]

        # Compute time delay and set time vector
        time_delay = det.compute_delay(self.realstart, self.ra, self.dec)
        start = self.start + time_delay

        times = np.linspace(start, start + inj_params['DURATION'], len(h))
        print('Time delay for ifo ' + det.name + ' : ' + str(time_delay) + ' s.')

        # Compute antenna factors
        if self.start == self.realstart:
            f_p, f_x = det.compute_antenna_factor(times, self.ra, self.dec)

        else:
            f_p, f_x = det.compute_antenna_factor(self.realstart, self.ra, self.dec)
            f_p = np.repeat(f_p, len(times))
            f_x = np.repeat(f_x, len(times))
        print('Mean antenna factor : ' + str(np.mean(np.sqrt(f_p**2 + f_x**2))))
        self.f_p[ifo] = f_p[0]
        self.f_x[ifo] = f_x[0]
        self.time_delay[ifo] = time_delay
        # Compute the strain amplitude expected in the detector
        h_strain = np.sqrt(self.alpha) * (h_p * f_p + h_x * f_x)

        hrss = np.sqrt(np.sum(h_strain**2)) * 1/4096
        self.injected_hrss = hrss

        return times, h_strain

    def to_dict(self):
        """Return a dictionary containing injection parameters."""
        inj_infos = {'waveform': self.waveform,
                     'alpha' : float(self.alpha),
                     'ra' : float(self.ra),
                     'dec': float(self.dec),
                     'iota' : float(self.iota),
                     'psi' : float(self.psi),
                     'start' : float(self.start),
                     'realstart' : float(self.realstart),
                     'injected_hrss' : float(self.injected_hrss)
                     }
        return inj_infos


    def save(self, filename):
        """Save a dictionary containing injection parameters into a yaml file.
        """
        inj_infos = self.to_dict()

        with open(filename, 'w') as f:
            yaml.dump(inj_infos, f)

    @classmethod
    def load_dict(cls, filename):
        """Load a yaml file into a dictionary"""
        inj_params = read_yaml(filename)
        return inj_params

def generate_injection_times(windows, N_inj, duration):
    """Generates random starting times for injections.

    Parameters
    ----------
    windows : [Nx2] numpy array of floats
        Array containing windows start and end times.
    N_inj : int
        Number of injection times to generate
    duration : float
        Duration of the longest waveform to inject.

    Returns
    -------
    times : numpy array of floats
        Array containing injection times

    Notes
    -----
    Times are randomly generated with a uniform distribution.
    The 'duration' parameter is used to control that waveforms are injected within segments.
    """

    start = windows[0,0]
    stop = windows[-1,1]

    N = 0
    times = np.empty(0)

    while N < N_inj :
        t = np.random.random()*(stop-start) + start
        good_time = valid_time(t, windows, duration)
        if good_time == True:
            times = np.append(times, t)
            N = N + 1

    return times

def valid_time(t, windows, duration):

    start_ok = False
    stop_ok = False
    # Loop over segments
    for i, w in enumerate(windows) :
        if t >= w[0] and t <= w[1] :
            start_ok = True
        if t + duration >= w[0] and t + duration <= w[1] :
            stop_ok = True
    if start_ok == True and stop_ok == True:
        return True

    return False


def generate_injection_parameters(p):
    """Generates a set of parameters for an injection (sky localization, polarization, amplitude...)

    Parameters
    ----------
    p : dict
        Dictionnary containing instructions to generate the parameters.

    Returns
    -------
    inj_params : dict
        Dictionnary containing injection parameters
    """

    if p['INJ']['RA'] == 'random':
        ra = np.random.random() * 24
    else:
        ra = p['INJ']['RA']

    if p['INJ']['DEC'] == 'random':
        dec = (180 / np.pi) * (np.arccos(1-2*np.random.random()) - np.pi/2)
    else:
        dec = p['INJ']['DEC']

    if p['INJ']['PSI'] == 'random':
        psi = np.arccos(1 - 2 * np.random.random())
    else:
        psi = p['INJ']['PSI']

    if p['INJ']['IOTA'] == 'random':
        iota = 2 * np.pi * np.random.random()   # rad
    else:
        iota = p['INJ']['IOTA']

    inj_params = {
            'WVF': p['INJ']['WVF'],
            'ALPHA': p['INJ']['ALPHA'],
            'START': p['INJ']['START'],
            'RA': ra,
            'DEC': dec,
            'IOTA': iota,
            'PSI': psi
            }
    if 'T0' in p:
        inj_params['T0'] = p['T0']

    return inj_params

# Not used
def generate_adhoc_waveform(waveform):

    p = read_inj_params(waveform)
    f0 = p['F0']
    fdot = p['FDOT']
    fddot = p['FDDOT']
    hrss = p['HRSS']

    t = np.arange(0, p['DURATION'], 1/p['FS'])
    phi_t = f0*t + (1.0/2.0)*fdot*t**2 + (1.0/6.0)*fddot*t**3
    h_p = hrss * np.cos(2*np.pi*phi_t)
    h_x = hrss * np.sin(2*np.pi*phi_t)

    return np.array([h_p, h_x])





