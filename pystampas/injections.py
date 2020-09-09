#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Functions related to injections.
"""

import os

import yaml
import numpy as np

from pystampas.detectors import Detector
from pystampas.params import read_inj_params

# Create class Injection to make the code cleaner ?
# Comment ok
def new_injection(det, p):
    """Generate the strain time series injected in the detector data for a given injection.

    This function generates the strain time series h(t) injected in the data from a given
    waveform (h_p(), h_x(t)), for a given source location and polarization.

    Parameters
    ----------
    ifo : str
        Name of the detector in which the waveform is injected.
    p : dict
        Dictionnary containing injection parameters.

    Returns
    -------
    times : numpy array of floats
        Array of times index.
    h_strain : numpy array of floats
        Strain time-series to inject.
    """

    # Read parameters
    cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
    with open(cfg_file, 'r') as fp:
        cfg = yaml.load(fp, Loader=yaml.FullLoader)

    inj_params = read_inj_params(p['WVF'])



    start = p['START']
    alpha = p['ALPHA']
    ifo = Detector(det)
    ra = p['RA']
    dec = p['DEC']
    iota = p['IOTA']
    psi = p['PSI']

    print('Setting up an injection at GPS time ' + str(start) + '...')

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
        h = np.transpose(generate_adhoc_waveform(p['WVF']))
    # Compute h_p and h_x in the equatorial basis
    c_psi = np.cos(2.0 * psi)
    s_psi = np.sin(2.0 * psi)
    a_p = (1.0 + np.cos(iota)**2) / 2.0
    a_x = np.cos(iota)

    h_p = a_p * c_psi * h[:,0] - a_x * s_psi * h[:,1]
    h_x = a_p * s_psi * h[:,0] + a_x * c_psi * h[:,1]

    h_p = h[:,0]
    h_x = h[:,1]

    # Compute time delay and set time vector
    time_delay = ifo.compute_delay(start, ra, dec)
    start = start + time_delay
    times = np.linspace(start, start + inj_params['DURATION'], len(h))

    print('Time delay for ifo ' + det + ' : ' + str(time_delay) + ' s.')

    # Compute antenna factors
    f_p, f_x = ifo.compute_antenna_factor(times, ra, dec)
    print('Mean antenna factor : ' + str(np.mean(np.sqrt(f_p**2 + f_x**2))))

    # Compute the strain amplitude expected in the detector
    h_strain = np.sqrt(alpha) * (h_p * f_p + h_x * f_x)

    return times, h_strain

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
        ra = p['INJS']['RA']

    if p['INJ']['DEC'] == 'random':
        dec = (180 / np.pi) * (np.arccos(1-2*np.random.random()) - np.pi/2)
    else:
        dec = p['INJS']['DEC']

    if p['INJ']['PSI'] == 'random':
        psi = np.arccos(1 - 2 * np.random.random())
    else:
        psi = p['INJS']['PSI']

    if p['INJ']['IOTA'] == 'random':
        iota = 2 * np.pi * np.random.random()   # rad
    else:
        iota = p['INJS']['IOTA']

    inj_params = {
            'WVF': p['INJ']['WVF'],
            'ALPHA': p['INJ']['ALPHA'],
            'START': p['INJ']['START'],
            'RA': ra,
            'DEC': dec,
            'IOTA': iota,
            'PSI': psi
            }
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


#class Injection:
#
#    def __init__(self, ifo, params):
#
#        self.waveform = params['WVF']
#        self.start = params['START']
#        self.alpha = params['ALPHA']
#        self.ra = params['RA']
#        self.dec = params['DEC']
#        self.iota = params['IOTA']
#        self.psi = params['PSI']
#        self.detector = Detector(ifo)
#        self.informations = read_inj_params(self.waveform)
#
#        t, h = self.generate_time_series()
#        self.times = t
#        self.h_strain = h
#
#    def generate_time_series(self):
#        """Generate the strain time series injected in the detector data for a given injection.
#
#        This function generates the strain time series h(t) injected in the data from a given
#        waveform (h_p(), h_x(t)), for a given source location and polarization.
#
#        Returns
#        -------
#        times : numpy array of floats
#            Array of times index.
#        h_strain : numpy array of floats
#            Strain time-series to inject.
#
#        Notes
#        -----
#        Also add time delay and mean antenna response to attributes
#        """
#
#        # Read parameters
#        cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
#        with open(cfg_file, 'r') as fp:
#            cfg = yaml.load(fp, Loader=yaml.FullLoader)
#
#        inj_params = read_inj_params(self.waveform)
#
#
#        print('Setting up an injection at GPS time ' + str(self.start) + '...')
#
#        # Get injection data : h_p, h_x
#        if inj_params['TYPE'] == 'file':
#            data_file = os.environ.get('STAMPASDIR') + '/' + cfg['WVF_FOLDER'] + '/' + inj_params['DATA']
#            try:
#                h = np.loadtxt(data_file)
#                if h.shape[1] == 3: # Some wvf files have a time column
#                    h = h[:, 1:3]
#            except OSError:
#                print('Error : cannot read injection file ' + data_file + '.')
#        else :
#            h = np.transpose(generate_adhoc_waveform(self.waveform))
#        # Compute h_p and h_x in the equatorial basis
#        c_psi = np.cos(2.0 * self.psi)
#        s_psi = np.sin(2.0 * self.psi)
#        a_p = (1.0 + np.cos(self.iota)**2) / 2.0
#        a_x = np.cos(self.iota)
#
#        h_p = a_p * c_psi * h[:,0] - a_x * s_psi * h[:,1]
#        h_x = a_p * s_psi * h[:,0] + a_x * c_psi * h[:,1]
#
#        h_p = h[:,0]
#        h_x = h[:,1]
#
#        # Compute time delay and set time vector
#        time_delay = self.detector.compute_delay(self.start, self.ra, self.dec)
#        self.start = self.start + time_delay
#        times = np.linspace(self.start, self.start + inj_params['DURATION'], len(h))
#
#        print('Time delay for ifo ' + self.detector.name + ' : ' + str(time_delay) + ' s.')
#
#        # Compute antenna factors
#        f_p, f_x = self.detector.compute_antenna_factor(times, self.ra, self.dec)
#
#        print('Mean antenna factor : ' + str(np.mean(np.sqrt(f_p**2 + f_x**2))))
#        self.antenna_response = np.mean(np.sqrt(f_p**2 + f_x**2))
#        self.time_delay = time_delay
#        # Compute the strain amplitude expected in the detector
#        h_strain = np.sqrt(self.alpha) * (h_p * f_p + h_x * f_x)
#
#        return times, h_strain
#




