#!/usr/bin/env python3i
# -*- coding: utf-8 -*-
"""
Trigger class represents a coherent trigger.
"""

from itertools import combinations
import numpy as np
import pandas as pd

from pystampas.ftmap import FTmap

# Custom dtypes for numpy structured arrays
trigger_2det_type = np.dtype([('p_lambda', float),('L_lambda', float), ('snr_gamma', float), ('snr1', float), \
                              ('snr2', float), ('start1', float), ('start2', float), ('duration', float),\
                              ('fmin', float), ('fmax', float), ('ra', float), ('dec', float), \
                              ('snrfrac1', float), ('snrfrac2', float),('residual', float), \
                              ('ifo1', '<U10'), ('ifo2', '<U10'),('ftmap', '<U100')])
                              
trigger_3det_type = np.dtype([('p_lambda', float),('L_lambda', float), ('snr_gamma', float), ('snr1', float), \
                              ('snr2', float),  ('snr3', float), ('start1', float),\
                              ('start2', float), ('start3', float),('fmin', float), \
                              ('fmax', float), ('ra', float), ('dec', float), \
                              ('snrfrac1', float), ('snrfrac2', float),  ('snrfrac3', float) ,\
                              ('residual', float), ('ifo1', '<U10'), ('ifo2', '<U10'),\
                              ('ifo3', '<U10')])

class Trigger(FTmap):
    """Represent a GW trigger.
    
    A trigger is a set of coherent pixels from a ft-map with metadata such as duration,
    frequency, ranking statistic...
    
    Methods
    -------
    
    """
    def __init__(self, data=None, **kwargs):
        super().__init__()

    def to_tuple(self, n_det=2):
        """Export trigger main characteristics to a tuple.
        
        Tuples are to be saved later in a numpy structured array.
        """
        if 'coherent_ftmap' not in vars(self):
            self.coherent_ftmap = 'unsaved'
        if n_det == 2:
        
            trigger_characs = (self.p_lambda, self.L_lambda, self.snr_gamma, self.snrs[0], self.snrs[1], \
                               self.starts[0], self.starts[1], self.duration, self.fmin, self.fmax, self.ra, \
                               self.dec, self.snrfracs[0], self.snrfracs[1], self.residual, self.ifos[0], self.ifos[1], self.coherent_ftmap)
        
        elif n_det == 3:
        
            trigger_characs = (self.p_lambda, self.L_lambda, self.snr_gamma, self.snrs[0], self.snrs[1], \
                                self.snrs[2], self.starts[0], self.starts[1],  self.starts[2], \
                                self.fmin, self.fmax, self.ra, self.dec, self.snrfracs[0],\
                                self.snrfracs[1],  self.snrfracs[2], self.residual,\
                                self.ifos[0], self.ifos[1], self.ifos[2])
            
        return trigger_characs

    def compute_plambda(self, ftmaps):
        """Compute the coherent ranking statistic p_lambda of the trigger.
        
        Parameters
        ----------
        ftmaps : list or array of FTmaps
            Single-detector ft-maps of y_i(t;f) from each detector
        
        Returns
        -------
        p_lambda : float
            Ranking statistic
        """
        n_ifos = len(ftmaps)
        n_pairs = int(n_ifos * (n_ifos - 1) / 2)
        snr_gamma = self.sum().value
        self.snr_gamma = snr_gamma
        residual_energies = np.zeros(n_ifos)
        for i in range(n_ifos):
            single_ifo_energy = np.sum(ftmaps[i].abs().value**2) # E_i
            residual_energy = np.abs(self.value / n_pairs - ftmaps[i].abs().value**2) # E_i^res
            residual_energies[i] = np.sum(residual_energy) /single_ifo_energy
        
        lambda_statistic = snr_gamma / (snr_gamma + np.sum(residual_energies))
        p_lambda = -np.log10(np.abs(1-lambda_statistic))
        self.residual = np.sum(residual_energies)
        return p_lambda        

    def compute_llambda(self):
        
        snr_gamma = max(self.snr_gamma, 1)
        #snr_gamma = 10
        L_lambda = np.log10(snr_gamma) / self.residual
        self.L_lambda = L_lambda
        return L_lambda
    
    @classmethod
    def build_targeted(cls, ftmaps, ifos, ra, dec, t0=None, shift=None):
        """Build a coherent Trigger from single-detector ft-maps, assuming known sky position.
        
        Parameters
        ----------
        ftmaps : list or array of FTmaps
            Single-detector ft-maps of y_i(t;f) from each detector
        ifos : list of str
            List of detectors corresponding to each ft-map
        ra : float
            Right ascension [Hrs]
        dec : float
            Declination [deg]
        t0 : float, optional
            GPS time of the targeted event
        shift : int, optional
            Number of pixels to shift ft-maps w.r.t the first one (for mini-lags)
            
        Returns
        -------
        trigger : Trigger
            Coherent trigger
        """
        n_ifos = len(ifos)
        print('Trigger build function: targeted)')
        print('Minilag shift: ' + str(shift))
        #  Save starting time / SNRfrac in each detector (SNRfrac computed with 1Hz bins)
        starts = np.zeros(len(ifos))
        snrfracs = np.zeros(len(ifos))
        for i in range(n_ifos):
            starts[i] = ftmaps[i].t0.value
            snrfracs[i] = ftmaps[i].compute_snrfrac(nbins=1/ftmaps[i].dt.value)
        # Do mini-lag if requested
        if shift != None:
            print('Run minilag with shift ' + str(shift))
            
            new_ftmaps = np.zeros(n_ifos, dtype=FTmap)
            new_ftmaps[0] = ftmaps[0].copy()
            for i in range(1, n_ifos):
                new_ftmaps[i] = np.roll(ftmaps[i], shift, axis=0)
                starts[i] += shift * new_ftmaps[i].dt.value
                new_ftmaps[i].t0 = new_ftmaps[0].t0
                new_ftmaps[i] = new_ftmaps[i].crop(new_ftmaps[0].xspan[0], new_ftmaps[0].xspan[1])

        else:
            print('No minilags')
            new_ftmaps = ftmaps
            for i in range(1, n_ifos):
                new_ftmaps[i] = new_ftmaps[i].crop(new_ftmaps[0].xspan[0], new_ftmaps[0].xspan[1])

        # Set pixels outside cluster to 0
        mask = np.where(new_ftmaps[0].abs().value==0)
        for i in range(1, len(new_ftmaps)):
            new_ftmaps[i][mask] = 0

        snr_gamma = 0
        filter_params = {'RA': ra, 'DEC': dec, 'T0': t0}

        for i1, i2 in combinations(range(n_ifos), 2):
            snr = new_ftmaps[i1].cross_correlate(new_ftmaps[i2], ifos[i1],ifos[i2],\
                            filter_function='unpolarized', filter_params=filter_params)
            snr_gamma += np.sum(snr.value)
                
        # Get final trigger ftmap
        filter_params = {'RA': ra, 'DEC': dec, 'T0': t0}
        
        coherent_trigger = Trigger(new_ftmaps[0].copy()) # Map of coherent SNR summed along pairs
        coherent_trigger[:] = 0
        
        for i1, i2 in combinations(range(n_ifos), 2):
            snr = new_ftmaps[i1].cross_correlate(new_ftmaps[i2], ifos[i1],ifos[i2], \
                            filter_function='unpolarized', filter_params=filter_params)
            coherent_trigger = coherent_trigger + snr
        
        # Compute detection statistic
        p_lambda = coherent_trigger.compute_plambda(new_ftmaps)
        _ = coherent_trigger.compute_llambda()
        # Update trigger characteristics
        
        coherent_trigger.p_lambda = p_lambda
        coherent_trigger.snr_gamma = np.sum(coherent_trigger).value
        coherent_trigger.snrs = [np.sum(ftmap.abs().value**2) for ftmap in new_ftmaps]
        coherent_trigger.starts = starts
        coherent_trigger.duration = coherent_trigger.xspan[1] - coherent_trigger.xspan[0]
        coherent_trigger.fmin = coherent_trigger.yspan[0]
        coherent_trigger.fmax = coherent_trigger.yspan[1]
        coherent_trigger.ifos = ifos
        coherent_trigger.ra = ra
        coherent_trigger.dec = dec
        coherent_trigger.snrfracs = snrfracs
        
        return coherent_trigger
    @classmethod
    def build_allsky(cls, ftmaps, ifos, n_sky_positions, shift=None, return_all=False):
        """Build a coherent Trigger from single-detector ft-maps.
        
        Parameters
        ----------
        ftmaps : list or array of FTmaps
            Single-detector ft-maps of y_i(t;f) from each detector
        ifos : list of str
            List of detectors corresponding to each ft-map
        n_sky_positions : int
            Number of sky positions tested
        shift : int
            Number of pixels to shift ft-maps w.r.t the first one (for mini-lags)
            
        Returns
        -------
        trigger : Trigger
            Coherent trigger
        """

        print('Trigger build function: allsky')
        print('Minilag shift: ' + str(shift))
        n_ifos = len(ifos)
        
        #  Save starting time / SNRfrac in each detector (SNRfrac computed with 1Hz bins)
        starts = np.zeros(len(ifos))
        snrfracs = np.zeros(len(ifos))
        for i in range(n_ifos):
            starts[i] = ftmaps[i].t0.value
            snrfracs[i] = ftmaps[i].compute_snrfrac(nbins=1/ftmaps[i].dt.value)
        # Do mini-lag if requested
        if shift != None:
            new_ftmaps = np.zeros(n_ifos, dtype=FTmap)
            new_ftmaps[0] = ftmaps[0].copy()
            for i in range(1, n_ifos):
                new_ftmaps[i] = np.roll(ftmaps[i], shift, axis=0)
                starts[i] += shift * new_ftmaps[i].dt.value
                new_ftmaps[i].t0 = new_ftmaps[0].t0
                new_ftmaps[i] = new_ftmaps[i].crop(new_ftmaps[0].xspan[0], new_ftmaps[0].xspan[1])

        else:
            new_ftmaps = ftmaps
            for i in range(1, n_ifos):
                new_ftmaps[i].t0 = new_ftmaps[0].t0
                new_ftmaps[i] = new_ftmaps[i].crop(new_ftmaps[0].xspan[0], new_ftmaps[0].xspan[1])

        for i in range(n_ifos):
            snrfracs[i] = new_ftmaps[i].compute_snrfrac(nbins=1/ftmaps[i].dt.value)

        # Set pixels outside cluster to 0
        mask = np.where(new_ftmaps[0].abs().value==0)
        for i in range(1, len(new_ftmaps)):
            new_ftmaps[i][mask] = 0
                
        # Select random positions uniformly in the sky
        ras = np.random.random(n_sky_positions) * 24   # [Hr]
        decs = (180 / np.pi) * (np.arccos(1 - 2 * np.random.random(n_sky_positions)) - np.pi / 2) # [Deg]
        snr_max = np.NINF
        ra_max = np.nan
        dec_max = np.nan
        count = 0        
        snrs = np.zeros(n_sky_positions)
            
        for ra, dec in zip(ras, decs):
            snr_gamma = 0
            filter_params = {'RA': ra, 'DEC': dec}

            for i1, i2 in combinations(range(n_ifos), 2):
                snr = new_ftmaps[i1].cross_correlate(new_ftmaps[i2], ifos[i1],ifos[i2],\
                                filter_function='unpolarized', filter_params=filter_params)
                snr_gamma += np.sum(snr.value)
                
            if snr_gamma > snr_max :
                snr_max = snr_gamma
                ra_max = ra
                dec_max = dec
            
            snrs[count] = snr_max
            count = count + 1

        # Get final trigger ftmap
        filter_params = {'RA': ra_max, 'DEC': dec_max}
        
        coherent_trigger = Trigger(new_ftmaps[0].copy()) # Map of coherent SNR summed along pairs
        coherent_trigger[:] = 0
        
        for i1, i2 in combinations(range(n_ifos), 2):
            snr = new_ftmaps[i1].cross_correlate(new_ftmaps[i2], ifos[i1],ifos[i2], \
                            filter_function='unpolarized', filter_params=filter_params)
            snr.override_unit(coherent_trigger.unit)
            coherent_trigger = coherent_trigger + snr
        
        # Compute detection statistic
        p_lambda = coherent_trigger.compute_plambda(new_ftmaps)
        _ = coherent_trigger.compute_llambda()

        # Update trigger characteristics
        coherent_trigger.p_lambda = p_lambda
        coherent_trigger.snr_gamma = snr_max
        coherent_trigger.snrs = [np.sum(ftmap.abs().value**2) for ftmap in new_ftmaps]
        coherent_trigger.starts = starts
        coherent_trigger.duration = coherent_trigger.xspan[1] - coherent_trigger.xspan[0]
        coherent_trigger.fmin = coherent_trigger.yspan[0]
        coherent_trigger.fmax = coherent_trigger.yspan[1]
        coherent_trigger.ifos = ifos
        coherent_trigger.ra = ra_max
        coherent_trigger.dec = dec_max
        coherent_trigger.snrfracs = snrfracs
        
        if return_all == True:
            return coherent_trigger, snrs

        return coherent_trigger
    @classmethod
    def build_targeted_polarized(cls, ftmaps, ifos, ra, dec, iota, psi, t0=None, shift=None):
        """Build a coherent Trigger from single-detector ft-maps, assuming known sky position.
        
        Parameters
        ----------
        ftmaps : list or array of FTmaps
            Single-detector ft-maps of y_i(t;f) from each detector
        ifos : list of str
            List of detectors corresponding to each ft-map
        ra : float
            Right ascension [Hrs]
        dec : float
            Declination [deg]
        t0 : float, optional
            GPS time of the targeted event
        shift : int, optional
            Number of pixels to shift ft-maps w.r.t the first one (for mini-lags)
            
        Returns
        -------
        trigger : Trigger
            Coherent trigger
        """
                
        n_ifos = len(ifos)
        
        #  Save starting time / SNRfrac in each detector (SNRfrac computed with 1Hz bins)
        starts = np.zeros(len(ifos))
        snrfracs = np.zeros(len(ifos))
        for i in range(n_ifos):
            starts[i] = ftmaps[i].t0.value
            snrfracs[i] = ftmaps[i].compute_snrfrac(nbins=1/ftmaps[i].dt.value)
        # Do mini-lag if requested
        if shift != None:
            new_ftmaps = np.zeros(n_ifos, dtype=FTmap)
            new_ftmaps[0] = ftmaps[0].copy()
            for i in range(1, n_ifos):
                new_ftmaps[i] = np.roll(ftmaps[i], shift, axis=0)
                starts[i] += shift * new_ftmaps[i].dt.value
                new_ftmaps[i].t0 = new_ftmaps[0].t0
                new_ftmaps[i] = new_ftmaps[i].crop(new_ftmaps[0].xspan[0], new_ftmaps[0].xspan[1])

        else:
            new_ftmaps = ftmaps
            for i in range(1, n_ifos):
                new_ftmaps[i] = new_ftmaps[i].crop(new_ftmaps[0].xspan[0], new_ftmaps[0].xspan[1])

        # Set pixels outside cluster to 0
        mask = np.where(new_ftmaps[0].abs().value==0)
        for i in range(1, len(new_ftmaps)):
            new_ftmaps[i][mask] = 0
        
      
        snr_gamma = 0
        filter_params = {'RA': ra, 'DEC': dec, 'T0': t0, 'IOTA' : iota, 'PSI' : psi}

        for i1, i2 in combinations(range(n_ifos), 2):
            snr = new_ftmaps[i1].cross_correlate(new_ftmaps[i2], ifos[i1],ifos[i2],\
                            filter_function='polarized', filter_params=filter_params)
            snr_gamma += np.sum(snr.value)
                
        # Get final trigger ftmap
        filter_params = {'RA': ra, 'DEC': dec, 'T0': t0, 'IOTA' : iota, 'PSI' : psi}
        
        coherent_trigger = Trigger(new_ftmaps[0].copy()) # Map of coherent SNR summed along pairs
        coherent_trigger[:] = 0
        
        for i1, i2 in combinations(range(n_ifos), 2):
            snr = new_ftmaps[i1].cross_correlate(new_ftmaps[i2], ifos[i1],ifos[i2], \
                            filter_function='polarized', filter_params=filter_params)
            coherent_trigger = coherent_trigger + snr
        
        # Compute detection statistic
        p_lambda = coherent_trigger.compute_plambda(new_ftmaps)
        _ = coherent_trigger.compute_llambda()

        # Update trigger characteristics
        coherent_trigger.p_lambda = p_lambda
        coherent_trigger.snr_gamma = np.sum(coherent_trigger).value
        coherent_trigger.snrs = [np.sum(ftmap.abs().value**2) for ftmap in new_ftmaps]
        coherent_trigger.starts = starts
        coherent_trigger.duration = coherent_trigger.xspan[1] - coherent_trigger.xspan[0]
        coherent_trigger.fmin = coherent_trigger.yspan[0]
        coherent_trigger.fmax = coherent_trigger.yspan[1]
        coherent_trigger.ifos = ifos
        coherent_trigger.ra = ra
        coherent_trigger.dec = dec
        coherent_trigger.iota = iota
        coherent_trigger.psi = psi

        coherent_trigger.snrfracs = snrfracs
        
        return coherent_trigger
    
    @classmethod
    def build_allsky_polarized(cls, ftmaps, ifos, n_trials, shift=None, return_all=False):
        """Build a coherent Trigger from single-detector ft-maps with unknown sky position
        and polarization.
        
        This function will test 'n_trials' points in the parameter space (sky position,
        polarization angle and inclination) and return the maximal value of SNR_gamma.
        
        Parameters
        ----------
        ftmaps : list or array of FTmaps
            Single-detector ft-maps of y_i(t;f) from each detector
        ifos : list of str
            List of detectors corresponding to each ft-map
        n_trials : int
            Number of points in the parameter space tested
        shift : int
            Number of pixels to shift ft-maps w.r.t the first one (for mini-lags)
            
        Returns
        -------
        trigger : Trigger
            Coherent trigger
        """

        print('Trigger build function: allsky + polarized')
        print('Minilag shift: ' + str(shift))
        n_ifos = len(ifos)
        
        #  Save starting time / SNRfrac in each detector (SNRfrac computed with 1Hz bins)
        starts = np.zeros(len(ifos))
        snrfracs = np.zeros(len(ifos))
        for i in range(n_ifos):
            starts[i] = ftmaps[i].t0.value
            snrfracs[i] = ftmaps[i].compute_snrfrac(nbins=1/ftmaps[i].dt.value)
        # Do mini-lag if requested
        if shift != None:
            new_ftmaps = np.zeros(n_ifos, dtype=FTmap)
            new_ftmaps[0] = ftmaps[0].copy()
            for i in range(1, n_ifos):
                new_ftmaps[i] = np.roll(ftmaps[i], shift, axis=0)
                starts[i] += shift * new_ftmaps[i].dt.value
                new_ftmaps[i].t0 = new_ftmaps[0].t0
                new_ftmaps[i] = new_ftmaps[i].crop(new_ftmaps[0].xspan[0], new_ftmaps[0].xspan[1])

        else:
            new_ftmaps = ftmaps
            for i in range(1, n_ifos):
                new_ftmaps[i].t0 = new_ftmaps[0].t0
                new_ftmaps[i] = new_ftmaps[i].crop(new_ftmaps[0].xspan[0], new_ftmaps[0].xspan[1])

        for i in range(n_ifos):
            snrfracs[i] = new_ftmaps[i].compute_snrfrac(nbins=1/ftmaps[i].dt.value)

        # Set pixels outside cluster to 0
        mask = np.where(new_ftmaps[0].abs().value==0)
        for i in range(1, len(new_ftmaps)):
            new_ftmaps[i][mask] = 0
                
        # Select random positions uniformly in the sky
        ras = np.random.random(n_trials) * 24   # [Hr]
        decs = (180 / np.pi) * (np.arccos(1 - 2 * np.random.random(n_trials)) - np.pi / 2) # [Deg]
        iotas = (np.arccos(1 - 2 * np.random.random(n_trials)))
        psis = np.random.random(n_trials) * 2 * np.pi
        snr_max = np.NINF
        ra_max = np.nan
        dec_max = np.nan
        iota_max = np.nan
        psi_max = np.nan

        count = 0        
        snrs = np.zeros(n_trials)
            
        for ra, dec, iota, psi in zip(ras, decs, iotas, psis):
            snr_gamma = 0
            filter_params = {'RA': ra, 'DEC': dec, 'IOTA': iota, 'PSI': psi}

            for i1, i2 in combinations(range(n_ifos), 2):
                snr = new_ftmaps[i1].cross_correlate(new_ftmaps[i2], ifos[i1],ifos[i2],\
                                filter_function='polarized', filter_params=filter_params)
                snr_gamma += np.sum(snr.value)
                
            if snr_gamma > snr_max :
                snr_max = snr_gamma
                ra_max = ra
                dec_max = dec
                iota_max = iota
                psi_max = psi
            snrs[count] = snr_max
            count = count + 1

        # Get final trigger ftmap
        filter_params = {'RA': ra_max, 'DEC': dec_max, 'IOTA': iota_max, 'PSI': psi_max}
        
        coherent_trigger = Trigger(new_ftmaps[0].copy()) # Map of coherent SNR summed along pairs
        coherent_trigger[:] = 0
        
        for i1, i2 in combinations(range(n_ifos), 2):
            snr = new_ftmaps[i1].cross_correlate(new_ftmaps[i2], ifos[i1],ifos[i2], \
                            filter_function='polarized', filter_params=filter_params)
            coherent_trigger = coherent_trigger + snr
        
        # Compute detection statistic
        p_lambda = coherent_trigger.compute_plambda(new_ftmaps)
        _ = coherent_trigger.compute_llambda()

        # Update trigger characteristics
        coherent_trigger.p_lambda = p_lambda
        coherent_trigger.snr_gamma = snr_max
        coherent_trigger.snrs = [np.sum(ftmap.abs().value**2) for ftmap in new_ftmaps]
        coherent_trigger.starts = starts
        coherent_trigger.duration = coherent_trigger.xspan[1] - coherent_trigger.xspan[0]
        coherent_trigger.fmin = coherent_trigger.yspan[0]
        coherent_trigger.fmax = coherent_trigger.yspan[1]
        coherent_trigger.ifos = ifos
        coherent_trigger.ra = ra_max
        coherent_trigger.dec = dec_max
        coherent_trigger.iota = iota_max
        coherent_trigger.psi = psi_max
        coherent_trigger.snrfracs = snrfracs
        
        if return_all == True:
            return coherent_trigger, snrs

        return coherent_trigger


    @classmethod
    def save_to_dataframe(cls, triggers, filename, form='pickle'):
        
        data = pd.DataFrame([vars(trigger) for trigger in triggers])
        data.to_pickle(filename)

    @classmethod
    def build_test(cls, ftmaps, ifos, n_sky_positions, shift=None):
        """Build a coherent Trigger from single-detector ft-maps.
        
        Parameters
        ----------
        ftmaps : list or array of FTmaps
            Single-detector ft-maps of y_i(t;f) from each detector
        ifos : list of str
            List of detectors corresponding to each ft-map
        n_sky_positions : int
            Number of sky positions tested
        shift : int
            Number of pixels to shift ft-maps w.r.t the first one (for mini-lags)
            
        Returns
        -------
        trigger : Trigger
            Coherent trigger
        """
        
        n_ifos = len(ifos)
        
        #  Save starting time / SNRfrac in each detector (SNRfrac computed with 1Hz bins)
        starts = np.zeros(len(ifos))
        snrfracs = np.zeros(len(ifos))
        for i in range(n_ifos):
            starts[i] = ftmaps[i].t0.value
            snrfracs[i] = ftmaps[i].compute_snrfrac(nbins=1/ftmaps[i].dt.value)
        # Do mini-lag if requested
        if shift != None:
            new_ftmaps = np.zeros(n_ifos, dtype=FTmap)
            new_ftmaps[0] = ftmaps[0].copy()
            for i in range(1, n_ifos):
                new_ftmaps[i] = np.roll(ftmaps[i], shift, axis=0)
                starts[i] += shift * new_ftmaps[i].dt.value
                new_ftmaps[i].t0 = new_ftmaps[0].t0
                new_ftmaps[i] = new_ftmaps[i].crop(new_ftmaps[0].xspan[0], new_ftmaps[0].xspan[1])

        else:
            new_ftmaps = ftmaps
            for i in range(1, n_ifos):
                new_ftmaps[i].t0 = new_ftmaps[0].t0
                new_ftmaps[i] = new_ftmaps[i].crop(new_ftmaps[0].xspan[0], new_ftmaps[0].xspan[1])

        for i in range(n_ifos):
            snrfracs[i] = new_ftmaps[i].compute_snrfrac(nbins=1/ftmaps[i].dt.value)

        # Set pixels outside cluster to 0
        mask = np.where(new_ftmaps[0].abs().value==0)
        for i in range(1, len(new_ftmaps)):
            new_ftmaps[i][mask] = 0
                
        # Try different phase factors

        phase = np.linspace(0, 2*np.pi, n_sky_positions)

        snr_max = np.NINF
        ra_max = np.nan
        dec_max = np.nan
        ph_max = 0
        count = 0
        for ph in phase:
            snr_gamma = 0
            count = count + 1

            for i1, i2 in combinations(range(n_ifos), 2):
                snr = np.real(new_ftmaps[i1].conjugate()*new_ftmaps[i2]*np.exp(ph*1j))
                               
                snr_gamma += np.sum(snr.value)
                
            if snr_gamma > snr_max :
                snr_max = snr_gamma
                ra_max = 0
                dec_max = 0
                ph_max = ph
        # Get final trigger ftmap
        
        coherent_trigger = Trigger(new_ftmaps[0].copy()) # Map of coherent SNR summed along pairs
        coherent_trigger[:] = 0
        
        for i1, i2 in combinations(range(n_ifos), 2):
            snr = np.real(new_ftmaps[i1].conjugate()*new_ftmaps[i2]*np.exp(ph_max*1j))
            coherent_trigger = coherent_trigger + snr
        
        # Compute detection statistic
        p_lambda = coherent_trigger.compute_plambda(new_ftmaps)
        
        # Update trigger characteristics
        coherent_trigger.p_lambda = p_lambda
        coherent_trigger.snr_gamma = snr_max
        coherent_trigger.snrs = [np.sum(ftmap.abs().value**2) for ftmap in new_ftmaps]
        coherent_trigger.starts = starts
        coherent_trigger.duration = coherent_trigger.xspan[1] - coherent_trigger.xspan[0]
        coherent_trigger.fmin = coherent_trigger.yspan[0]
        coherent_trigger.fmax = coherent_trigger.yspan[1]
        coherent_trigger.ifos = ifos
        coherent_trigger.ra = ra_max
        coherent_trigger.dec = dec_max
        coherent_trigger.snrfracs = snrfracs
        coherent_trigger.phase = ph_max
        return coherent_trigger

