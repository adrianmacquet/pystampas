#!/usr/bin/env python3i
# -*- coding: utf-8 -*-
"""
Trigger class represents a coherent trigger.
"""

from itertools import combinations
import numpy as np
from loguru import logger

from pystampas.ftmap import FTmap

# Custom dtypes for numpy structured arrays
trigger_2det_type = np.dtype([('p_lambda', float),('L_lambda', float), ('snr_gamma', float),\
                              ('Lambda', float), ('snr1', float), \
                              ('snr2', float), ('start1', float), ('start2', float), ('duration', float),\
                              ('fmin', float), ('fmax', float), ('ra', float), ('dec', float), \
                              ('snrfrac1', float), ('snrfrac2', float),('residual', float), \
                              ('ifo1', '<U10'), ('ifo2', '<U10'),('ftmap', '<U100')])
                              
trigger_3det_type = np.dtype([('p_lambda', float),('L_lambda', float), ('snr_gamma', float), \
                              ('Lambda', float),('snr1', float), \
                              ('snr2', float),  ('snr3', float), ('start1', float),\
                              ('start2', float), ('start3', float),('fmin', float), \
                              ('fmax', float), ('ra', float), ('dec', float), \
                              ('snrfrac1', float), ('snrfrac2', float),  ('snrfrac3', float) ,\
                              ('residual', float), ('ifo1', '<U10'), ('ifo2', '<U10'),\
                              ('ifo3', '<U10')])

trigger_2detXGB_type = np.dtype([('p_lambda', float), ('L_lambda', float), ('snr_gamma', float),\
                              ('Lambda', float), ('snr1', float), \
                              ('snr2', float), ('start1', float), ('start2', float), ('duration', float),\
                              ('fmin', float), ('fmax', float), ('ra', float), ('dec', float), \
                              ('snrfrac1', float), ('snrfrac2', float),('residual', float), \
                              ('ifo1', '<U10'), ('ifo2', '<U10'),('ftmap', '<U100'), ('chi', float), ('p_chi', float)])
                              
trigger_3detXGB_type = np.dtype([('p_lambda', float), ('L_lambda', float), ('snr_gamma', float), \
                              ('Lambda', float),('snr1', float), \
                              ('snr2', float),  ('snr3', float), ('start1', float),\
                              ('start2', float), ('start3', float),('fmin', float), \
                              ('fmax', float), ('ra', float), ('dec', float), \
                              ('snrfrac1', float), ('snrfrac2', float),  ('snrfrac3', float) ,\
                              ('residual', float), ('ifo1', '<U10'), ('ifo2', '<U10'),\
                              ('ifo3', '<U10'), ('chi', float), ('p_chi', float)])
    
class Trigger(FTmap):
    """Represent a GW trigger.
    
    A trigger is a set of coherent pixels from a ft-map with metadata such as duration,
    frequency, ranking statistic...
    
    Methods
    -------
    
    """
    def __init__(self, data=None, **kwargs):
        super().__init__()

    def update_statistics(self, ftmap1, ftmap2, ra, dec, ifo1, ifo2):
        
        temp_ftmap1 = np.copy(ftmap1)
        temp_ftmap2 = np.copy(ftmap2)
    
        start_ftmap2 = ftmap2.t0.value
        temp_ftmap2.t0 = temp_ftmap1.t0
        
        temp_ftmap1 = temp_ftmap1.crop(self.xspan[0], self.xspan[1])
        temp_ftmap1 = temp_ftmap1.crop_frequencies(self.yspan[0], self.yspan[1])

        temp_ftmap2 = temp_ftmap2.crop(self.xspan[0], self.xspan[1])
        temp_ftmap2 = temp_ftmap2.crop_frequencies(self.yspan[0], self.yspan[1])

        zeros = np.where(self.value == 0)
        temp_ftmap1[zeros] = 0
        temp_ftmap2[zeros] = 0
        
        snr1 = np.sum(temp_ftmap1.abs().value**2)
        snr2 = np.sum(temp_ftmap2.abs().value**2)

        
        ftmaps = [temp_ftmap1, temp_ftmap2]

        offset = self.t0.value - ftmap1.t0.value
        self.starts = [self.t0.value, start_ftmap2 + offset]        
        self.duration = self.xspan[1] - self.xspan[0]
        self.compute_plambda(ftmaps)
        self.compute_llambda()
        self.snr_gamma = np.sum(self.value)
        # Compute true number of pixels
        pixs = self.value.flatten()
        pixs = pixs[pixs!=0]
        self.true_npix = len(pixs)
        self.Lambda = self.compute_Lambda()
        self.snrs = [snr1, snr2]
        self.fmin = self.yspan[0]
        self.fmax = self.yspan[1]
        self.ra = ra
        self.dec = dec
        self.snrfracs = [0,0]
        self.ifos = [ifo1, ifo2]
        self.coherent_ftmap = ''
        
    def to_tuple(self, n_det=2):
        """Export trigger main characteristics to a tuple.
        
        Tuples are to be saved later in a numpy structured array.
        """
        if 'coherent_ftmap' not in vars(self):
            self.coherent_ftmap = 'unsaved'
        if n_det == 2:
        
            trigger_characs = (self.p_lambda, self.L_lambda, self.snr_gamma,\
                               self.Lambda, self.snrs[0], self.snrs[1], \
                               self.starts[0], self.starts[1], self.duration, \
                               self.fmin, self.fmax, self.ra, self.dec, \
                               self.snrfracs[0], self.snrfracs[1], \
                               self.residual, self.ifos[0], self.ifos[1], \
                               self.coherent_ftmap)
        
        elif n_det == 3:
        
            trigger_characs = (self.p_lambda, self.L_lambda, self.snr_gamma, \
                               self.Lambda, self.snrs[0], self.snrs[1], \
                               self.snrs[2], self.starts[0], self.starts[1], \
                               self.starts[2], self.fmin, self.fmax, self.ra, \
                               self.dec, self.snrfracs[0], self.snrfracs[1],\
                               self.snrfracs[2], self.residual, self.ifos[0], \
                               self.ifos[1], self.ifos[2])
            
        return trigger_characs

    # Define various detection statistics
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
        self.p_lambda = p_lambda
        return p_lambda        

    def compute_llambda(self):
        
        snr_gamma = max(self.snr_gamma, 1)
        #snr_gamma = 10
        L_lambda = np.log10(snr_gamma) / self.residual
        self.L_lambda = L_lambda
        return L_lambda
    
    def compute_Lambda(self):

        n_pix = max(self.true_npix, 1)
        
        Lambda = self.snr_gamma / np.sqrt(n_pix)
        self.Lambda = Lambda
        return Lambda
    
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
        logger.debug('Trigger build function: targeted')
        logger.debug('Minilag shift: ' + str(shift))
        #  Save starting time / SNRfrac in each detector (SNRfrac computed with 1Hz bins)
        starts = np.zeros(len(ifos))
        snrfracs = np.zeros(len(ifos))
        for i in range(n_ifos):
            starts[i] = ftmaps[i].t0.value
            snrfracs[i] = ftmaps[i].compute_snrfrac(nbins=1/ftmaps[i].dt.value)
        
        # Do mini-lag if requested
        if shift != None:
            logger.debug('Run minilag with shift ' + str(shift))
            
            new_ftmaps = np.zeros(n_ifos, dtype=FTmap)
            new_ftmaps[0] = ftmaps[0].copy()
            for i in range(1, n_ifos):
                new_ftmaps[i] = np.roll(ftmaps[i], shift, axis=0)
                starts[i] += shift * new_ftmaps[i].dt.value
                new_ftmaps[i].t0 = new_ftmaps[0].t0
                new_ftmaps[i] = new_ftmaps[i].crop(new_ftmaps[0].xspan[0], new_ftmaps[0].xspan[1])

        else:
            logger.debug('No minilags')

            new_ftmaps = ftmaps
            for i in range(1, n_ifos):
                new_ftmaps[i].t0 = new_ftmaps[0].t0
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
        # Compute true number of pixels
        pixs = ftmaps[0].abs().value.flatten()
        pixs = pixs[pixs!=0]
        coherent_trigger.true_npix = len(pixs)

        # Compute detection statistic
        p_lambda = coherent_trigger.compute_plambda(new_ftmaps)
        _ = coherent_trigger.compute_llambda()
        _ = coherent_trigger.compute_Lambda()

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
        

        
        # Check for zeros in other ftmaps
        for i in range(1, len(new_ftmaps)):
            snr = np.sum(new_ftmaps[i].abs().value**2) 
            if snr == 0 or snr < 1e-3:
                logger.warning('No data in ifo ' + str(i) + '. Set null trigger')
                coherent_trigger.p_lambda = 0
                coherent_trigger.residual = 0
                coherent_trigger.L_lambda = 0
                coherent_trigger.snrs[1] = 0

        return coherent_trigger
    
    @classmethod
    def build_allsky(cls, ftmaps, ifos, n_sky_positions, shift=None, return_all=False):
        """Build a coherent Trigger from single-detector ft-maps from several
        detectors.
        
        Test several values of sky position and select the one that gives the
        largest values of SNR_gamma. 
        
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
            
        Note
        ----
        Works with an arbitrary number of detectors.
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
                
        # Select random positions uniformly in the sky
        import time 
        t = time.time()*1000
        np.random.seed(int(t) % 2**32)
        ras = np.random.random(n_sky_positions) * 24   # [Hr]
        decs = (180 / np.pi) * (np.arccos(1 - 2 * np.random.random(n_sky_positions)) - np.pi / 2) # [Deg]
        snr_max = np.NINF
        ra_max = np.nan
        dec_max = np.nan
        count = 0        
        snrs = np.zeros(n_sky_positions)
        
        # Build cross-correlated ft-map for each sky position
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
        # Compute true number of pixels
        pixs = ftmaps[0].abs().value.flatten()
        pixs = pixs[pixs!=0]
        coherent_trigger.true_npix = len(pixs)

        # Compute detection statistic
        p_lambda = coherent_trigger.compute_plambda(new_ftmaps)
        _ = coherent_trigger.compute_llambda()
        _ = coherent_trigger.compute_Lambda()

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
        for i in range(1, len(new_ftmaps)):
            snr = np.sum(new_ftmaps[i].abs().value**2) 
            if snr == 0 or snr < 1e-3:
                logger.warning('No data in ifo ' + str(i) + '. Set null trigger')
                coherent_trigger.p_lambda = 0
                coherent_trigger.residual = 0
                coherent_trigger.L_lambda = 0
                coherent_trigger.snrs[1] = 0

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
                new_ftmaps[i].t0 = new_ftmaps[0].t0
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
        # Compute true number of pixels
        pixs = ftmaps[0].abs().value.flatten()
        pixs = pixs[pixs!=0]
        coherent_trigger.true_npix = len(pixs)

        # Compute detection statistic
        p_lambda = coherent_trigger.compute_plambda(new_ftmaps)
        _ = coherent_trigger.compute_llambda()
        _ = coherent_trigger.compute_Lambda()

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
        for i in range(1, len(new_ftmaps)):
            snr = np.sum(new_ftmaps[i].abs().value**2) 
            if snr == 0 or snr < 1e-3:
                logger.debug('No data in ifo ' + str(i) + '. Set null trigger')
                coherent_trigger.p_lambda = 0
                coherent_trigger.residual = 0
                coherent_trigger.L_lambda = 0
                coherent_trigger.snrs[1] = 0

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
            
        # Compute true number of pixels
        pixs = ftmaps[0].abs().value.flatten()
        pixs = pixs[pixs!=0]
        coherent_trigger.true_npix = len(pixs)

        # Compute detection statistic
        p_lambda = coherent_trigger.compute_plambda(new_ftmaps)
        _ = coherent_trigger.compute_llambda()
        _ = coherent_trigger.compute_Lambda()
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
        for i in range(1, len(new_ftmaps)):
            snr = np.sum(new_ftmaps[i].abs().value**2) 
            if snr == 0 or snr < 1e-3:
                logger.warning('No data in ifo ' + str(i) + '. Set null trigger')
                coherent_trigger.p_lambda = 0
                coherent_trigger.residual = 0
                coherent_trigger.L_lambda = 0
                coherent_trigger.snrs[1] = 0

        return coherent_trigger
    
    @classmethod
    def build_coincident(cls, ftmaps, ifos, shift=None):
        """Build a Trigger from single-detector ft-maps, without assuming
        coherent phase.
        
        Parameters
        ----------
        ftmaps : list or array of FTmaps
            Single-detector ft-maps of y_i(t;f) from each detector
        ifos : list of str
            List of detectors corresponding to each ft-map
        shift : int, optional
            Number of pixels to shift ft-maps w.r.t the first one (for mini-lags)
            
        Returns
        -------
        trigger : Trigger
            Coherent trigger
        """
        n_ifos = len(ifos)
        print('Trigger build function: coincident')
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
                new_ftmaps[i].t0 = new_ftmaps[0].t0
                new_ftmaps[i] = new_ftmaps[i].crop(new_ftmaps[0].xspan[0], new_ftmaps[0].xspan[1])

        # Set pixels outside cluster to 0
        mask = np.where(new_ftmaps[0].abs().value==0)
        for i in range(1, len(new_ftmaps)):
            new_ftmaps[i][mask] = 0
        
        snr_gamma = 0

        for i1, i2 in combinations(range(n_ifos), 2):
            snr = new_ftmaps[i1].cross_correlate(new_ftmaps[i2], ifos[i1],ifos[i2],\
                                                 filter_function='abs', filter_params={})
            snr_gamma += np.sum(snr.value)
                
        # Get final trigger ftmap
        
        coherent_trigger = Trigger(new_ftmaps[0].copy()) # Map of coherent SNR summed along pairs
        coherent_trigger[:] = 0
        
        for i1, i2 in combinations(range(n_ifos), 2):
            snr = new_ftmaps[i1].cross_correlate(new_ftmaps[i2], ifos[i1],ifos[i2], \
                                                 filter_function='abs', filter_params={})
            coherent_trigger = coherent_trigger + snr
        # Compute true number of pixels
        pixs = ftmaps[0].abs().value.flatten()
        pixs = pixs[pixs!=0]
        coherent_trigger.true_npix = len(pixs)

        # Compute detection statistic
        p_lambda = coherent_trigger.compute_plambda(new_ftmaps)
        _ = coherent_trigger.compute_llambda()
        _ = coherent_trigger.compute_Lambda()

        # Update trigger characteristics
        
        coherent_trigger.p_lambda = p_lambda
        coherent_trigger.snr_gamma = np.sum(coherent_trigger).value
        coherent_trigger.snrs = [np.sum(ftmap.abs().value**2) for ftmap in new_ftmaps]
        coherent_trigger.starts = starts
        coherent_trigger.duration = coherent_trigger.xspan[1] - coherent_trigger.xspan[0]
        coherent_trigger.fmin = coherent_trigger.yspan[0]
        coherent_trigger.fmax = coherent_trigger.yspan[1]
        coherent_trigger.ifos = ifos
        coherent_trigger.ra = 0
        coherent_trigger.dec = 0
        coherent_trigger.snrfracs = snrfracs
        

        
        # Check for zeros in other ftmaps
        for i in range(1, len(new_ftmaps)):
            snr = np.sum(new_ftmaps[i].abs().value**2) 
            if snr == 0 or snr < 1e-3:
                print('No data in ifo ' + str(i) + '. Set null trigger')
                coherent_trigger.p_lambda = 0
                coherent_trigger.residual = 0
                coherent_trigger.L_lambda = 0
                coherent_trigger.snrs[1] = 0

        return coherent_trigger
    
    
    @classmethod
    def build_delay(cls, ftmaps, ifos, n_sky_positions, shift=None, return_all=False):

        logger.debug('Test only time delays')
        logger.debug('Minilag shift: ' + str(shift))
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
        import time 
        t = time.time()*1000
        np.random.seed(int(t) % 2**32)

        #taus = np.linspace(-0.10, 0.10, n_sky_positions)
        taus = np.random.random(n_sky_positions) * 0.02 - 0.01
        snr_max = np.NINF
        tau_max = np.nan
        count = 0        
        snrs = np.zeros(n_sky_positions)
        for tau in taus:
            snr_gamma = 0
            filter_params = {'TAU': tau}

            for i1, i2 in combinations(range(n_ifos), 2):
                snr = new_ftmaps[i1].cross_correlate(new_ftmaps[i2], ifos[i1],ifos[i2],\
                                filter_function='delay', filter_params=filter_params)
                snr_gamma += np.sum(snr.value)
                
            if snr_gamma > snr_max :
                snr_max = snr_gamma
                tau_max = tau
            
            snrs[count] = snr_max
            count = count + 1

        # Get final trigger ftmap
        filter_params = {'TAU': tau_max}
        
        coherent_trigger = Trigger(new_ftmaps[0].copy()) # Map of coherent SNR summed along pairs
        coherent_trigger[:] = 0
        
        for i1, i2 in combinations(range(n_ifos), 2):
            snr = new_ftmaps[i1].cross_correlate(new_ftmaps[i2], ifos[i1],ifos[i2], \
                            filter_function='delay', filter_params=filter_params)
            snr.override_unit(coherent_trigger.unit)
            coherent_trigger = coherent_trigger + snr

        pixs = ftmaps[0].abs().value.flatten()
        pixs = pixs[pixs!=0]
        coherent_trigger.true_npix = len(pixs)
            
        # Compute detection statistic
        p_lambda = coherent_trigger.compute_plambda(new_ftmaps)
        _ = coherent_trigger.compute_llambda()
        _ = coherent_trigger.compute_Lambda()

        # Update trigger characteristics
        coherent_trigger.p_lambda = p_lambda
        coherent_trigger.snr_gamma = snr_max
        coherent_trigger.snrs = [np.sum(ftmap.abs().value**2) for ftmap in new_ftmaps]
        coherent_trigger.starts = starts
        coherent_trigger.duration = coherent_trigger.xspan[1] - coherent_trigger.xspan[0]
        coherent_trigger.fmin = coherent_trigger.yspan[0]
        coherent_trigger.fmax = coherent_trigger.yspan[1]
        coherent_trigger.ifos = ifos
        coherent_trigger.ra = tau_max
        coherent_trigger.dec = 0
        coherent_trigger.snrfracs = snrfracs
        
        if return_all == True:
            return coherent_trigger, snrs
        for i in range(1, len(new_ftmaps)):
            snr = np.sum(new_ftmaps[i].abs().value**2) 
            if snr == 0 or snr < 1e-3:
                logger.warning('No data in ifo ' + str(i) + '. Set null trigger')
                coherent_trigger.p_lambda = 0
                coherent_trigger.residual = 0
                coherent_trigger.L_lambda = 0
                coherent_trigger.snrs[1] = 0

        return coherent_trigger
