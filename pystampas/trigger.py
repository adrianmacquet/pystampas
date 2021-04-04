#!/usr/bin/env python3i
# -*- coding: utf-8 -*-
"""
Created on Fri Apr  2 18:34:34 2021

@author: amacquet
"""

from itertools import combinations
import numpy as np
import pandas as pd

from pystampas.ftmap import FTmap

class Trigger(FTmap):
    """Represent a GW candidate.
    
    A trigger is a set of pixels from a coherent ft-map with metadata such as duration,
    frequency, ranking statistic.
    
    """
    def __init__(self, data=None, **kwargs):
        super().__init__()

    def compute_plambda(self, ftmaps):
        
        n_ifos = len(ftmaps)
        snr_gamma = self.sum().value

        residual_energies = np.zeros(n_ifos)
        for i in range(n_ifos):
            single_ifo_energy = np.sum(ftmaps[i].abs().value**2)
            residual_energy = np.abs(self.value / n_ifos - ftmaps[i].abs().value**2)
            residual_energies[i] = np.sum(residual_energy) /single_ifo_energy
        
        lambda_statistic = snr_gamma / (snr_gamma + np.sum(residual_energies))

        p_lambda = -np.log10(np.abs(1-lambda_statistic))
        
        return p_lambda        
                
    @classmethod
    def build_allsky(cls, ftmaps, ifos, n_sky_positions, shift):
        """Build a coherent Trigger from ft-maps from different detectors.
        """
        
        n_ifos = len(ifos)
        
        # Manage mini-lags
        if shift != None:
            new_ftmaps = np.zeros(n_ifos, dtype=FTmap)
            new_ftmaps[0] = np.copy(ftmaps[0])
            for i in range(1, n_ifos):
                new_ftmaps[i] = np.roll(ftmaps[i], shift, axis=0)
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
            
        print('Scan ' + str(n_sky_positions) + ' random sky positions', end='\r')
        
        ras = np.random.random(n_sky_positions) * 24   # [Hr]
        decs = np.arccos(np.random.random(n_sky_positions) * 2 - 1) # [Deg]
        snr_max = np.NINF
        ra_max = np.nan
        dec_max = np.nan
        for ra, dec in zip(ras, decs):
            snr_gamma = 0
            filter_params = {'RA': ra, 'DEC': dec}
            
            # Compute cross-correlation for each detector pair
            for i1, i2 in combinations(range(n_ifos), 2):
                snr = new_ftmaps[i1].cross_correlate(new_ftmaps[i2], ifos[i1],ifos[i2],\
                                filter_function='unpolarized', filter_params=filter_params)
                snr_gamma += np.sum(snr.value)
                
            if snr_gamma > snr_max :
                snr_max = snr_gamma
                ra_max = ra
                dec_max = dec

        # Get final trigger ftmap
        filter_params = {'RA': ra_max, 'DEC': dec_max}
        
        coherent_trigger = Trigger(np.copy(new_ftmaps[0]))
        coherent_trigger[:] = 0
        for i1, i2 in combinations(range(n_ifos), 2):
            snr = new_ftmaps[i1].cross_correlate(new_ftmaps[i2], ifos[i1],ifos[i2], filter_function='ulnpolarized',\
                                             filter_params=filter_params)
            coherent_trigger = coherent_trigger + snr
        
        # Compute detection statistic
        p_lambda = coherent_trigger.compute_plambda(new_ftmaps)
        
        # Update trigger characteristics
        coherent_trigger.p_lambda = p_lambda
        coherent_trigger.snr_gamma = snr_gamma
        coherent_trigger.snrs = [np.sum(ftmap.abs().value**2) for ftmap in ftmaps]
        coherent_trigger.start = coherent_trigger.xspan[0]
        coherent_trigger.stop = coherent_trigger.xspan[1]
        coherent_trigger.fmin = coherent_trigger.yspan[0]
        coherent_trigger.fmax = coherent_trigger.yspan[1]
        coherent_trigger.ifos = ifos
        coherent_trigger.ra = ra_max
        coherent_trigger.dec = dec_max
        
        return coherent_trigger

    @classmethod
    def save_to_dataframe(cls, triggers, filename, form='pickle'):
        
        data = pd.DataFrame([vars(trigger) for trigger in triggers])
        data.to_pickle(filename)


