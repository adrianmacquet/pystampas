
import unittest

import numpy as np

from pycbc.detector import Detector as Detector_pycbc

from pystampas.detectors import Detector

class TestDetector(unittest.TestCase):
    
    def setUp(self):    
        
        self.H1 = Detector('H1')
        self.L1 = Detector('H1')
        self.H1_pycbc = Detector_pycbc('H1')
        self.L1_pycbc = Detector_pycbc('H1')

    def testTimeDelay(self):
        
        t0 = 1185580818
        ra = 12.6
        dec = -59.4
        
        tau_H1 = self.H1.compute_delay(t0, ra, dec)
        tau_L1 = self.L1.compute_delay(t0, ra, dec)
        
        tau = tau_L1 - tau_H1
        tau_pycbc = self.H1_pycbc.time_delay_from_detector(self.L1_pycbc, ra * np.pi / 12, \
                                                           dec * np.pi / 180, t0)
        
        self.assertAlmostEqual(tau, tau_pycbc, places=3)
        
    def testAntennaFactors(self):
        
        t0 = 1185580818
        ra = 12.6
        dec = -59.4
        
        H1_Fp, H1_Fx = self.H1.compute_antenna_factor(t0, ra, dec)
        L1_Fp, L1_Fx = self.L1.compute_antenna_factor(t0, ra, dec)


        fpH, fxH = self.H1_pycbc.antenna_pattern(ra * np.pi / 12,  dec * np.pi / 180, np.pi/2, t0)
        fpL, fxL = self.L1_pycbc.antenna_pattern(ra * np.pi / 12,  dec * np.pi / 180, np.pi/2, t0)

        self.assertAlmostEqual(H1_Fp, fpH, places=3)
        self.assertAlmostEqual(H1_Fx, fxH, places=3)
        self.assertAlmostEqual(L1_Fp, fpL, places=3)
        self.assertAlmostEqual(L1_Fx, fxL, places=3)