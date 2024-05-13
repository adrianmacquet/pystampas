import unittest

from pystampas.injections import Injection

class TestAdhocWaveform(unittest.TestCase):
    
    def setUp(self):    
        
        self.inj_params = {
                'ALPHA': 1,
                'START': 1185580818,
                'RA': 0,
                'DEC': 0,
                'IOTA': 0,
                'PSI': 0
                }

    def testHalfSG(self):
        
        self.inj_params['WVF'] = 'halfSineGaussian-400s-450Hz'

        inj = Injection(self.inj_params)
        h = inj.generate_time_series('H1')    
        
    def testMSMagnetar(self):
        self.inj_params['WVF'] = 'msmagnetar_a'
        inj = Injection(self.inj_params)
        h = inj.generate_time_series('H1')    
    
    def testSD(self):
        self.inj_params['WVF'] = 'sd-2s-4000Hz'
        inj = Injection(self.inj_params)
        h = inj.generate_time_series('H1')
