#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Aug 21 14:20:52 2023

@author: amacquet
"""

import unittest

from pystampas.params import read_yaml
from pystampas.injections import Injection
from pystampas.preproc import preproc_for_one_window

class TestPreproc(unittest.TestCase):
    
    def setUp(self):    
        params = read_yaml('data/inj.yml')
        params['INJ']['WVF'] = 'adiA'
        params['INJ']['ALPHA'] = 0.1
        params['INJ']['START'] = 1185580818 + 30
        params['INJ']['RA'] = 17.8
        params['INJ']['DEC'] = -59.5
        params['INJ']['IOTA'] = 1.4
        params['INJ']['PSI'] = 0.8

        self.params = params
        self.t_start = 1185580818
        self.t_end = self.t_start + 512
        self.ifo = 'H1'
        self.inj = Injection(params['INJ'])
        
    def test_preproc_for_one_window(self):
        
        ftmaps = preproc_for_one_window(self.ifo, self.t_start, self.t_end, self.params,\
                                        inj=self.inj)
        
        self.assertEqual(len(ftmaps), len(self.params['DELTA_T']))
        
        for ftmap in ftmaps:
            # Check boundaries of ftmap
            self.assertEqual(ftmap.xspan[0], self.t_start)
            self.assertEqual(ftmap.xspan[1], self.t_end)
            self.assertEqual(ftmap.yspan[0], self.params['FMIN'])
            self.assertEqual(ftmap.yspan[1], self.params['FMAX'])


if __name__ == '__main__':
    unittest.main()