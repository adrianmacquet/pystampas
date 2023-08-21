
import unittest

import numpy as np

from gwpy.timeseries import TimeSeries

from pystampas.ftmap import FTmap

class TestFTmap(unittest.TestCase):
    
    def setUp(self):    
        
        self.t_start = 1185580818
        self.t_end = self.t_start + 512
        self.fmin = 20.0
        self.fmax = 2000.0
        
        duration = 512 + 32
        fs = 4096
        n_points = int(duration * fs)
        
        self.tsd = TimeSeries(np.random.normal(size=n_points), t0=self.t_start - 16, sample_rate=fs)
        ftmap = FTmap.build(self.tsd, self.t_start, self.t_end, 1, 1, self.fmin, self.fmax)
        self.ftmap = ftmap
        
    def test_build_ftmap(self):
        
        dt = 1.0
        df = 1.0
        ftmap = FTmap.build(self.tsd, self.t_start, self.t_end, dt, df, self.fmin, self.fmax)

        self.assertEqual(ftmap.xspan[0], self.t_start)
        self.assertEqual(ftmap.xspan[1], self.t_end)
        self.assertEqual(ftmap.yspan[0], self.fmin)
        self.assertEqual(ftmap.yspan[1], self.fmax)
        self.assertEqual(ftmap.dt.value, dt / 2)
        
        del ftmap
        
    def test_crop_ftmap(self):
        
        new_start = self.t_start + 10
        new_end = self.t_start + 45
        
        new_ftmap = self.ftmap.crop(new_start, new_end)
        self.assertEqual(new_ftmap.xspan[0], new_start)
        self.assertEqual(new_ftmap.xspan[1], new_end)
        
        new_fmin = 40
        new_fmax = 150
        new_ftmap_2 = self.ftmap.crop_frequencies(new_fmin, new_fmax)
        self.assertEqual(new_ftmap_2.yspan[0], new_fmin)
        self.assertEqual(new_ftmap_2.yspan[1], new_fmax)

        del new_ftmap
        del new_ftmap_2
        
    def test_apply_hot_pixel_cut(self):
        
        thr = 1
        self.ftmap.apply_hot_pixel_cut(thr)
        self.assertTrue(np.all(self.ftmap.abs().value <= thr * 1.001))
    
    def test_notch_frequencies(self):
        
        frequency_bins = np.array([59,60, 243])
        self.ftmap.notch_frequencies(frequency_bins, fill_value=0)
        
        ftmap = self.ftmap.abs().value
        val_59 = np.max(ftmap[:,39])
        val_60 = np.max(ftmap[:,40])
        val_243 = np.max(ftmap[:,223])

        self.assertEqual(val_59, 0)
        self.assertEqual(val_60, 0)
        self.assertEqual(val_243, 0)

if __name__ == '__main__':
    unittest.main()