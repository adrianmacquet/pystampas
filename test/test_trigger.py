#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Feb  4 14:00:46 2025

@author: maquet
"""

import unittest

from pystampas.cluster import Cluster
from pystampas.ftmap import FTmap
from pystampas.injections import Injection
from pystampas.params import read_yaml
from pystampas.preproc import preproc_for_one_window
from pystampas.stage1 import stage1_for_one_window
from pystampas.trigger import Trigger


class TestTrigger(unittest.TestCase):
    def setUp(self):
        t_start = 1000000000
        t_end = t_start + 512

        params = read_yaml("test/data/inj.yml")
        params["INJ"]["WVF"] = "adiA"
        params["INJ"]["ALPHA"] = 1
        params["INJ"]["START"] = t_start + 30
        params["INJ"]["RA"] = 17.8
        params["INJ"]["DEC"] = -59.5
        params["INJ"]["IOTA"] = 1.4
        params["INJ"]["PSI"] = 0.8
        params["DO_FREQUENCY_NOTCH"] = False
        params["DATA_TYPE"] = "MC"
        self.params = params
        self.t_start = t_start
        self.t_end = t_end
        self.inj = Injection(params["INJ"])

        ftmaps_H1 = preproc_for_one_window("H1", t_start, t_end, params, inj=self.inj)
        ftmaps_L1 = preproc_for_one_window("L1", t_start, t_end, params, inj=self.inj)

        clusters_H1 = stage1_for_one_window(ftmaps_H1, "H1", t_start, t_end, params)
        self.cluster = clusters_H1[0]
        ftmap_L1 = FTmap.concatenate(ftmaps_L1)
        cluster_L1 = Cluster.build_from_other_cluster(ftmap_L1, self.cluster)
        self.ftmap_L1 = cluster_L1.reconstruct_ftmap()

    def test_build_trigger_targeted(self):
        ifos = ["H1", "L1"]
        search = "targeted+polarized"
        search_params = {
            "RA": self.inj.ra,
            "DEC": self.inj.dec,
            "IOTA": self.inj.iota,
            "PSI": self.inj.psi,
            "T0": self.cluster.t_start,
        }
        trigger = Trigger.build(
            self.cluster,
            [self.ftmap_L1],
            ifos,
            search,
            search_params,
            offset=0,
            shift=None,
        )

        self.assertGreater(
            float(trigger.Lambda),
            2000,
            msg="Injection poorly reconstructed with polarized filter",
        )


if __name__ == "__main__":
    unittest.main()
