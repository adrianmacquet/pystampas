#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Functions to generate HTML report pages."""

import glob
import os

import flask
import numpy as np
from flask import render_template
from loguru import logger

from pystampas.params import read_yaml


class HTMLReport:
    """
    Class to generate HTML report pages for different types of analyzes.
    """

    def __init__(self, html_dir, report_dir, analysis, ifos):
        """
        Generate HTML report pages from report directory.

        Parameters
        ----------
        html_dir : str
            Directory in which to write the HTML file(s) (output, e.g somewhere in the public_html/).
        report_dir : str
            Report directory (input, where all the plots and results have been saved).
        analysis : str
            Type of analysis [bkg/zl/inj/stage1].
        ifos : [str]
            List of detectors.

        Returns
        -------
        None.

        """
        self.html_dir = html_dir
        self.report_dir = report_dir
        self.analysis = analysis

        self.set_html_dir()

        if analysis == "bkg":
            self.generate_bkg_html()
        elif analysis == "stage1":
            for ifo in ifos:
                self.generate_stage1_html(ifo)
        elif analysis == "inj":
            self.generate_inj_html()
        elif analysis == "zl":
            self.generate_zerolag_html()

        else:
            logger.error("Analysis type not recognized.")
            exit(1)

    def set_html_dir(self):
        """
        Set-up html directory: create directory and copy report folder in it.
        """

        os.makedirs(self.html_dir, exist_ok=True)
        os.popen("cp templates/style.css " + self.html_dir)
        os.popen("cp -r report " + self.html_dir)

    def generate_html_from_template(self, template, items, output_file):
        """Generate an HTML page from a given template and items to display.

        Parameters:
        -----------
        template : str
            Name of template file in templates/ (e.g background.html).
        items: dict
            Dictionary containing all the elements to display in the HTML page. This must match the variables required by the templates.

        """
        app = flask.Flask("my app")
        with app.app_context():
            rendered = render_template(template, **items)
            html_page = self.html_dir + "/" + output_file
            # return rendered
            with open(html_page, "w") as f:
                f.write(rendered)

    def generate_bkg_html(self):
        """
        Generate HTML pages for background analysis.

        Returns
        -------
        None.

        """
        report_dir = self.report_dir + "/bkg"

        items = {
            "dag_infos": read_yaml(report_dir + "/analysis_params.yml"),
            "stage2_infos": read_yaml(report_dir + "/results_stage2.yml"),
            "vetos": read_yaml(report_dir + "/vetos.yml"),
            "far_plots": sorted(glob.glob(report_dir + "/FAR/*.png")),
            "stat_plots": sorted(
                glob.glob(report_dir + "/main_plots/statistics/*.png")
            ),
            "morphology_plots": sorted(
                glob.glob(report_dir + "/main_plots/morphology/*.png")
            ),
            "tf_plots": sorted(
                glob.glob(report_dir + "/main_plots/timefrequency/*.png")
            ),
            "sky_plots": sorted(glob.glob(report_dir + "/main_plots/sky/*.png")),
            "params_dir": report_dir + "/params",  # e.g report/stage1/params
            "dag_metrics_file": report_dir + "/dag_metric.yml",
            "loudest_triggers": np.load(
                report_dir + "/loudest/loudest_triggers_allCut.npy"
            ),
            "falsealarm": np.load(report_dir + "/loudest/falsealarm.npy"),
        }

        loudest_triggers = np.load(report_dir + "/loudest/loudest_triggers_allCut.npy")
        items["clusters"] = self.set_format_triggers(loudest_triggers)
        # Extracting far and fap from falsealarm
        items["far"] = items["falsealarm"][:, 0]
        items["fap"] = items["falsealarm"][:, 1]
        items["n_loudest"] = len(loudest_triggers)
        # Processing ftmaps
        ftmaps = items["loudest_triggers"]["ftmap"]
        ftmaps = [os.path.split(f)[-1] for f in ftmaps]
        items["ftmaps"] = [report_dir + "/loudest/" + f for f in ftmaps]

        # Loading unique loudest triggers
        loudest_triggers_u = np.load(
            report_dir + "/loudest_unique/loudest_triggers_allCut.npy"
        )
        items["n_loudest_u"] = len(loudest_triggers_u)
        items["falsealarm_u"] = np.load(report_dir + "/loudest_unique/falsealarm.npy")
        items["clusters_u"] = self.set_format_triggers(loudest_triggers_u)

        # Extracting far_u and fap_u from falsealarm_u
        items["far_u"] = items["falsealarm_u"][:, 0]
        items["fap_u"] = items["falsealarm_u"][:, 1]

        # Processing ftmaps_u
        ftmaps_u = loudest_triggers_u["ftmap"]
        ftmaps_u = [os.path.split(f)[-1] for f in ftmaps_u]
        items["ftmaps_u"] = [report_dir + "/loudest_unique/" + f for f in ftmaps_u]
        template = "bkg.html"

        self.generate_html_from_template(template, items, "background.html")

    def generate_stage1_html(self, ifo):
        """
        Generate HTML pages for stage1 analysis.

        Returns
        -------
        None.

        """

        report_dir = self.report_dir + "/stage1"

        items = {
            "det": ifo,
            "dag_infos": read_yaml(report_dir + "/analysis_params.yml"),
            "stage1_infos": read_yaml(report_dir + "/results_stage1_" + ifo + ".yml"),
            "diagnostic_plots": sorted(
                glob.glob(report_dir + "/" + ifo + "/diagnostic/*.png")
            ),
            "params_dir": report_dir + "/params",
        }

        loudest_clusters = np.load(
            report_dir + "/" + ifo + "/loudest/loudest_clusters_allCut.npy"
        )
        n_loudest = len(loudest_clusters)
        items["clusters"] = loudest_clusters
        items["n_loudest"] = n_loudest

        template = "stage1.html"
        self.generate_html_from_template(template, items, "stage1_" + ifo + ".html")

    def generate_inj_html(self):
        """
        Generate HTML pages for injections campaign.

        Returns
        -------
        None.

        """

        report_dir = self.report_dir + "/inj"

        items = {
            "dag_infos": read_yaml(report_dir + "/analysis_params.yml"),
            "vetos": read_yaml(report_dir + "/vetos.yml"),
            "params_dir": report_dir + "/params",  # e.g report/stage1/params
            "dag_metrics_file": report_dir + "/dag_metric.yml",
        }

        # Load results
        items["results"] = np.genfromtxt(
            report_dir + "/results.txt", dtype=str, encoding="utf-8"
        )
        items["results"] = np.atleast_2d(
            items["results"]
        )  # Ensure 2D array even if one waveform

        # Extracting data from results
        items["waveforms"] = items["results"][:, 0]
        items["hrss0"] = items["results"][:, 1]
        items["dist0"] = items["results"][:, 2]
        items["hrss50"] = items["results"][:, 3]
        items["dist50"] = items["results"][:, 4]
        items["hrss90"] = items["results"][:, 5]
        items["dist90"] = items["results"][:, 6]
        items["mf"] = items["results"][:, 7]
        items["dur"] = items["results"][:, 8]
        items["n_waveforms"] = len(items["waveforms"])
        # Generate specific HTML page for each waveform
        items["waveform_dir"] = np.array(
            ["INJ/" + wf + ".html" for wf in items["waveforms"]], dtype="U50"
        )

        template = "inj.html"
        self.generate_html_from_template(template, items, "injections.html")

        os.makedirs(self.html_dir + "/INJ", exist_ok=True)
        for i in range(len(items["waveforms"])):
            self.generate_waveform_html(items["waveforms"][i])

    def generate_waveform_html(self, waveform):
        """Generates html report page for a specific waveform."""

        report_dir = self.report_dir + "/inj"

        results = np.genfromtxt(
            report_dir + "/results.txt", dtype=str, encoding="utf-8"
        )
        results = np.atleast_2d(results)  # in case there is only one waveform
        waveforms = results[:, 0]
        hrss0 = results[:, 1]
        dist0 = results[:, 2]
        hrss50 = results[:, 3]
        dist50 = results[:, 4]
        i = np.where(waveforms == waveform)[0][0]

        items = {
            "dag_infos": read_yaml(report_dir + "/analysis_params.yml"),
            "efficiency": {
                "Nominal hrss": hrss0[i],
                "Nominal Distance (Mpc)": dist0[i],
                "hrss @50%": hrss50[i],
                "Distance @50% (Mpc)": dist50[i],
            },
        }

        # Retrieve and update plot paths
        items["diagnostic_plots"] = sorted(
            glob.glob(report_dir + "/" + waveform + "/diagnostic/*")
        )
        items["efficiency_plots"] = sorted(
            glob.glob(report_dir + "/" + waveform + "/efficiency/*")
        )

        # Update paths to be relative
        items["diagnostic_plots"] = ["../" + path for path in items["diagnostic_plots"]]
        items["efficiency_plots"] = ["../" + path for path in items["efficiency_plots"]]

        template = "waveform.html"
        self.generate_html_from_template(template, items, "INJ/" + waveform + ".html")

    def generate_zerolag_html(self):
        """
        Generate HTML pages for zero-lag analysis.

        Returns
        -------
        None.

        """

        report_dir = self.report_dir + "/zl"

        items = {
            "dag_infos": read_yaml(report_dir + "/analysis_params.yml"),
            "stage2_infos": read_yaml(report_dir + "/results_stage2.yml"),
            "vetos": read_yaml(report_dir + "/vetos.yml"),
            "far_plots": sorted(glob.glob(report_dir + "/FAR/*.png")),
            "stat_plots": sorted(
                glob.glob(report_dir + "/main_plots/statistics/*.png")
            ),
            "morphology_plots": sorted(
                glob.glob(report_dir + "/main_plots/morphology/*.png")
            ),
            "tf_plots": sorted(
                glob.glob(report_dir + "/main_plots/timefrequency/*.png")
            ),
            "sky_plots": sorted(glob.glob(report_dir + "/main_plots/sky/*.png")),
            "params_dir": report_dir + "/params",  # e.g report/stage1/params
            "dag_metrics_file": report_dir + "/dag_metric.yml",
            "loudest_triggers": np.load(
                report_dir + "/loudest/loudest_triggers_allCut.npy"
            ),
            "falsealarm": np.load(report_dir + "/loudest/falsealarm.npy"),
        }

        loudest_triggers = np.load(report_dir + "/loudest/loudest_triggers_allCut.npy")
        items["clusters"] = self.set_format_triggers(loudest_triggers)
        # Extracting far and fap from falsealarm
        items["far"] = items["falsealarm"][:, 0]
        items["fap"] = items["falsealarm"][:, 1]
        items["n_loudest"] = len(loudest_triggers)
        # Processing ftmaps
        ftmaps = items["loudest_triggers"]["ftmap"]
        ftmaps = [os.path.split(f)[-1] for f in ftmaps]
        items["ftmaps"] = [report_dir + "/loudest/" + f for f in ftmaps]

        template = "zerolag.html"

        self.generate_html_from_template(template, items, "zerolag.html")

    def set_format_triggers(self, triggers):
        """
        Format triggers display.
        """
        for i in range(0, len(triggers)):
            for key in triggers.dtype.fields:
                if (key != "ifo1") and (key != "ifo2") and (key != "ftmap"):
                    triggers[key][i] = np.round(triggers[key][i], decimals=2)

        return triggers
