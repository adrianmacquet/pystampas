#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Post-processing script for STAGE2 dag (zero-lag analysis).

The following steps are performed:
- Check the output of the DAG
- Merge triggers extracted by each job
- Apply post-processing vetos if requested
- Plot zero-lag over background distributions
- Save properties of loudest triggers
- Plot ft-maps of loudest triggers
- Generate HTML report pages

Arguments
---------
params_file : str
    Path to parameters file used for the STAGE2 dag (e.g params/zerolag.yml).
    
t_obs : float
    Total observing time [s]
    
t_bkg : float
    Background livetime [s]

--threshold : float, optional
    Remove triggers with detection statistic lower than threshold
    (e.g --threshold 2.5). The detection statistic to use is defined in the
    paramaters file.
    
--SNRfrac : float, optional
    Remove triggers with SNRfrac higher than threshold (e.g --SNRfrac 0.5).
    
--Rveto : float, optional
    Remove triggers with R statistic higher than threshold (e.g --Rveto 0.5).
    
--DQflags : [str], optional
    Remove triggers overlapping with vetoed segments for a given detector
    (e.g --DQflags H1 L1). Vetoed segments for detector 'ifo'should be in 
    a file named 'DQflags/vetoed_segments_ifo.txt'.

--notch : [float], optional
    Remove triggers with mean frequency around one of the values given 
    (e.g --notch 500 501 502). 
 
--minDuration : float, optional
    Remove triggers with duration lower than the value given [s].

 
--CutLowFreq : float, optional
    Remove triggers with mean frequency lower than the value givem
    (e.g --CutLowFreq 50).
--maxAutopower : float, optional
    Remove triggers with autpower in single detector higher than the value given.

--skip_merge : None, optional
    Skip the merge trigger step (if you want to re-compute background distribution
    without re-run the whole post-processing).
    
--bkg_report_dir : str, optional.
    Path to the report directory of background estimation (where the FAR distributions are saved).
    Default is 'report/bkg'
    
--xgbModel : str, optional
    Name of the XGBClassifier if you wish to apply XGBoost and evaluate its performance.
    (e.g --xgbModel MyThirdModel_Aug11)
"""
import argparse
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import numpy.lib.recfunctions as rfn
import scipy.stats as sstats
import xgboost as xgb
import yaml
from bkg_functions import (compute_fap, get_loudest_triggers, merge_triggers,
                           remove_double_triggers)
from bkg_plots import (make_comparative_plots, make_detection_statistic_plots,
                       make_morphology_plots, make_sky_plots, make_tf_plots,
                       plot_loudest_triggers)
from html_pages import HTMLReport
from loguru import logger
from scipy.interpolate import interp1d
from utils import (check_dag_metrics, compute_pchi, copy_parameter_files,
                   get_analysis_params)

from pystampas.params import read_params, read_yaml
from vetos import (apply_CutLowFreq, apply_DQveto, apply_maxAutopower,
                   apply_minDuration, apply_Rveto, apply_SNRfrac,
                   remove_frequency, rescale_low_frequency_triggers)


def parse_input():
    """Parse user arguments.

    Returns
    -------
    args : argparse.Namespace
        Object that contains arguments.
    """
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "params_file",
        type=str,
        help="Path to parameters file\
                        used by stage 1 jobs",
    )

    parser.add_argument("t_obs", type=float, help="Total observing time")

    parser.add_argument("t_bkg", type=float, help="Background livetime")

    parser.add_argument(
        "--bkg_report_dir",
        type=str,
        help="Path to background report directory",
        default="report/bkg",
    )

    parser.add_argument(
        "--threshold",
        type=float,
        metavar="<thr>",
        help="Extract only triggers above this threshold",
    )

    parser.add_argument(
        "--skip_merge", action="store_true", help="Skip merging triggers"
    )
    # Define vetos here
    parser.add_argument(
        "--notch", nargs="+", type=float, help="Remove triggers at specific frequencies"
    )
    parser.add_argument("--SNRfrac", type=float, help="Apply SNRfrac veto")
    parser.add_argument("--Rveto", type=float, help="Apply Rveto")
    parser.add_argument(
        "--DQflags", nargs="+", type=str, help="Apply DQveto for the given detectors"
    )
    parser.add_argument(
        "--CutLowFreq", type=float, help="Remove low frequency triggers"
    )
    parser.add_argument(
        "--maxAutopower", type=float, help="Remove high autopower triggers"
    )
    parser.add_argument(
        "--minDuration", type=float, help="Remove short-duration triggers"
    )
    parser.add_argument(
        "--rescale_low_frequency",
        type=float,
        nargs=2,
        help="Rescale detection statistic of triggers with frequency below the value",
    )

    parser.add_argument(
        "--xgbParams", type=str, help="Name of the XGBClassifier you want to apply"
    )

    args = parser.parse_args()

    return args


args = parse_input()


# Read parameters and prepare output directories

t_obs = args.t_obs
t_bkg = args.t_bkg

p = read_params(args.params_file, analysis_type="bkg")

save_dir = p.get("MERGED_TRIGGERS_DIR", "zerolag/results")
report_dir = p.get("STAGE2_REPORT_DIR", "report/zerolag")
os.makedirs(save_dir, exist_ok=True)
os.makedirs(report_dir, exist_ok=True)

logger.debug("Output of STAGE2 (ZL) jobs: " + p["TRIGGERS_DIR"])
logger.debug("Path to merged clusters: " + save_dir)
logger.debug("Report directory: " + report_dir)

if "COHERENT_FTMAPS" in p:
    ftmaps_dir = p["COHERENT_FTMAPS"]["SAVE_DIR"]
    logger.debug("FT-maps of loudest triggers in " + ftmaps_dir)

else:
    logger.warning(
        "Could not find ft-maps of loudest triggers. They will not be \
displayed."
    )

# Load XGBoost classifier if requested
withXGBoost = False

if args.xgbParams is not None:
    withXGBoost = True
    p_XGB = read_yaml(args.xgbParams)
    logger.info("Use XGBoost Classifier " + p_XGB["CLASSIFIER_NAME"])
    xgb_cl = xgb.XGBClassifier()
    xgb_cl.load_model("XGBoost/" + p_XGB["CLASSIFIER_NAME"] + ".json")


# Check DAG completion
logger.info("\nCheck DAG output files...")
dag_file = (
    p.get("DAG_DIR", "dag/BKG")
    + "/"
    + p.get("DAG_FILE_STAGE2_ZEROLAG", "pystampas_stage2_zl.dag")
)

metrics = check_dag_metrics(dag_file)

with open(report_dir + "/dag_metric.yml", "w") as f:
    yaml.dump(metrics, f)

# Create and save a summary of the analysis
analysis_params = get_analysis_params(p)

with open(report_dir + "/analysis_params.yml", "w") as f:
    yaml.dump(analysis_params, f)

# Copy parameter files into the report directory
os.makedirs(report_dir + "/params", exist_ok=True)
logger.info("Copy all relevant parameter files into " + report_dir + "/params...")
os.popen("cp " + args.params_file + " " + report_dir + "/params")
copy_parameter_files(p, report_dir + "/params")


# Merge all triggers extracted and save them in a single file
triggers_file = save_dir + "/triggers_noCut"
ifos = p["IFOS"]
n_ifos = len(ifos)

statistic = p["DETECTION_STATISTIC"]

if args.skip_merge == True:
    logger.info("Read merged triggers file " + triggers_file)
    triggers = np.load(triggers_file + ".npy")
    print(str(len(triggers)) + " read.")

    # Select only triggers with detection statistic above threshold if requested
    if type(args.threshold) == int or type(args.threshold) == float:
        stat = triggers[statistic]
        mask = stat >= args.threshold
        triggers = triggers[mask]

else:
    logger.info("Merge background triggers from " + p["TRIGGERS_DIR"])
    triggers = merge_triggers(
        p["TRIGGERS_DIR"],
        # n_dets=n_ifos,
        thr=args.threshold,
        statistic=p["DETECTION_STATISTIC"],
    )


# Add p_chi detection statistic if XGBoost is on and set it as main statistic
if withXGBoost == True and "p_chi" not in triggers.dtype.names:
    logger.debug("Compute XGBoost detection statistic for each trigger")

    feature_list = p_XGB["FEATURES"]
    p_chi, chi = compute_pchi(triggers, feature_list, xgb_cl, stat=statistic)
    triggers = rfn.rec_append_fields(triggers, "chi", chi, dtypes="float64")
    triggers = rfn.rec_append_fields(triggers, "p_chi", p_chi, dtypes="float64")

if withXGBoost == True:
    statistic = "p_chi"
    p["DETECTION_STATISTIC"] = "p_chi"

# Remove triggers that appear several times
triggers = remove_double_triggers(triggers, statistic=statistic)


logger.info(str(len(triggers)) + " saved in " + triggers_file)
np.save(triggers_file, triggers)


# Summarize basic results
loudest = np.nanmax(triggers[statistic])
results = {
    "Observing time": float(t_obs),
    "Number of triggers before cuts": len(triggers),
    "Ranking statistic": statistic,
    "Statistic of loudest trigger before cuts": float(loudest),
}

## -- VETOS --##
logger.info("Apply post-processing vetos if requested...")

triggers_allCut = triggers.copy()
vetos = {"noCut": "default"}

# Notch triggers at specific frequency
# (Not recommended to use, prefer re-run analysis with freq notch)
if args.notch is not None:
    logger.info("Remove triggers located at the following frequencies")
    triggers_notch = triggers.copy()
    for f in args.notch:
        print(str(f) + " Hz")
        triggers_notch = remove_frequency(triggers_notch, f)
        triggers_allCut = remove_frequency(triggers_allCut, f)

    filename = save_dir + "/triggers_notch"
    np.save(filename, triggers_notch)
    vetos["notch"] = args.notch

# Apply DQ flags
if args.DQflags is not None:
    logger.info("Remove triggers that correspond to DQ flags")
    triggers_DQ = triggers.copy()

    for ifo in args.DQflags:
        filename = "DQflags/vetoed_segments_" + ifo + ".txt"
        triggers_DG = apply_DQveto(triggers_DQ, ifo, filename)
        triggers_allCut = apply_DQveto(triggers_allCut, ifo, filename)

    np.save(save_dir + "/triggers_DQflags", triggers)
    vetos["DQflags"] = args.DQflags

if args.minDuration is not None:
    triggers_minDur = apply_minDuration(triggers, args.minDuration)
    triggers_allCut = apply_minDuration(triggers_allCut, args.minDuration)

    filename = save_dir + "/triggers_minDuration"
    np.save(filename, triggers_minDur)
    vetos["minDuration"] = args.minDuration

# SNRfrac
if args.SNRfrac is not None:
    triggers_SNRfrac = apply_SNRfrac(triggers, args.SNRfrac)
    triggers_allCut = apply_SNRfrac(triggers_allCut, args.SNRfrac)

    filename = save_dir + "/triggers_SNRfrac"
    np.save(filename, triggers_SNRfrac)
    vetos["SNRfrac"] = args.SNRfrac

if args.Rveto is not None:
    triggers_Rveto = apply_Rveto(triggers, args.Rveto)
    triggers_allCut = apply_Rveto(triggers_allCut, args.Rveto)

    filename = save_dir + "/triggers_Rveto"
    np.save(filename, triggers_Rveto)  # Triggers that have passed the specific veto
    vetos["Rveto"] = args.Rveto

if args.CutLowFreq is not None:
    triggers_CutLowFreq = apply_CutLowFreq(triggers, args.CutLowFreq)
    triggers_allCut = apply_CutLowFreq(triggers_allCut, args.CutLowFreq)

    filename = save_dir + "/triggers_CutLowFreq"
    np.save(filename, triggers_Rveto)  # Triggers that have passed the specific veto
    vetos["CutLowFreq"] = args.CutLowFreq
if args.maxAutopower is not None:
    triggers_maxAutopower = apply_maxAutopower(triggers, args.maxAutopower)
    triggers_allCut = apply_maxAutopower(triggers_allCut, args.maxAutopower)

    filename = save_dir + "/triggers_maxAutopower"
    np.save(filename, triggers_Rveto)  # Triggers that have passed the specific veto
    vetos["maxAutopower"] = args.maxAutopower
# Define other custom vetos here using the same pattern #
if args.rescale_low_frequency is not None:
    f_cut = args.rescale_low_frequency[0]
    value = args.rescale_low_frequency[1]
    rescale_low_frequency_triggers(triggers_allCut, f_cut, value, statistic=statistic)
    vetos["Rescale low frequency"] = args.rescale_low_frequency

loudest = np.nanmax(triggers_allCut[statistic])
results["Statistic of loudest trigger after all cuts"] = float(loudest)


# Display and summary of post-processing cuts
loudest = np.nanmax(triggers_allCut[statistic])
results["Number of triggers after all cuts"] = len(triggers_allCut)
results["Statistic of loudest trigger after all cuts"] = float(loudest)
logger.info(str(len(triggers_allCut)) + " triggers remaining after all vetos.")
logger.info("Statistic of loudest trigger after all cuts: " + format(loudest, ".2f"))

vetos["allCut"] = "default"
# Save list of vetos used
with open(report_dir + "/vetos.yml", "w") as f:
    yaml.dump(vetos, f)

results["vetos"] = vetos

# Save triggers that pass all vetos in triggers_allCut.npy
filename = save_dir + "/triggers_allCut"
np.save(filename, triggers_allCut)
logger.success("Surviving triggers saved in " + filename + ".")

# Save results summary file
filename = report_dir + "/results_stage2.yml"
with open(filename, "w") as f:
    yaml.dump(results, f)

# End of "extract triggers" part #
# Start analysis of triggers #
#########################################################

logger.success("Done extracting triggers and applying vetos.")

# FAR plots(ZL triggers on top of FAR)
os.makedirs(report_dir + "/FAR", exist_ok=True)

if withXGBoost:
    far_file = "report/bkg_p_chi/FAR_allCut_" + statistic + ".npy"
else:
    far_file = args.bkg_report_dir + "/FAR_allCut_" + statistic + ".npy"
if not os.path.exists(far_file):
    logger.error(
        "ERROR - Cannot find FAR file "
        + far_file
        + ". Please check that\
background post-processing has been run correctly."
    )
    sys.exit(1)
else:
    data = np.load(far_file)
    stat = data[:, 0]
    far = data[:, 1]
far_of_stat = interp1d(
    stat, far, bounds_error=False, fill_value=(np.max(far), np.min(far))
)

significance = np.sort(triggers_allCut[statistic])
fig = plt.figure(figsize=(10, 6))
ax = plt.gca()
ax.plot(stat, far, lw=1, ls="-", label="BKG")
ax.fill_between(stat, far, alpha=0.5)

n = int(min(len(significance), 50))
ax.scatter(
    significance[-n:],
    far_of_stat(significance[-n:]),
    color="r",
    marker="x",
    label="Coincident triggers",
)

ax.set_yscale("log")
ax.set_ylabel(r"FAR [$s^{-1}$]", fontsize=20)
ax.set_xlabel(statistic, fontsize=20)
ax.legend(fontsize=20)
plt.savefig(report_dir + "/FAR/far_zerolag.png")
plt.close()

# Counts vs IFAR plot

t_obs = t_obs / (86400 * 365)

ifar_zl_triggers = 1 / far_of_stat(significance) / (86400 * 365)
y = np.logspace(np.log10(0.1), np.log(len(ifar_zl_triggers)), num=100000)
fap1 = 0.682689
fap2 = 0.954499
fap3 = 0.997300

sig1 = np.array(sstats.poisson.interval(fap1, y))
sig2 = np.array(sstats.poisson.interval(fap2, y))
sig3 = np.array(sstats.poisson.interval(fap3, y))
sig1[0] = sig1[0] - 0.5
sig2[0] = sig2[0] - 0.5
sig3[0] = sig3[0] - 0.5

sig1[1] = sig1[1] + 0.5
sig2[1] = sig2[1] + 0.5
sig3[1] = sig3[1] + 0.5

ifars = np.sort(ifar_zl_triggers)[::-1]
N = t_obs / ifars  # Cumulative number of events detected
expected_N = np.arange(1, len(N) + 1, 1)  # y axis

plt.figure(figsize=(8, 6))
ax = plt.gca()
ax.plot(t_obs / y, y, label="Predicted")
ax.set_xscale("log")
ax.set_yscale("log")
ax.fill_between(t_obs / y, sig1[0], sig1[1], alpha=0.2)
ax.fill_between(t_obs / y, sig2[0], sig2[1], alpha=0.2)
ax.fill_between(t_obs / y, sig3[0], sig3[1], alpha=0.2)
ax.set_xlabel("iFAR (years)", fontsize=15)
ax.set_ylabel("Cumulative number of events", fontsize=15)
ax.tick_params(axis="both", labelsize=15)
# ax.set_ylim(0.9,100)
ax.set_xlim(t_obs / 100, t_obs * 10)
ax.step(t_obs / N, expected_N, label="ZL events", color="red")
ax.legend(fontsize=15)
ax.grid()
plt.savefig(report_dir + "/FAR/counts_vs_IFAR.png")

logger.success("Done computing FAR.")
logger.info("Make diagnostic plots...")
# Make comparative plots for each veto vs noCut
triggers_noCut = np.load(save_dir + "/triggers_noCut.npy")
for veto in vetos.keys():
    if veto == "noCut" or veto == "Rescale low frequency":
        continue
    veto_dir = report_dir + "/" + veto
    os.makedirs(veto_dir, exist_ok=True)
    triggers_veto = np.load(save_dir + "/triggers_" + veto + ".npy")
    # make_comparative_plots
    make_comparative_plots(
        triggers_noCut, triggers_veto, "noCut", "pass " + veto, veto_dir, p
    )

# Main plots for remaining triggers (allCut)
# 4 categories: detection statistics, morphology, time-frequency, and sky pos
triggers_allCut = np.load(save_dir + "/triggers_allCut.npy")
plots_dir = report_dir + "/main_plots"
os.makedirs(plots_dir, exist_ok=True)

stats_dir = plots_dir + "/statistics"
os.makedirs(stats_dir, exist_ok=True)
make_detection_statistic_plots(triggers_allCut, stats_dir, p)

morphology_dir = plots_dir + "/morphology"
os.makedirs(morphology_dir, exist_ok=True)
make_morphology_plots(triggers_allCut, morphology_dir, p)

sky_dir = plots_dir + "/sky"
os.makedirs(sky_dir, exist_ok=True)
make_sky_plots(triggers_allCut, sky_dir, p)

tf_dir = plots_dir + "/timefrequency"
os.makedirs(tf_dir, exist_ok=True)
make_tf_plots(triggers_allCut, tf_dir, p)

# Plot loudest triggers
logger.info("Get and save loudest triggers...")

loudest_dir = report_dir + "/loudest"
os.makedirs(loudest_dir, exist_ok=True)


n_loudest = 50
loudest_triggers = get_loudest_triggers(
    triggers_allCut, n_loudest, triggers_allCut[statistic]
)
plot_loudest_triggers(loudest_triggers, loudest_dir)
loudest_falsealarm = compute_fap(
    loudest_triggers, far_of_stat, t_obs, statistic=statistic
)
np.save(loudest_dir + "/falsealarm", loudest_falsealarm)
np.save(loudest_dir + "/loudest_triggers_allCut", loudest_triggers)


# Make HTML pages
logger.info("Generate HTML report pages...")
# if withXGBoost:
#    html_dir = p["HTML_DIR"] + "/zerolag_p_chi"
# else:
#    html_dir = p["HTML_DIR"] + "/zerolag"
# make_zerolag_html(html_dir, report_dir)

HTMLReport(p["HTML_DIR"], "report", analysis="zl", ifos=p["IFOS"])

logger.success("Post-processing done. See HTML report pages in " + p["HTML_DIR"] + ".")
