#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Post-processing script for STAGE2 dag (background estimation).

The following steps are performed:
- Check the output of the DAG
- Merge triggers extracted by each job
- Apply post-processing vetos if requested
- Plot background distributions
- Save properties of loudest triggers
- Plot ft-maps of loudest triggers
- Generate HTML report pages

Arguments
---------
params_file : str
    Path to parameters file used for the STAGE2 dag (e.g params/bkg.yml).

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
    
--CutLowFreq : float, optional
    Remove triggers with mean frequency lower than the value givem
    (e.g --CutLowFreq 50).

--maxAutopower : float, optional
    Remove triggers with autpower in single detector higher than the value given.

--minDuration : float, optional
    Remove triggers with duration lower than the value given [s].

--skip_merge : None, optional
    Skip the merge trigger step (if you want to re-compute background distribution
    without re-run the whole post-processing).

--xgbParams : str, optional
    Path to the XGBoost parameters file if you want to apply XGBoost.
"""

import argparse
import glob
import os

import matplotlib.pyplot as plt
import numpy as np
import numpy.lib.recfunctions as rfn
import xgboost as xgb
import yaml
from bkg_functions import (compute_fap, compute_far_with_errorbar,
                           get_loudest_triggers, get_loudest_unique_triggers,
                           merge_triggers, remove_double_triggers)
from bkg_plots import (make_comparative_plots, make_detection_statistic_plots,
                       make_morphology_plots, make_sky_plots, make_tf_plots,
                       plot_FAR_curve, plot_loudest_triggers)
from html_pages import HTMLReport
from loguru import logger
from scipy.interpolate import interp1d
from utils import (check_background_triggers, check_dag_metrics,
                   check_stage2_output, compute_pchi, copy_parameter_files,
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
        "--DQflags",
        nargs="+",
        type=str,
        help="IFO1 IFO2 ... vetoes files DQflags/vetoed_segments_<IFO1>.txt. Apply DQveto for the given detectors",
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
        "--split_frequency_range", type=float, help="Split frequency band in two"
    )
    parser.add_argument(
        "--rescale_low_frequency",
        type=float,
        nargs=2,
        help="Rescale detection statistic of triggers with frequency below the value",
    )

    # XGBoost
    parser.add_argument("--xgbParams", type=str, help="Path to XGBoost parameters file")

    args = parser.parse_args()

    return args


args = parse_input()

logger.info("Run postprocessing for background estimation")

# Read parameters and prepare output directories
p = read_params(args.params_file, analysis_type="bkg", check=False)

save_dir = p.get("MERGED_TRIGGERS_DIR", "stage2/results")
report_dir = p.get("STAGE2_REPORT_DIR", "report/bkg")
os.makedirs(save_dir, exist_ok=True)
os.makedirs(report_dir, exist_ok=True)

# cleanup report_dir from png files
for i in glob.glob(report_dir + "/**/*.png", recursive=True):
    if os.path.isfile(i):
        os.remove(i)

logger.debug("Output of STAGE2 jobs: " + p.get("TRIGGERS_DIR", "stage2/triggers"))
logger.debug("Path to merged triggers: " + save_dir)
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
logger.info("Check that Condor DAG has completed successfuly...")
dag_file = (
    p.get("DAG_DIR", "dag/BKG")
    + "/"
    + p.get("DAG_FILE_STAGE2_BKG", "pystampas_stage2.dag")
)

metrics = check_dag_metrics(dag_file)

with open(report_dir + "/dag_metric.yml", "w") as f:
    yaml.dump(metrics, f)

# Create and save a summary of the analysis to display in HTML page
analysis_params = get_analysis_params(p)

with open(report_dir + "/analysis_params.yml", "w") as f:
    yaml.dump(analysis_params, f)

# Copy parameter files into the report directory
os.makedirs(report_dir + "/params", exist_ok=True)
logger.info("Copy all relevant parameter files into " + report_dir + "/params...")
os.popen("cp " + args.params_file + " " + report_dir + "/params")
copy_parameter_files(p, report_dir + "/params")

# Check output of background DAG and get lifetime
logger.info("Check that the output of STAGE2 dag is complete...")
t_obs, t_bkg, n_slides = check_stage2_output(p)


# Merge all triggers extracted and save them in a single file
triggers_file = save_dir + "/triggers_noCut"
ifos = p["IFOS"]
n_ifos = len(ifos)

statistic = p["DETECTION_STATISTIC"]

if args.skip_merge == True:
    logger.info("Read merged triggers file " + triggers_file)
    triggers = np.load(triggers_file + ".npy")
    logger.info(str(len(triggers)) + " read.")

    # Select only triggers with detection statistic above threshold if requested
    if type(args.threshold) == int or type(args.threshold) == float:
        stat = triggers[statistic]
        mask = stat >= args.threshold
        triggers = triggers[mask]
else:
    logger.info(
        "Merge background triggers from " + p.get("TRIGGERS_DIR", "stage2/triggers")
    )
    triggers = merge_triggers(
        p.get("TRIGGERS_DIR", "stage2/triggers"),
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
# triggers = remove_double_triggers(triggers, statistic=statistic)

logger.info(str(len(triggers)) + " saved in " + triggers_file)
np.save(triggers_file, triggers)

# Check for no accidental zero-lag or double counting
logger.info("Check that triggers are not zero-lag...")
check_background_triggers(triggers, max_res=np.max(p["DELTA_T"]))

# Summarize basic results
loudest = np.nanmax(triggers[statistic])
results = {
    "Observing time [s]": float(t_obs),
    "Observing time [yr]": format(t_obs / 86400 / 365.25, ".2e"),
    "Timeslides performed": int(n_slides),
    "Background lifetime [s]": float(t_bkg),
    "Background lifetime [yr]": format(t_bkg / 86400 / 365.25, ".2e"),
    "FAR reached": float(1 / t_bkg),
    "Number of triggers before post-processing vetoes": len(triggers),
    "Ranking statistic used": statistic,
    "Statistic of loudest trigger before post-processing vetoes": format(
        loudest, ".2f"
    ),
}

## -- VETOS --##
logger.info("Apply post-processing vetos if requested...")

triggers_allCut = triggers.copy()
vetos = {"noCut": "default"}

# Remove triggers around specific frequencies
if args.notch is not None:
    logger.info(
        "Remove triggers with central frequency within 5 Hz of the following frequencies:"
    )
    triggers_notch = triggers.copy()
    for f in args.notch:
        print(str(f) + " Hz")
        triggers_notch = remove_frequency(triggers_notch, f)
        triggers_allCut = remove_frequency(triggers_allCut, f)

    filename = save_dir + "/triggers_notch"
    np.save(filename, triggers_notch)
    vetos["notch"] = args.notch

if args.minDuration is not None:
    triggers_minDur = apply_minDuration(triggers, args.minDuration)
    triggers_allCut = apply_minDuration(triggers_allCut, args.minDuration)

    filename = save_dir + "/triggers_minDuration"
    np.save(filename, triggers_minDur)
    vetos["minDuration"] = args.minDuration

# Apply DQ flags
if args.DQflags is not None:
    logger.info("Remove triggers that correspond to DQ flags")
    triggers_DQ = triggers.copy()

    for ifo in args.DQflags:
        filename = "DQflags/vetoed_segments_" + ifo + ".txt"
        triggers_DQ = apply_DQveto(triggers_DQ, ifo, filename)
        triggers_allCut = apply_DQveto(triggers_allCut, ifo, filename)

    np.save(save_dir + "/triggers_DQflags", triggers_DQ)
    vetos["DQflags"] = args.DQflags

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
    np.save(
        filename, triggers_CutLowFreq
    )  # Triggers that have passed the specific veto
    vetos["CutLowFreq"] = args.CutLowFreq

if args.maxAutopower is not None:
    triggers_maxAutopower = apply_maxAutopower(triggers, args.maxAutopower)
    triggers_allCut = apply_maxAutopower(triggers_allCut, args.maxAutopower)

    filename = save_dir + "/triggers_maxAutopower"
    np.save(filename, triggers_Rveto)  # Triggers that have passed the specific veto
    vetos["maxAutopower"] = args.maxAutopower

if args.rescale_low_frequency is not None:
    f_cut = args.rescale_low_frequency[0]
    value = args.rescale_low_frequency[1]
    rescale_low_frequency_triggers(triggers_allCut, f_cut, value, statistic=statistic)
    vetos["Rescale low frequency"] = args.rescale_low_frequency

# Define other custom vetos here using the same pattern #

# Display and summary of post-processing cuts
loudest = np.nanmax(triggers_allCut[statistic])
results["Number of triggers after post-processing vetoes"] = len(triggers_allCut)
results["Statistic of loudest trigger after post-processing vetoes"] = format(
    loudest, ".2f"
)
logger.info(str(len(triggers_allCut)) + " triggers remaining after all vetos.")
logger.info("Statistic of loudest trigger after all cuts: " + format(loudest, ".2f"))

vetos["allCut"] = "default"
# Save list of vetos used
with open(report_dir + "/vetos.yml", "w") as f:
    yaml.dump(vetos, f)

results["post-processing vetoes"] = vetos

# Save triggers that pass all vetos in triggers_allCut.npy
filename = save_dir + "/triggers_allCut"
np.save(filename, triggers_allCut)
logger.success("Surviving triggers saved in " + filename + ".")

# Save results summary file
filename = report_dir + "/results_stage2.yml"
with open(filename, "w") as f:
    yaml.dump(results, f)

# End of "extract triggers" part #
# Start analysis of triggers

# FAR plots
logger.info("Compute and plot FAR...")
os.makedirs(report_dir + "/FAR", exist_ok=True)

# Make FAR plot with different vetos superposed
if len(vetos.keys()) > 2:
    far_plot_superimposed = plt.figure(figsize=(10, 6))
    ax = far_plot_superimposed.gca()

    for veto in vetos.keys():
        if veto == "Rescale low frequency":
            continue
        triggers_file = p["MERGED_TRIGGERS_DIR"] + "/triggers_" + veto + ".npy"
        triggers = np.load(triggers_file)
        stat, far, _ = compute_far_with_errorbar(triggers[statistic], lifetime=t_bkg)
        ax.plot(stat, far, lw=1, ls="-", label="passed " + veto)

    ax.set_yscale("log")
    ax.set_ylabel(r"False-alarm rate ($\rm{s}^{-1}$)")
    ax.set_xlabel("Main detection statistic")
    ax.set_title("FAR curve for detection statistic " + statistic)
    ax.legend()
    filename = report_dir + "/FAR/far_superimposed_" + statistic + ".png"
    plt.savefig(filename)

# Make FAR plots for all remaining triggers with different detection statistics
triggers = np.load(save_dir + "/triggers_allCut.npy")

stats = ["p_lambda", "Lambda"]
if withXGBoost:
    stats.append("p_chi")
for stat in stats:
    try:
        s, far, error = compute_far_with_errorbar(triggers[stat], t_bkg)
    except Exception as e:
        print(e)
        continue

    if stat == "snr_gamma":
        x_label = r"$\rm{SNR}_{\Gamma}$"
    if stat == "p_lambda":
        x_label = r"$p_{\Lambda}$"
    if stat == "L_lambda":
        x_label = r"$L_{\Lambda}$"
    if stat == "Lambda":
        x_label = r"$\Lambda$"
    if stat == "p_chi":
        x_label = r"$p_{\chi}$"

    fig = plot_FAR_curve(s, far, error, x_label)
    filename = report_dir + "/FAR/far_allCut_" + stat + ".png"
    fig.savefig(filename)

    # Save values of FAR
    data = np.column_stack((s, far, error))
    filename = report_dir + "/FAR_allCut_" + stat
    np.save(filename, data)

# Manage split frequency option
if args.split_frequency_range is not None:
    stat = p["DETECTION_STATISTIC"]
    f_boundary = args.split_frequency_range
    f_central = (triggers["fmin"] + triggers["fmax"]) / 2
    triggers_lowfreq = triggers[f_central <= f_boundary]
    triggers_highfreq = triggers[f_central > f_boundary]

    s1, far1, error1 = compute_far_with_errorbar(triggers_lowfreq[stat], t_bkg)
    s2, far2, error2 = compute_far_with_errorbar(triggers_highfreq[stat], t_bkg)

    fig = plot_FAR_curve(s1, far1, error1, x_label, "f <= " + str(f_boundary))
    filename = report_dir + "/FAR/far_allCut_" + stat + "_lowfreq.png"
    fig.savefig(filename)
    fig = plot_FAR_curve(s2, far2, error2, x_label, "f > " + str(f_boundary))
    filename = report_dir + "/FAR/far_allCut_" + stat + "_highfreq.png"
    fig.savefig(filename)

    # Save values of FAR
    data1 = np.column_stack((s1, far1, error1))
    filename1 = report_dir + "/FAR_allCut_" + stat + "_lowfreq"
    np.save(filename1, data1)
    data2 = np.column_stack((s2, far2, error2))
    filename2 = report_dir + "/FAR_allCut_" + stat + "_highfreq"
    np.save(filename2, data2)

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
    # make_comparative_plots(
    #    triggers_noCut, triggers_veto, "noCut", "pass " + veto, veto_dir, p
    # )

# Main plots for remaining triggers (allCut)
# 4 categories: detection statistics, morphology, time-frequency, and sky pos
triggers_allCut = np.load(save_dir + "/triggers_allCut.npy")
plots_dir = report_dir + "/main_plots"
os.makedirs(plots_dir, exist_ok=True)

stats_dir = plots_dir + "/statistics"
os.makedirs(stats_dir, exist_ok=True)
make_detection_statistic_plots(triggers_allCut, stats_dir, p)

logger.info("Make morphology plots...")
morphology_dir = plots_dir + "/morphology"
os.makedirs(morphology_dir, exist_ok=True)
make_morphology_plots(triggers_allCut, morphology_dir, p)

logger.info("Make sky plots...")
sky_dir = plots_dir + "/sky"
os.makedirs(sky_dir, exist_ok=True)
make_sky_plots(triggers_allCut, sky_dir, p)

logger.info("Make tf plots...")
tf_dir = plots_dir + "/timefrequency"
os.makedirs(tf_dir, exist_ok=True)
make_tf_plots(triggers_allCut, tf_dir, p)

# Plot loudest triggers
logger.info("Get and save loudest triggers...")

loudest_dir = report_dir + "/loudest"
os.makedirs(loudest_dir, exist_ok=True)

far_file = report_dir + "/FAR_allCut_" + p["DETECTION_STATISTIC"] + ".npy"
data = np.load(far_file)
s = data[:, 0]
far = data[:, 1]

far_of_stat = interp1d(s, far, fill_value=0, bounds_error=False)

n_loudest = 100
loudest_triggers = get_loudest_triggers(triggers, n_loudest, triggers[statistic])
plot_loudest_triggers(loudest_triggers, loudest_dir)
loudest_falsealarm = compute_fap(
    loudest_triggers, far_of_stat, t_obs, statistic=statistic
)
np.save(loudest_dir + "/falsealarm", loudest_falsealarm)
np.save(loudest_dir + "/loudest_triggers_allCut", loudest_triggers)


loudest_unique_dir = report_dir + "/loudest_unique"
os.makedirs(loudest_unique_dir, exist_ok=True)

n_loudest_unique = 100
loudest_triggers_unique = get_loudest_unique_triggers(triggers, n_loudest, statistic)
plot_loudest_triggers(loudest_triggers_unique, loudest_unique_dir)
loudest_unique_falsealarm = compute_fap(
    loudest_triggers_unique, far_of_stat, t_obs, statistic=statistic
)
np.save(loudest_unique_dir + "/falsealarm", loudest_unique_falsealarm)
np.save(loudest_unique_dir + "/loudest_triggers_allCut", loudest_triggers_unique)


# Make HTML pages
logger.info("Generate HTML report pages...")
HTMLReport(p["HTML_DIR"], "report", analysis="bkg", ifos=p["IFOS"])

# html_dir = p["HTML_DIR"] + "/background"
# make_background_html(html_dir, report_dir)

logger.success("Post-processing done. See HTML report pages in " + p["HTML_DIR"] + ".")
