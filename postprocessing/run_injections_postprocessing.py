#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Post-processing script for INJ dag (injections).

The following steps are performed:
- Check the output of the DAG
- For each waveform:
    - Get all injections and triggers recovered
    - Associate each injection with one trigger (possibly a null trigger)
    - Apply post-processing vetos if required
    - Compute detection efficiency
    - Make diagnostic plots
- Generate HTML report pages

Arguments
---------
params_file : str
    Path to parameters file used for the INJ dag (e.g params/inj.yml).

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

--use_dry : None, optional
    Remove triggers found in the 'dry run' (e.g --use_dry).

--skip_associate : None, optional
    Skip the associate trigger step (if you want to re-compute detection
    efficiencies without re-run the whole post-processing).
    
--distance : float, optional
    Nominal distance in Mpc corresponding to alpha = 1 for ad hoc waveforms
    (e.g --distance 1).
   
--minDuration : float, optional
    Remove triggers with duration lower than the value given [s].

--fit_method : str, optional
    Fitting or interpolation method to use for the efficiency curve.

--xgbModel : str, optional
    Name of the XGBClassifier if you wish to apply XGBoost and evaluate its performance.
    (e.g --xgbModel MyThirdModel_Aug11)
"""

import argparse
import os
import sys

import numpy as np
import numpy.lib.recfunctions as rfn
import xgboost as xgb
import yaml
from bkg_functions import merge_triggers
from html_pages import HTMLReport
from inj_functions import (compute_efficiency, compute_value_at_eff,
                           fit_efficiency, match_injection, update_injections)
from inj_plots import make_diagnostic_plots_inj, plot_efficiency
from loguru import logger
from tqdm import tqdm
from utils import (check_dag_metrics, check_inj_output, compute_pchi,
                   copy_parameter_files, get_analysis_params)

from pystampas.params import read_inj_params, read_params, read_yaml
from pystampas.trigger import trigger_2det_type, trigger_3det_type
from vetos import (apply_CutLowFreq, apply_DQveto, apply_maxAutopower,
                   apply_minDuration, apply_Rveto, apply_SNRfrac,
                   remove_bkg_triggers, remove_frequency,
                   rescale_low_frequency_triggers)

# Custom numpy type to store characteristics of injections
inj_type = np.dtype(
    [
        ("alpha", float),
        ("start", float),
        ("ra", float),
        ("dec", float),
        ("iota", float),
        ("psi", float),
        ("found", bool),
        ("snr", float),
    ]
)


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
                        used by INJ jobs",
    )

    parser.add_argument(
        "--skip_associate",
        action="store_true",
        help="Skip associating triggers with injections",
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
        "--threshold",
        type=float,
        help="Threshold on the detection statistic to recover injections",
    )

    parser.add_argument(
        "--distance",
        type=float,
        default=1,
        help="Nominal distance for ad hoc waveforms [Mpc]",
    )
    parser.add_argument(
        "--use_dry",
        action="store_true",
        help="Remove background triggers found in dry run",
    )
    parser.add_argument(
        "--fit_method",
        type=str,
        default="interpolate",
        help="Fitting or interpolation method to use for the efficiency curves. Default is a quadratic interpolation",
    )

    parser.add_argument(
        "--xgbParams", type=str, help="Name of the XGBClassifier you want to apply"
    )
    parser.add_argument(
        "--rescale_low_frequency",
        type=float,
        nargs=2,
        help="Rescale detection statistic of triggers with frequency below the value",
    )

    args = parser.parse_args()

    return args


args = parse_input()


# Read parameters and prepare output directories
p = read_params(args.params_file, analysis_type="inj")

save_dir = p.get("MERGED_TRIGGERS_DIR", "inj/results")
report_dir = p.get("INJ_REPORT_DIR", "report/inj")

os.makedirs(save_dir, exist_ok=True)
os.makedirs(report_dir, exist_ok=True)

logger.debug("Output of INJ jobs: " + p.get("INJ_DIR", "inj"))
logger.debug("Merged triggers and injections will be saved in: " + save_dir)
logger.debug("Report directory: " + report_dir)

# Check DAG completion
logger.info("Check that Condor DAG has completed successfuly...")
dag_file = (
    p.get("DAG_DIR", "dag/INJ") + "/" + p.get("DAG_FILE_INJ", "pystampas_inj.dag")
)

metrics = check_dag_metrics(dag_file)

with open(report_dir + "/dag_metric.yml", "w") as f:
    yaml.dump(metrics, f)

# Create and save a summary of the analysis
analysis_params = get_analysis_params(p)

# Load XGBoost classifier if requested
withXGBoost = False

if args.xgbParams is not None:
    withXGBoost = True
    p_XGB = read_yaml(args.xgbParams)
    logger.info("Use XGBoost Classifier " + p_XGB["CLASSIFIER_NAME"])

    # Add warning here because it is easy to forget
    logger.info(
        "MAKE SURE THAT THE THRESHOLD CHOSEN IS FOR p_chi AND NOT FOR ANOTHER RANKING STATISTIC"
    )
    xgb_cl = xgb.XGBClassifier()
    xgb_cl.load_model("XGBoost/" + p_XGB["CLASSIFIER_NAME"] + ".json")

    statistic = "p_chi"
    p["DETECTION_STATISTIC"] = "p_chi"
    analysis_params["Detection statistic"] = p["DETECTION_STATISTIC"]


with open(report_dir + "/analysis_params.yml", "w") as f:
    yaml.dump(analysis_params, f, sort_keys=False)

# Copy all parameter files into the report directory
os.makedirs(report_dir + "/params", exist_ok=True)
logger.info("Copy all relevant parameter files into " + report_dir + "/params...")
os.popen("cp " + args.params_file + " " + report_dir + "/params")
copy_parameter_files(p, report_dir + "/params")

# Check output of background DAG
logger.info("Check that all required injections have been performed..")
check_inj_output(p)

####----- MAIN SCRIPT ----- ####

waveforms_dic = read_yaml(p["WAVEFORM_LIST"])
waveforms = list(waveforms_dic.keys())
# waveforms = os.listdir(p['INJ_DIR'])
statistic = p.get("DETECTION_STATISTIC", "p_lambda")  # Detection statistic to use

# Define custom numpy type for triggers (manage 3 detectors case)
ifos = p["IFOS"]
if len(ifos) == 2:
    trigger_dtype = trigger_2det_type
elif len(ifos) == 3:
    trigger_dtype = trigger_3det_type

vetos = {"noCut": "default"}
n_inj = p["INJ"]["N_INJ"]

# Read list of injections parameters created by the DAG
inj_params_file = p.get("DAG_DIR", "dag/INJ") + "/injection_parameters.txt"
try:
    injections = np.genfromtxt(inj_params_file)
except Exception as e:
    print(e)
    logger.error("Error: could not read file " + inj_params_file + ".")
    sys.exit(1)

## STEP 1 - Associate injections with triggers ##
if args.skip_associate == False:
    logger.info("Associate injections with triggers (1 to 1 correspondence)...")

    # Loop over each waveform
    for wvf in waveforms:
        logger.debug("Waveform : " + wvf)

        wvf_dir = p.get("INJ_DIR", "inj") + "/" + wvf
        wvf_params = read_inj_params(wvf)
        alphas = os.listdir(wvf_dir)
        n_alphas = len(alphas)

        all_triggers = np.empty(0, dtype=trigger_dtype)
        injections_list = []

        # Loop over amplitude factors and merge triggers
        for j, alpha in tqdm(enumerate(alphas)):
            good_triggers_noCut = np.empty(
                0, dtype=trigger_dtype
            )  # Without post-processing vetos
            good_triggers_allCut = np.empty(
                0, dtype=trigger_dtype
            )  # After post-processing vetos

            triggers_dir = wvf_dir + "/" + alpha
            triggers_noCut = merge_triggers(triggers_dir)
            if len(triggers_noCut) == 0:
                logger.warning("No trigger found in " + triggers_dir)
                continue

            # Add p_chi detection statistic if XGBoost is on
            if withXGBoost == True and "p_chi" not in triggers_noCut.dtype.names:
                logger.debug("Compute XGBoost detection statistic for each trigger")

                feature_list = p_XGB["FEATURES"]
                p_chi, chi = compute_pchi(
                    triggers_noCut, feature_list, xgb_cl, stat=statistic
                )
                triggers_noCut = rfn.rec_append_fields(
                    triggers_noCut, "chi", chi, dtypes="float64"
                )
                triggers_noCut = rfn.rec_append_fields(
                    triggers_noCut, "p_chi", p_chi, dtypes="float64"
                )

            triggers_allCut = triggers_noCut.copy()

            if float(alpha) == 0:
                logger.debug(
                    "Number of triggers in dry run: " + str(len(triggers_noCut))
                )
                continue

            # Apply post-processing vetos to the triggers
            if args.notch is not None:
                for f in args.notch:
                    triggers_allCut = remove_frequency(triggers_allCut, f)

                vetos["notch"] = args.notch

            if args.DQflags is not None:
                for ifo in args.DQflags:
                    filename = "DQflags/vetoed_segments_" + ifo + ".txt"
                    triggers_allCut = apply_DQveto(triggers_allCut, ifo, filename)

                vetos["DQflags"] = True

            if args.CutLowFreq is not None:
                triggers_allCut = apply_CutLowFreq(triggers_allCut, args.CutLowFreq)
                vetos["CutLowFreq"] = args.CutLowFreq

            if args.SNRfrac is not None:
                triggers_allCut = apply_SNRfrac(triggers_allCut, args.SNRfrac)
                vetos["SNRfrac"] = args.SNRfrac
            if args.minDuration is not None:
                triggers_allCut = apply_minDuration(triggers_allCut, args.minDuration)
                vetos["minDuration"] = args.minDuration

            if args.Rveto is not None:
                triggers_allCut = apply_Rveto(triggers_allCut, args.Rveto)
                vetos["Rveto"] = args.Rveto
            if args.maxAutopower is not None:
                triggers_allCut = apply_maxAutopower(triggers_allCut, args.maxAutopower)
                vetos["maxAutopower"] = args.maxAutopower

            if args.use_dry:
                dry_dir = wvf_dir + "/0.00e+00"
                if os.path.exists(dry_dir):
                    triggers_dry = merge_triggers(dry_dir)
                    triggers_allCut = remove_bkg_triggers(triggers_allCut, triggers_dry)
                    vetos["Dry run"] = True
                else:
                    logger.warning("Cannot found dry run directory " + dry_dir + ".")
            if args.rescale_low_frequency is not None:
                f_cut = args.rescale_low_frequency[0]
                value = args.rescale_low_frequency[1]
                rescale_low_frequency_triggers(
                    triggers_allCut, f_cut, value, statistic=statistic
                )
                vetos["Rescale low frequency"] = args.rescale_low_frequency
            # Match each injection with the corresponding trigger
            for i in range(len(injections)):
                # Read injection snr file
                network_snr = 0
                filename_snr = triggers_dir + "/snr_" + str(i) + ".txt"

                snrs = np.loadtxt(filename_snr, dtype=str)
                snrs_val = snrs[:, 1].astype(float)

                for snr in snrs_val:
                    network_snr += snr**2
                network_snr = np.sqrt(network_snr)

                start = injections[i, 0]
                injj = (
                    alpha,
                    start,
                    injections[i, 1],
                    injections[i, 2],
                    injections[i, 3],
                    injections[i, 4],
                    False,
                    network_snr,
                )
                injections_list.append(injj)
                duration = wvf_params["DURATION"]
                stop = start + duration
                fmin = wvf_params["FMIN"]
                fmax = wvf_params["FMAX"]

                good_trigger_allCut = match_injection(
                    triggers_allCut, start, stop, fmin, fmax, statistic=statistic
                )
                good_triggers_allCut = np.append(
                    good_triggers_allCut, good_trigger_allCut
                )
                good_trigger_noCut = match_injection(
                    triggers_noCut, start, stop, fmin, fmax, statistic=statistic
                )
                good_triggers_noCut = np.append(good_triggers_noCut, good_trigger_noCut)

                all_triggers = np.append(all_triggers, good_trigger_allCut)
            # np.save(result_dir + '/triggers_' + str(alpha) + '_allCut', good_triggers_allCut)
            # np.save(result_dir + '/triggers_' + str(alpha) + '_noCut', good_triggers_noCut)

        # End loop over amplitude factors

        injections_list = np.array(injections_list, dtype=inj_type)
        filename_triggers = (
            p.get("MERGED_TRIGGERS_DIR", "inj/results") + "/triggers_" + wvf + "_allCut"
        )
        filename_injections = (
            p.get("MERGED_TRIGGERS_DIR", "inj/results") + "/injections_" + wvf
        )
        np.save(filename_triggers, all_triggers)
        np.save(filename_injections, injections_list)

        logger.debug("Save triggers in " + filename_triggers)
        logger.debug("Save injections in" + filename_injections)

    logger.success("Done associate injections.\n")

else:
    logger.info("Skip associate injections. Go directly to next step.")

## STEP 2 - Compute detection efficiencies and make diagnostic plots ##

logger.info("Compute detection efficiency for each waveform...")

if args.threshold is not None:
    threshold = float(args.threshold)
    vetos["Threshold"] = args.threshold
    logger.debug(
        "Threshold on "
        + statistic
        + " to consider an injection recovered: "
        + format(threshold, ".2f")
    )
else:
    logger.warning("No threshold applied on " + statistic)
    threshold = 0.001
with open(report_dir + "/vetos.yml", "w") as f:
    yaml.dump(vetos, f, sort_keys=False)

# Summary arrays (to generate the main table in the HTML page)
hrss_90 = []
dist_90 = []
hrss_50 = []
dist_50 = []
hrss_0 = []
dist_0 = []
mean_freqs = []
durations = []

# LOOP OVER WAVEFORMS
for wvf in waveforms:
    logger.debug("Waveform: " + wvf)

    # Prepare report directory (e.g report/adiA/)
    os.makedirs(report_dir + "/" + wvf, exist_ok=True)
    os.makedirs(report_dir + "/" + wvf + "/diagnostic", exist_ok=True)
    os.makedirs(report_dir + "/" + wvf + "/efficiency", exist_ok=True)

    # Get parameters of the waveform (hrss, frequency range... in pystampas/waveforms/'wvf'.yml)
    inj_params = read_inj_params(wvf)

    # Read results
    triggers_allCut = np.load(save_dir + "/triggers_" + wvf + "_allCut.npy")
    injections = np.load(save_dir + "/injections_" + wvf + ".npy")

    # Compute efficiency for each amplitude factor
    alphas = np.sort(np.unique(injections["alpha"]))
    alphas = np.array(alphas).astype(float)
    alphas, efficiency, errors = compute_efficiency(
        triggers_allCut, injections, statistic=statistic, threshold=threshold
    )
    logger.debug(
        "Efficiency range: "
        + format(efficiency[0] * 100, ".0f")
        + " to "
        + format(efficiency[-1])
    )

    # Label recovered injection with the field 'found' = True
    injections = update_injections(
        injections, triggers_allCut, statistic=statistic, threshold=threshold
    )

    # Interpolate or fit efficiency curve
    x_alpha, y_mean, y_min, y_max = fit_efficiency(
        alphas, efficiency, errors, method=args.fit_method
    )

    # Get values at 50% and 90% detection efficiency and uncertainty on them
    alpha50, alpha50_p, alpha50_m = compute_value_at_eff(
        x_alpha, y_mean, y_min, y_max, 0.5
    )
    alpha90, alpha90_p, alpha90_m = compute_value_at_eff(
        x_alpha, y_mean, y_min, y_max, 0.9
    )

    # Get physical quantities from amplitude factors

    # Conversions memo :
    # injected time serie : sqrt(alpha) * h (see pystampas.injections.Injection l 132)
    # hrss ~ h              -> scales like sqrt(alpha)
    # energy ~ (dh / dt)**2 -> scales like alpha
    # distance ~ 1 / h      -> scales like 1 / sqrt(alpha)

    hrss0 = inj_params["HRSS"]  # hrss corresponding to alpha = 1
    hrss = hrss0 * np.sqrt(alphas)
    hrss50 = hrss0 * np.sqrt(alpha50)
    hrss50_p = hrss0 * np.sqrt(alpha50_p)
    hrss50_m = hrss0 * np.sqrt(alpha50_m)
    hrss90 = hrss0 * np.sqrt(alpha90)
    hrss90_p = hrss0 * np.sqrt(alpha90_p)
    hrss90_m = hrss0 * np.sqrt(alpha90_m)

    # Distance [Mpc]
    distance_adhoc = args.distance
    if distance_adhoc != 0 and inj_params["DISTANCE"] == "adhoc":
        distance0 = distance_adhoc
    else:
        distance0 = inj_params["DISTANCE"]  # Distance corresponding to alpha = 1
    distances = distance0 / np.sqrt(alphas)
    distance50 = distance0 / np.sqrt(alpha50)
    distance50_p = distance0 / np.sqrt(alpha50_m)
    distance50_m = distance0 / np.sqrt(alpha50_p)
    distance90 = distance0 / np.sqrt(alpha90)
    distance90_p = distance0 / np.sqrt(alpha90_m)
    distance90_m = distance0 / np.sqrt(alpha90_p)

    # Display and save results
    mf = 0.5 * (inj_params["FMIN"] + inj_params["FMAX"])
    mean_freqs.append(mf)
    durations.append(inj_params["DURATION"])

    hrss_50.append(
        format(hrss50, ".2e")
        + "-"
        + format(hrss50 - hrss50_m, ".2e")
        + "+"
        + format(hrss50_p - hrss50, ".2e")
    )
    dist_50.append(
        format(distance50, ".2e")
        + "-"
        + format(distance50 - distance50_m, ".2e")
        + "+"
        + format(distance50_p - distance50, ".2e")
    )

    hrss_90.append(
        format(hrss90, ".2e")
        + "-"
        + format(hrss90 - hrss90_m, ".2e")
        + "+"
        + format(hrss90_p - hrss90, ".2e")
    )
    dist_90.append(
        format(distance90, ".2e")
        + "-"
        + format(distance90 - distance90_m, ".2e")
        + "+"
        + format(distance90_p - distance90, ".2e")
    )

    hrss_0.append(format(hrss0, ".2e"))
    dist_0.append(format(distance0, ".2f"))
    logger.debug("hrss @50% : " + format(hrss50, ".3e") + ".")
    logger.debug("distance @50% : " + format(distance50, ".3e") + " Mpc.\n")
    data = np.column_stack((alphas, hrss, distances, efficiency, errors))
    np.savetxt(
        report_dir + "/" + wvf + "/eff_" + str(threshold) + ".txt",
        data,
        fmt="%.3e %3e %3e %.3f %.5f",
        header="amplitude \t hrss \t distance [Mpc] Efficiency \t Error",
    )

    # Make plots
    logger.debug("Make efficiency and diagnostic plots...")
    eff_dir = report_dir + "/" + wvf + "/efficiency"
    os.makedirs(eff_dir, exist_ok=True)
    # x_values, eff, errors, x_label, title, filename
    plot_efficiency(
        hrss,
        efficiency,
        errors,
        "hrss",
        "Efficiency - " + wvf + " -threshold=" + str(threshold),
        eff_dir + "/efficiency_hrss_" + str(threshold) + ".png",
        args.fit_method,
    )
    plot_efficiency(
        distances,
        efficiency,
        errors,
        "distance",
        "Efficiency - " + wvf + " -threshold=" + str(threshold),
        eff_dir + "/efficiency_dist_" + str(threshold) + ".png",
        args.fit_method,
    )

    diagnostic_dir = report_dir + "/" + wvf + "/diagnostic"
    os.makedirs(diagnostic_dir, exist_ok=True)
    make_diagnostic_plots_inj(
        triggers_allCut, injections, diagnostic_dir, inj_params, statistic
    )

    # End loop over waveforms

# Save summary of results for each waveform
results = np.array(
    [
        waveforms,
        hrss_0,
        dist_0,
        hrss_50,
        dist_50,
        hrss_90,
        dist_90,
        mean_freqs,
        durations,
    ]
)
header = "Waveform hrss0 dist0 energy0 hrss50 dist50 hrss90 dist90 energy50 f0 dur"
np.savetxt(report_dir + "/results.txt", np.transpose(results), fmt="%s", header=header)

# html_dir = p["HTML_DIR"] + "/injections"
# make_inj_html(html_dir, report_dir)

HTMLReport(p["HTML_DIR"], "report", analysis="inj", ifos=p["IFOS"])
