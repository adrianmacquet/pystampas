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


--xgbModel : str, optional
    Name of the XGBClassifier if you wish to apply XGBoost and evaluate its performance.
    (e.g --xgbModel MyThirdModel_Aug11)
"""

import argparse
import os
import sys

import numpy as np
import yaml
from bkg_functions import merge_triggers
from generate_html import make_inj_html
from inj_functions import (compute_efficiency, compute_hrss50,
                           compute_hrss_at_eff, match_injection,
                           update_injections)
from inj_plots import make_diagnostic_plots_inj, plot_efficiency
from loguru import logger
from tqdm import tqdm
from utils import (check_dag_metrics, check_inj_output, copy_parameter_files,
                   get_analysis_params)

from pystampas.params import read_inj_params, read_params, read_yaml
from pystampas.trigger import trigger_2det_type, trigger_3det_type
from vetos import (apply_CutLowFreq, apply_DQveto, apply_maxAutopower,
                   apply_minDuration, apply_Rveto, apply_SNRfrac,
                   remove_bkg_triggers, remove_frequency)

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
        "--xgbModel", type=str, help="Name of the XGBClassifier you want to apply"
    )

    args = parser.parse_args()

    return args


args = parse_input()

if args.xgbModel is not None:
    logger.info("\n----\nRun postprocessing for INJ dag << with XGBoost >>")
    withXGBoost = True

    import warnings

    import numpy.lib.recfunctions as rfn
    import xgboost as xgb
    from xgb_preproc_functions import xgb_format

    from pystampas.trigger import trigger_2detXGB_type, trigger_3detXGB_type

    warnings.simplefilter(action="ignore", category=FutureWarning)

    logger.debug("\n>>Read xgboost parameter file " + "params/xgb.yml")
    xgb_p = read_params("params/xgb.yml", analysis_type="xgb")
    xgb_dir = xgb_p.get("XGB_DIR", "xgboost")

    logger.debug(
        "\nRead XGBoost Model from < " + args.xgbModel + " > Phase 1 training project."
    )
    xgb_cl = xgb.XGBClassifier()
    xgb_cl.load_model("Phase1/" + xgb_dir + "/" + args.xgbModel + "/XGBClassifier.json")
else:
    logger.info("\nRun postprocessing for INJ dag\n")
    withXGBoost = False

# Read parameters and prepare output directories
p = read_params(args.params_file, analysis_type="inj")

save_dir = p.get("MERGED_TRIGGERS_DIR", "inj/results")
report_dir = p.get("INJ_REPORT_DIR", "report/inj")
if withXGBoost:
    report_dir = report_dir + "_p_chi"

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
del analysis_params["Detection statistic used"]
analysis_params["Detection statistic used for injection association"] = p[
    "DETECTION_STATISTIC"
]

if withXGBoost:
    analysis_params["Detection statistic used to compute efficiency"] = "p_chi"
else:
    analysis_params["Detection statistic used to compute efficiency"] = p[
        "DETECTION_STATISTIC"
    ]

with open(report_dir + "/analysis_params.yml", "w") as f:
    yaml.dump(analysis_params, f)

# Copy all parameter files into the report directory
os.makedirs(report_dir + "/params", exist_ok=True)
logger.info("Copy all relevant parameter files into " + report_dir + "/params...")
os.popen("cp " + args.params_file + " " + report_dir + "/params")
copy_parameter_files(p, report_dir + "/params")

# Check output of background DAG
logger.info("\Check that all required injections have been performed..")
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
    if withXGBoost:
        trigger_dtype_XGB = trigger_2detXGB_type
elif len(ifos) == 3:
    trigger_dtype = trigger_3det_type
    if withXGBoost:
        trigger_dtype_XGB = trigger_3detXGB_type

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

        if withXGBoost:
            all_triggers = np.empty(0, dtype=trigger_dtype_XGB)
        else:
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

                if withXGBoost:
                    chi = xgb_cl.predict_proba(xgb_format(good_trigger_allCut, xgb_p))[
                        :, 1
                    ]
                    p_chi = chi * good_trigger_allCut["p_lambda"]
                    good_trigger_allCut = rfn.rec_append_fields(
                        good_trigger_allCut, "chi", chi, dtypes="float64"
                    )
                    good_trigger_allCut = rfn.rec_append_fields(
                        good_trigger_allCut, "p_chi", p_chi, dtypes="float64"
                    )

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

if withXGBoost:
    statistic = "p_chi"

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

    # Label recovered injection with the field 'found' = True
    injections = update_injections(
        injections, triggers_allCut, statistic=statistic, threshold=threshold
    )

    # Get physical quantities from amplitude factors

    # Conversions memo :
    # injected time serie : sqrt(alpha) * h (see pystampas.injections.Injection l 132)
    # hrss ~ h              -> scales like sqrt(alpha)
    # energy ~ (dh / dt)**2 -> scales like alpha
    # distance ~ 1 / h      -> scales like 1 / sqrt(alpha)

    hrss0 = inj_params["HRSS"]  # hrss corresponding to alpha = 1
    hrss = hrss0 * np.sqrt(alphas)

    hrss50 = compute_hrss50(hrss, efficiency, errors)
    alpha50 = (hrss50 / inj_params["HRSS"]) ** 2

    hrss90 = compute_hrss_at_eff(hrss, efficiency, errors, 0.9)
    alpha90 = (hrss90 / inj_params["HRSS"]) ** 2

    # Distance [Mpc]
    distance_adhoc = args.distance
    if distance_adhoc != 0 and inj_params["DISTANCE"] == "adhoc":
        distance0 = distance_adhoc
    else:
        distance0 = inj_params["DISTANCE"]  # Distance corresponding to alpha = 1
    distances = distance0 / np.sqrt(alphas)
    distance50 = distance0 / np.sqrt(alpha50)
    distance90 = distance0 / np.sqrt(alpha90)

    # Energy (depends on distance) [Solar masses]
    # energy_dic = inj_params.get('ENERGY', 0)
    # energy0 = compute_waveform_energy(wvf, distance0)
    # energy50 = energy0 * alpha50
    # energies = energy0 * alphas

    # Safety check
    #     if not np.isclose(energy_dic, energy0, rtol=1e-2) and inj_params['DISTANCE'] != 'adhoc':
    #         print('Warning : signal energy computed from strain data differs from the value \
    # given in the waveforms dictionary (' + format(energy0, '.2e') + ' instead of '\
    # + format(energy_dic, '.2e') + ').')

    # Display and save results
    mf = 0.5 * (inj_params["FMIN"] + inj_params["FMAX"])
    mean_freqs.append(mf)
    durations.append(inj_params["DURATION"])

    hrss_50.append(format(hrss50, ".2e"))
    dist_50.append(format(distance50, ".2f"))

    hrss_90.append(format(hrss90, ".2e"))
    dist_90.append(format(distance90, ".2f"))

    hrss_0.append(format(hrss0, ".2e"))
    dist_0.append(format(distance0, ".2f"))
    logger.debug("hrss @50% : " + format(hrss50, ".3e") + ".")
    logger.debug("distance @50% : " + format(distance50, ".3e") + " Mpc.\n")
    data = np.column_stack((alphas, efficiency, errors))
    np.savetxt(
        report_dir + "/" + wvf + "/eff_" + str(threshold) + ".txt",
        data,
        fmt="%.3e %.3f %.5f",
        header="ALPHA \t Efficiency \t Error",
    )

    # Make plots
    logger.debug("Make efficiency and diagnostic plots...")
    eff_dir = report_dir + "/" + wvf + "/efficiency"
    os.makedirs(eff_dir, exist_ok=True)

    plot_efficiency(
        hrss,
        efficiency,
        errors,
        "hrss",
        hrss50,
        eff_dir + "/efficiency_hrss_" + str(threshold) + ".png",
    )
    plot_efficiency(
        distances,
        efficiency,
        errors,
        "distance",
        distance50,
        eff_dir + "/efficiency_dist_" + str(threshold) + ".png",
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

if withXGBoost:
    html_dir = p["HTML_DIR"] + "/injections_p_chi"
else:
    html_dir = p["HTML_DIR"] + "/injections"
make_inj_html(html_dir, report_dir)

logger.success("Post-processing done. HTML report pages in: " + html_dir + ".")
