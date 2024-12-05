# -*- coding: utf-8 -*-
"""
Evaluate an XGBoost classifier on a given set of validation waveforms.

Arguments
---------
params_file : str
    Path to XGBoost parameters file.

thr1 : float
    Threshold on main PySTAMPAS detection statistic for injection recovery.

thr2 : float
    Threshold on p_chi for injection recovery.

--classifier_name : str, optional.
    Name of classifier to use. If not specified, will use the one defined in the 
    parameters file.
"""
import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
import xgboost as xgb
from loguru import logger
from scipy.optimize import curve_fit

from postprocessing.bkg_functions import compute_far
from postprocessing.inj_functions import compute_errorbar
from pystampas.params import read_inj_params, read_yaml
from pystampas.trigger import trigger_2det_type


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
        help="Path to XGBoost parameters file",
    )
    parser.add_argument(
        "thr1",
        type=float,
        help="Threshold on initial ranking statistic",
    )
    parser.add_argument(
        "thr2",
        type=float,
        help="Threshold on rescaled detection statistic",
    )
    parser.add_argument(
        "--classifier_name",
        type=str,
        default=None,
        help="Path to XGBoost classifier to evaluate",
    )

    args = parser.parse_args()

    return args


def merge_injection_triggers(triggers_dict):
    triggers = np.empty(0, dtype=trigger_2det_type)
    for wvf in triggers_dict.keys():
        triggers = np.append(triggers, triggers_dict[wvf])

    true_triggers = triggers["p_lambda"] != 0
    triggers = triggers[true_triggers]
    return triggers


def compute_pchi(triggers, feature_list, classifier, stat="p_lambda"):
    formatted_triggers = np.zeros((len(triggers), len(feature_list)))
    for i, feature in enumerate(feature_list):
        if feature == "FMEAN":
            formatted_triggers[:, i] = (triggers["fmin"] + triggers["fmax"]) / 2
        if feature == "DELTA_F":
            formatted_triggers[:, i] = triggers["fmax"] - triggers["fmin"]
        if feature == "SNR_RATIO":
            formatted_triggers[:, i] = triggers["snr1"] / triggers["snr2"]
        else:
            formatted_triggers[:, i] = triggers[feature]

    chi = classifier.predict_proba(formatted_triggers)
    p_chi = triggers[stat] * chi[:, 1]

    return p_chi, chi[:, 1]


def compute_efficiency(triggers_stat, injections, threshold=0.1):
    alphas = np.unique(injections["alpha"])

    efficiency = np.zeros(len(alphas))
    errors = np.zeros(len(alphas))

    # Loop over alpha factors
    for j, alpha in enumerate(alphas):
        triggers_alpha = triggers_stat[injections["alpha"] == alpha]
        n_recovered = len(triggers_alpha[triggers_alpha >= threshold])
        efficiency[j] = n_recovered / len(triggers_alpha)

        # Compute 1 sigma error bar
        error = compute_errorbar(efficiency[j], n_recovered, len(triggers_alpha))
        errors[j] = error

    order = np.argsort(alphas)
    alphas = np.sort(alphas)
    efficiency = efficiency[order]
    errors = errors[order]

    return alphas, efficiency, errors


def logistic_curve(x, k, x0):
    return 1 / (1 + np.exp(-k * (x - x0)))


args = parse_input()

logger.info("Start evaluation of XGBoost classifier")

p = read_yaml(args.params_file)

classifier_name = args.classifier_name
if classifier_name == None:
    classifier_name = p["CLASSIFIER_NAME"]
    logger.debug("No classifier specified. Will use " + classifier_name + ".")

classifier_file = "XGBoost/" + classifier_name + ".json"

classifier = xgb.XGBClassifier()
classifier.load_model(fname=classifier_file)
logger.success("Read classifier.")

report_dir = p.get("XGB_REPORT_DIR", "report/XGBoost")
os.makedirs(report_dir, exist_ok=True)
logger.debug("Set up report directory at " + report_dir)

# 1 - Read evaluation dataset

feature_list = p["FEATURES"]
statistic_initial = p["DETECTION_STATISTIC"]

# 1.1 - Background
triggers_bkg_validation = np.load("XGBoost/triggers_bkg_validation.npy")

# 1.2 - Injections
triggers_wvfs_eval = {}
inj_params_eval = {}

for wvf in p["WAVEFORMS_VALIDATION"]:
    triggers_wvfs_eval[wvf] = np.load(
        p["INJ_DIR"] + "/" + "triggers_" + wvf + "_allCut.npy"
    )
    inj_params_eval[wvf] = np.load(p["INJ_DIR"] + "/" + "injections_" + wvf + ".npy")

triggers_inj_eval = merge_injection_triggers(triggers_wvfs_eval)

pchi_bkg, chi_bkg = compute_pchi(
    triggers_bkg_validation, feature_list, classifier, stat=statistic_initial
)
pchi_inj, chi_inj = compute_pchi(
    triggers_inj_eval, feature_list, classifier, stat=statistic_initial
)

# Compute new detection efficiencies

p_lambda_thr = args.thr1
p_chi_thr = args.thr2
logger.debug(
    "Threshold on " + statistic_initial + "for recovery: " + format(p_lambda_thr, ".2f")
)
logger.debug("Threshold on p_chi for recovery: " + format(p_chi_thr, ".2f"))

N_inj_recovered_p_lambda = len(
    triggers_inj_eval[triggers_inj_eval[statistic_initial] > p_lambda_thr]
)
N_inj_recovered_p_chi = len(triggers_inj_eval[pchi_inj > p_chi_thr])

print("Number of recovered injections for each detection statistic:")
print("p_lambda: " + str(N_inj_recovered_p_lambda))
print("p_chi: " + str(N_inj_recovered_p_chi))
print(
    "Increase: "
    + format(
        (N_inj_recovered_p_chi - N_inj_recovered_p_lambda)
        * 100
        / N_inj_recovered_p_lambda,
        ".1f",
    )
    + " %."
)

# Compute old and new detection efficiencies for each waveform

results = np.zeros((len(p["WAVEFORMS_VALIDATION"]), 3), dtype="<U20")

for i, wvf in enumerate(p["WAVEFORMS_VALIDATION"]):
    logger.info("Compute detection efficiency for waveform " + wvf)
    results[i, 0] = wvf
    wvf_params = read_inj_params(wvf)
    hrss0 = wvf_params["HRSS"]

    pl = triggers_wvfs_eval[wvf][statistic_initial]
    pchi, _ = compute_pchi(
        triggers_wvfs_eval[wvf], feature_list, classifier, stat=statistic_initial
    )
    alpha, efficiency, error = compute_efficiency(
        pl, inj_params_eval[wvf], threshold=p_lambda_thr
    )
    alpha2, efficiency2, error2 = compute_efficiency(
        pchi, inj_params_eval[wvf], threshold=p_chi_thr
    )

    hrss = hrss0 * np.sqrt(alpha)  # alpha = alpha2

    p0 = [5, np.mean(np.log10(hrss))]
    try:
        popt, pcov = curve_fit(logistic_curve, np.log10(hrss), efficiency, p0=p0)
    except:
        popt = p0

    try:
        popt2, pcov2 = curve_fit(logistic_curve, np.log10(hrss), efficiency2, p0=p0)
    except:
        popt2 = p0

    hrss50_plambda = 10 ** popt[1]
    hrss50_pchi = 10 ** popt2[1]
    decrease = -(hrss50_plambda - hrss50_pchi) / hrss50_plambda
    print("hrss@50% without XGBoost: " + format(hrss50_plambda, ".2e"))
    print("hrss@50% with XGBoost: " + format(hrss50_pchi, ".2e"))
    print("Relative change: " + format(decrease * 100, ".1f") + " %")

    results[i, 1] = format(hrss50_plambda, ".2e")
    results[i, 2] = format(hrss50_pchi, ".2e")

    xx = np.linspace(np.min(np.log10(hrss)), np.max(np.log10(hrss)), 100)
    xxx = 10**xx

    plt.figure()
    ax = plt.gca()
    ax.errorbar(hrss, efficiency, error, marker="o", linestyle="", color="C0")
    ax.errorbar(hrss, efficiency2, error2, marker="o", linestyle="", color="C1")
    ax.plot(xxx, logistic_curve(xx, popt[0], popt[1]), color="C0", label=r"$p\Lambda$")
    ax.plot(xxx, logistic_curve(xx, popt2[0], popt2[1]), color="C1", label=r"$p\chi$")

    ax.legend(fontsize=15)
    ax.set_xscale("log")
    plt.savefig(report_dir + "/eff_" + wvf + ".png")

np.savetxt(report_dir + "/hrss50.txt", results, fmt="%s")
logger.success("Saved plots and results in " + report_dir + ".")
