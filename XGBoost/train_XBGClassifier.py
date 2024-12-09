# -*- coding: utf-8 -*-
"""
Train an XGBoost classifier on a given set of background and injection triggers.

Arguments
---------
params_file : str
    Path to XGBoost parameters file.
"""

import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
import xgboost as xgb
import yaml
from loguru import logger
from sklearn.model_selection import train_test_split

from postprocessing.bkg_functions import compute_far
from pystampas.params import read_yaml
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

    args = parser.parse_args()

    return args


def merge_injection_triggers(triggers_dict):
    triggers = np.empty(0, dtype=trigger_2det_type)
    for wvf in triggers_dict.keys():
        triggers = np.append(triggers, triggers_dict[wvf])

    true_triggers = triggers["p_lambda"] != 0
    triggers = triggers[true_triggers]
    return triggers


def extract_features(triggers, feature_list):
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
    return formatted_triggers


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


args = parse_input()

logger.info("Start XGboost training.")

p = read_yaml(args.params_file)
report_dir = p.get("XGB_REPORT_DIR", "report/XGBoost")
os.makedirs(report_dir, exist_ok=True)
logger.debug("Set up report directory at " + report_dir)


feature_list = p["FEATURES"]
logger.debug("Features used for training: " + ", ".join(feature_list))


# Define background datasets (training and evaluation)
logger.info("Read PySTAMPAS output (background and injection triggers)")
triggers_bkg_file = p["BKG_TRIGGERS_FILE"]

triggers_bkg = np.load(triggers_bkg_file)

t_start = np.min(triggers_bkg["start1"])
t_end = np.max(triggers_bkg["start1"] + triggers_bkg["duration"])
duration_total = t_end - t_start
fraction_validation = p.get("BKG_VALIDATION_SET", 0.2)
t_split = t_end - duration_total * fraction_validation

triggers_bkg_training = triggers_bkg[triggers_bkg["start1"] <= t_split]
triggers_bkg_validation = triggers_bkg[triggers_bkg["start1"] > t_split]

logger.debug("Triggers used for training: " + str(len(triggers_bkg_training)))
logger.debug("Triggers used for validation: " + str(len(triggers_bkg_validation)))

np.save("XGBoost/triggers_bkg_training", triggers_bkg_training)
np.save("XGBoost/triggers_bkg_validation", triggers_bkg_validation)

X_train_bkg = extract_features(triggers_bkg_training, feature_list)
y_train_bkg = np.zeros(len(X_train_bkg))

X_eval_bkg = extract_features(triggers_bkg_validation, feature_list)
y_eval_bkg = np.zeros(len(X_eval_bkg))


# Define signal datasets
# logger.debug("Waveforms used for traning: " + ", ".join(p["WAVEFORMS_TRAINING"]))
# triggers_wvfs_training = {}
# inj_params_training = {}

# for wvf in p["WAVEFORMS_TRAINING"]:
#     triggers_wvfs_training[wvf] = np.load(
#         p["INJ_DIR"] + "/" + "triggers_" + wvf + "_allCut.npy"
#     )
#     inj_params_training[wvf] = np.load(
#         p["INJ_DIR"] + "/" + "injections_" + wvf + ".npy"
#     )

# triggers_inj_training = merge_injection_triggers(triggers_wvfs_training)

triggers_inj = np.load(p["INJ_TRIGGERS_FILE"])

triggers_inj_training, triggers_inj_eval = train_test_split(
    triggers_inj, train_size=0.8
)

X_train_inj = extract_features(triggers_inj_training, feature_list)
y_train_inj = np.ones(len(X_train_inj))

triggers_wvfs_eval = {}
inj_params_eval = {}

# for wvf in p["WAVEFORMS_VALIDATION"]:
#     triggers_wvfs_eval[wvf] = np.load(
#         p["INJ_DIR"] + "/" + "triggers_" + wvf + "_allCut.npy"
#     )
#     inj_params_eval[wvf] = np.load(p["INJ_DIR"] + "/" + "injections_" + wvf + ".npy")

# Òtriggers_inj_eval = merge_injection_triggers(triggers_wvfs_eval)

X_eval_inj = extract_features(triggers_inj_eval, feature_list)
y_eval_inj = np.ones(len(X_eval_inj))


logger.info("Number of background triggers in training set: " + str(len(X_train_bkg)))
logger.info("Number of signal triggers in training set: " + str(len(X_train_inj)))

X_train = np.append(X_train_bkg, X_train_inj, axis=0)
y_train = np.append(y_train_bkg, y_train_inj, axis=0)

X_eval = np.append(X_eval_bkg, X_eval_inj, axis=0)
y_eval = np.append(y_eval_bkg, y_eval_inj, axis=0)

imbalance_ratio = len(X_train_bkg) / len(X_train_inj)
# imbalance_ratio = 1
logger.info("Training classifier...")
classifier = xgb.XGBClassifier(
    n_estimators=p["N_ESTIMATORS"],
    max_depth=p["MAX_DEPTH"],
    learning_rate=p["LEARNING_RATE"],
    objective="binary:logistic",
    scale_pos_weight=imbalance_ratio,
)
classifier.fit(X_train, y_train, verbose=True, eval_set=[(X_eval, y_eval)])

classifier.save_model("XGBoost/" + p["CLASSIFIER_NAME"] + ".json")
logger.success(
    "Classifier trained and saved as "
    + p["CLASSIFIER_NAME"]
    + '.json. Run "evaluate_classifier.py" to check its performances.'
)


# Validation dataset

statistic_initial = p[
    "DETECTION_STATISTIC"
]  # Main PySTAMPAS detection statistic (usually p_lambda or Lambda)

pchi_bkg, chi_bkg = compute_pchi(
    triggers_bkg_validation, feature_list, classifier, stat=statistic_initial
)
pchi_inj, chi_inj = compute_pchi(
    triggers_inj_eval, feature_list, classifier, stat=statistic_initial
)

# 2 - Compute confusion matrix and standard classification metrics
N_bkg = len(triggers_bkg_validation)
N_inj = len(triggers_inj_eval)
N_tot = N_bkg + N_inj

N_true_positive = len(chi_inj[chi_inj > 0.5])
N_false_negative = len(chi_inj[chi_inj <= 0.5])
N_true_negative = len(chi_bkg[chi_bkg <= 0.5])
N_false_positive = len(chi_bkg[chi_bkg > 0.5])

logger.info("Results on validation set:")

print("Confusion matrix:")
print("TP: " + str(N_true_positive))
print("TN: " + str(N_true_negative))
print("FP: " + str(N_false_positive))
print("FN: " + str(N_false_negative))

accuracy = (N_true_negative + N_true_positive) / N_tot
precision = N_true_positive / (N_true_positive + N_false_positive)
recall = N_true_positive / (N_true_positive + N_false_negative)
print("\nAccuracy: " + format(accuracy, ".2f"))
print("Precision: " + format(precision, ".2f"))
print("Recall: " + format(recall, ".2f"))

# TODO: save this numbers somewhere
results = {
    "TP": N_true_positive,
    "TN": +N_true_negative,
    "FP": N_false_positive,
    "FN": N_false_negative,
    "Accuracy": accuracy,
    "Precision": precision,
    "Recall": recall,
}

with open(report_dir + "/results_" + p["CLASSIFIER_NAME"] + ".yml", "w") as f:
    yaml.dump(results, f)

# 3 - Compute and plot FAR curves with p_chi

p_lambda, far_p_lambda = compute_far(
    triggers_bkg_validation[statistic_initial], lifetime=1
)
p_chi, far_p_chi = compute_far(pchi_bkg, lifetime=1)

plt.figure()
ax = plt.gca()
ax.plot(p_lambda, far_p_lambda, label=statistic_initial)
ax.plot(p_chi, far_p_chi, label=r"$p_\chi$")
ax.set_yscale("log")
ax.set_ylabel("Cumulative number of triggers", fontsize=15)
ax.set_xlabel("Detection statistic", fontsize=15)
ax.set_title("Representative FAR curves for validation dataset", fontsize=15)
ax.tick_params(axis="both", labelsize=15)
ax.legend(fontsize=15)
plt.savefig(report_dir + "/FAR_curves.png")

logger.success(
    "Computed and ploted FAR curve for p_chi at " + report_dir + "/FAR_curves.png."
)

# Compute new detection efficiencies

# n_loudest_thr = int(p.get('RECOVERY_THR', 1))
# print(n_loudest_thr)
# p_lambda_sorted = np.sort(p_lambda)
# p_chi_sorted = np.sort(p_chi)
# p_lambda_thr = p_lambda_sorted[-n_loudest_thr]
# p_chi_thr = p_chi_sorted[-n_loudest_thr]
# logger.debug('Threshold on p_lambda for recovery: ' + format(p_lambda_thr, '.2f'))
# logger.debug('Threshold on p_chi for recovery: ' + format(p_chi_thr, '.2f'))

# N_inj_recovered_p_lambda = len(triggers_inj_eval[triggers_inj_eval['p_lambda']>p_lambda_thr])
# N_inj_recovered_p_chi = len(triggers_inj_eval[pchi_inj>p_chi_thr])

# print('Number of recovered injections for each detection statistic:')
# print('p_lambda: ' + str(N_inj_recovered_p_lambda))
# print('p_chi: ' + str(N_inj_recovered_p_chi))

eval_set = np.column_stack((X_eval, y_eval))
np.savetxt("XGBoost/eval_set.txt", eval_set)
