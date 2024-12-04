#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Dec  4 09:56:48 2024

@author: maquet
"""

import argparse
import glob
from loguru import logger
import numpy as np
from tqdm import tqdm

def parse_input():
    """Parse user arguments.

    Returns
    -------
    args : argparse.Namespace
        Object that contains arguments.
    """
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "triggers_dir",
        type=str,
        help="Path to directory containing trigger files",
    )
    parser.add_argument(
        "output_file",
        type=str,
        help="Path to output file",
    )
    args = parser.parse_args()

    return args

def merge_triggers(triggers_dir, thr=np.NINF, statistic="p_lambda"):
    """Merge all trigger files in a directory into a single trigger array.

    Triggers are represented by a numpy structured array which contains relevant informations
    (p_lambda, snr, time, duration, frequency, etc).

    Parameters
    ----------
    triggers_dir : str
        Path to triggers directory (output of STAGE2 dag).

    thr : float, optional
        Threshold on ranking statistic to save .

    statistic: str, optional
        Ranking statistic to use. Default is p_lambda.

    Returns
    -------
    all_triggers : [trigger_type]
        Array containing triggers caracteristics.
    """

    trigger_files = glob.glob(triggers_dir + "/trigger*")
    logger.info(str(len(trigger_files)) + "files to read")

    trigger_example = np.load(trigger_files[0])
    estimated_n_triggers = len(trigger_example) * len(trigger_files)
    logger.info("Estimated " + str(estimated_n_triggers) + " triggers to read")
    if estimated_n_triggers > 1e6:
        logger.warning(
            "High number triggers to read. This could take time or even saturate the RAM. \
                       Consider setting a minimal threshold on the ranking statistic to read triggers with the --threshold argument."
        )

    trigger_dtype = (
        trigger_example.dtype
    )  # Assume that all trigger files has the same dtype, which should be the case

    all_triggers = np.empty(0, dtype=trigger_dtype)

    # TODO: improve that loop with something more memory-efficient
    for f in tqdm(trigger_files):
        try:
            triggers = np.load(f)
        except Exception as e:
            logger.error("Error occured when reading file " + f + " :")
            print(e)

        # Select only triggers with p_lambda above threshold
        if type(thr) == int or type(thr) == float:
            stat = triggers[statistic]
            mask = stat >= thr
            triggers = triggers[mask]

        all_triggers = np.append(all_triggers, triggers)
    return all_triggers

args = parse_input()

triggers = merge_triggers(args.triggers_dir)
    
np.save(args.output_file, triggers)
logger.success(str(len(triggers)) + ' merged and saved in ' + args.output_file)

