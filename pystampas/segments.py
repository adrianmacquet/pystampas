#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Functions to generate and manage analysis segments."""
import os
import sys

from gwpy.segments import DataQualityDict, DataQualityFlag

from pystampas.params import read_yaml
from loguru import logger

def read_veto_definer_files(veto_definer_dir, veto_definer_files):
    """
    Read one or several veto definer files and query the DQsegDB database for active segments.

    Parameters
    ----------
    veto_definer_dir : str
        Path to directory containing veto definer viles.
    veto_definer_files : list
        Veto definer files to read.

    Returns
    -------
    vetos : gwpy.segments.DataQualityDict
        DataQualityDict object containing the list of vetoes and their active segments

    """
    for veto_definer_file in veto_definer_files:
        # Querying the database for the list of segments corresponding to each veto
        # can be very long, so we put files in the pystampas/vetos directory that
        # already contain the list of segments for usual veto definer files.

        veto_segments_file = veto_definer_dir + "/" + veto_definer_file[:-3] + "h5"

        if os.path.exists(veto_segments_file):
            try:
                vetos = DataQualityDict.read(veto_segments_file)
            except Exception as e:
                logger.error(
                    "Error: impossible to read vetos file " + veto_segments_file + "."
                )
                print(e)
                sys.exit(1)

        else:
            logger.debug(
                "Need to query the database for active segments. This can take \
time..."
            )
            vetos = DataQualityDict.from_veto_definer_file(
                veto_definer_dir + "/" + veto_definer_file
            )
            try:
                vetos.populate()
            except RuntimeError as e:
                print(e)
                logger.error("Init proxy to access the database first.")

    return vetos

def generate_segments(ifo, run, calibration, t_start, t_end, params_file):
    """Generate segments for a (single) given detector, run and calibration.

    Parameters
    ----------
    ifo : str
        Detector name
    run : str
        Run
    calibration : str
        Calibration
    t_start : float, optional
        GPS start time
    t_end : float, optional
        GPS end time
    params_file : str
        Path to parameters file (e.g 'params/run.yml') containing run info
        (science flags, veto definer files...).
    """
    # Open run params file
    runs_cfg = read_yaml(params_file)
    run_cfg = runs_cfg[run][ifo][calibration]

    # Get science segments
    science_flag = run_cfg["SCIENCE_FLAG"]
    try:
        print("\nQuery science segments from " + science_flag + "...")
        science_segments = DataQualityFlag.query(science_flag, t_start, t_end)
    except Exception as e:
        print("Error when querying science segments for ifo " + ifo)
        print(e)
        sys.exit(1)
    print(
        "Livetime of science segments: "
        + format(float(science_segments.livetime) / 86400, ".2f")
        + " days."
    )
    science_segments.active.write("science_segments.txt")

    # Get veto definer file
    print("Read veto definer files...")

    veto_definer_files = run_cfg["VETO_DEFINER_FILES"]
    veto_definer_dir = (
        os.environ["STAMPASDIR"] + "/" + runs_cfg.get("VETO_DEFINER_DIR", "vetos")
    )
    segments = science_segments
    for veto_definer_file in veto_definer_files:
        # Querying the database for the list of segments corresponding to each veto
        # can be very long, so we put files in the pystampas/vetos directory that
        # already contain the list of segments for usual veto definer files.

        veto_segments_file = veto_definer_dir + "/" + veto_definer_file[:-3] + "h5"

        if os.path.exists(veto_segments_file):
            print(
                "Read file: "
                + veto_segments_file
                + " that contains the \
active segments for the flags defined in "
                + veto_definer_file
            )
            try:
                vetos = DataQualityDict.read(veto_segments_file)
            except Exception as e:
                print(
                    "Error: impossible to read vetos file " + veto_segments_file + "."
                )
                print(
                    "Please check that this file exists or generate it with stampas --get_vetos."
                )
                print(e)
                sys.exit(1)

        else:
            print(
                "Need to query the database for active segments. This can take \
time..."
            )
            vetos = DataQualityDict.from_veto_definer_file(
                veto_definer_dir + "/" + veto_definer_file
            )
            try:
                vetos.populate()
            except RuntimeError as e:
                print(e)
                print("Init proxy to access the database first.")

        # Get vetos from the specified categories
        cats = run_cfg["CAT"]
        print("Remove vetos of categories " + str(cats))
        my_vetos = DataQualityFlag()

        if len(cats) > 0:
            for v in vetos:
                if vetos[v].ifo == ifo and vetos[v].category in cats:
                    my_vetos = my_vetos | vetos[v]
                    # print(vetos[v].livetime)
                    # print(v)
                    # print(vetos[v].active)
            # segments.known.write('before.txt')
            segments = segments - my_vetos
            # segments.known.write('after.txt')
        # End loop over veto definer files
    print(
        "Livetime after veto removal: "
        + format(float(segments.livetime) / 86400, ".2f")
        + " days."
    )

    my_vetos.known.write("vetos.txt")
    return segments


def generate_intersected_segments(
    params_file, run, ifos, calibration, t_start, t_end, output_file=None, min_dur=None
):
    """Generate analysis segments for a given detector network.

    Segments are first generated for each single detector then intersected
    between each detectors.

    Parameters
    ----------
    params_file : str
        Path to parameters file (e.g 'params/run.yml') containing run info
        (science flags, veto definer files...).
    run : str
        Run (e.g 'O3').
    ifos : [str]
        List of detectors (e.g ['H1', 'L1']).
    calibration : [str]
        Name of calibration to use for each detector (e.g ['C00', 'C00']). The
        order should match the one of 'ifos'.
    t_start : float
        GPS start time.
    t_end : float,
        GPS end time.
    output_file : str, optional
        Path to output segments file. Default is 'segments/segments-ifos.txt'.
    min_dur : float, optional
        Minimal duration of segments [s].
    """

    print("Generate segments for")
    print("IFOS: " + " ".join(ifos))
    print("RUN: " + run)
    print("CALIBRATION: " + " ".join(calibration))
    print(t_start, t_end)
    # Create one continuous segment from t_start to t_end
    intersected_segments = DataQualityFlag(
        known=[(t_start, t_end)], active=[(t_start, t_end)]
    )

    # Generate segments for each detector and intersect them
    for ifo, calib in zip(ifos, calibration):
        segments = generate_segments(ifo, run, calib, t_start, t_end, params_file)
        intersected_segments = intersected_segments & segments

    if min_dur != None:
        print("Remove segments with duration lower than " + str(min_dur) + " s")
        count = 0
        lost_time = 0
        short_segment_indices = []
        for i, seg in enumerate(intersected_segments.active):
            dur = seg.end - seg.start
            if dur < min_dur:
                short_segment_indices.append(i)
                count = count + 1
                lost_time = lost_time + dur

        intersected_segments.active = [
            i
            for j, i in enumerate(intersected_segments.active)
            if j not in short_segment_indices
        ]

        print(
            str(count)
            + " segment(s) removed accounting for a total time of \
"
            + str(lost_time)
            + " s."
        )
    if output_file == None:
        output_file = "segments/segments-" + "".join(ifos) + ".txt"
    os.makedirs("segments", exist_ok=True)

    livetime = float(intersected_segments.livetime)

    print("\nTotal livetime: " + format(livetime / 86400, ".2f") + " days.")

    intersected_segments.active.write(output_file)
    print("Segments saved in " + output_file + ".")

    return intersected_segments
