#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Functions that manage windows and segments algebra.
"""

import numpy as np
from gwpy.segments import Segment, SegmentList
from loguru import logger


def generate_windows_from_segments(
    segments, win_dur, start=np.NINF, stop=np.inf, overlap=0.0, buffer=0.0, exclude=None
):
    """Generate a list of windows from a list of segments.

    Windows have duration 'win_dur' and may overlap. A buffer can be set at the beginning and at
    the end of each segment.

    Parameters
    ----------
    segments : [float]
        2d array containing segment GPS times.
    win_dur : float
        Windows duration [s].
    start : float, optional
        Start GPS time of the analysis.
    stop: float, optional
        End GPS time of the analysis.
    overlap : float, optional
        Overlap between two consecutive windows [s].
    buffer : float, optional
        Time to discard at the beginning and at the end of each segment [s]
    exclude : [float]
        2d array containing GPS times of segments to exclude (e.g to exclude
        on-source window from background estimation for targeted searches.)

    Returns
    -------
    windows : [float]
        2d array containing windows GPS times.
    """

    # Divide each segment into windows of duration 'win_dur'
    win_starts = []
    win_stops = []
    i = 0

    logger.debug("Buffer: " + str(buffer) + "s")
    # if len(segments) == 1:
    #     buffer = 0

    segments_gwpy = [
        Segment(t_i, t_e) for (t_i, t_e) in zip(segments[:, 0], segments[:, 1])
    ]
    segment_list = SegmentList(segments_gwpy)
    segment_list.coalesce()

    # Exclude segments from the analysis if requested
    if exclude is not None:
        exclude = np.array(exclude, ndmin=2)
        exclude_gwpy = [
            Segment(t_i, t_e) for (t_i, t_e) in zip(exclude[:, 0], exclude[:, 1])
        ]
        exclude_list = SegmentList(exclude_gwpy)

        segment_list = segment_list - exclude_list

        logger.debug("The following segments have been excluded from the analysis: ")
        logger.debug(exclude_list)

    for segment in segment_list:
        seg_start = segment[0]
        seg_stop = segment[1]

        # Restrict segment duration to the times of the analysis
        seg_start = max(seg_start, start - buffer)
        seg_stop = min(seg_stop, stop + buffer)

        # print(format((100 * i / n), '.1f') + '%', end='\r')
        i = i + 1
        if seg_stop - seg_start < win_dur + 2 * buffer:
            continue
        starts, stops = divide_segment(
            seg_start, seg_stop, win_dur, buffer=buffer, overlap=overlap
        )
        win_starts = np.append(win_starts, starts)
        win_stops = np.append(win_stops, stops)

    windows = np.column_stack((win_starts, win_stops))

    # Select windows that overlap the analysis
    overlap = np.where((win_starts >= start) & (win_stops <= stop))
    windows = windows[overlap]

    duration = windows[:, 1] - windows[:, 0]

    if np.any(duration != win_dur):
        logger.warning("Some windows do not have the correct duration.")

    return windows


def divide_segment(seg_start, seg_stop, map_duration, buffer=0.0, overlap=0.0):
    """Divide a segment of time into windows."""

    start = seg_start + buffer
    win_start = start
    win_stop = min(start + map_duration, seg_stop - buffer)
    starts = []
    stops = []

    while win_stop <= seg_stop:
        starts = np.append(starts, win_start)
        stops = np.append(stops, win_stop)

        win_start = win_stop - overlap
        win_stop = win_start + map_duration

    # Manage last window (which may overlap by any value with the penultimate one)
    if stops[-1] < seg_stop - buffer:
        if seg_stop - buffer - map_duration >= start:
            stops = np.append(stops, seg_stop - buffer)
            starts = np.append(starts, seg_stop - buffer - map_duration)

    return starts, stops


def select_windows(windows, start, stop):
    """Get indices of windows that overlap a given time segment.

    Parameters
    ----------
    windows : [float]
        2d array containing windows GPS times.
    start : float
        GPS time start of the segment.
    stop : float
        GPS time end of the segment.

    Returns
    -------
    i_good_wins : [int]
        1d array containing indices of overlapping windows.
    """
    i_good_wins = np.where((windows[:, 0] <= stop) & (windows[:, 1] >= start))

    return i_good_wins


def intersect_segments(seg1, seg2):
    """Compute the intersection of two segment lists."""

    seg_starts = []
    seg_stops = []

    start = min(seg1[0, 0], seg2[0, 0])
    stop = min(seg1[-1, 1], seg2[-1, 1])
    i1 = 0
    i2 = 0
    t_start = start
    t_stop = start

    while t_stop < stop:
        # print(i1, i2)
        t_start = max(seg1[i1, 0], seg2[i2, 0])
        t_stop = min(seg1[i1, 1], seg2[i2, 1])

        if seg1[i1, 1] == t_stop:
            i1 = i1 + 1
        if seg2[i2, 1] == t_stop:
            i2 = i2 + 1
        if t_start >= t_stop:
            continue
        seg_starts.append(t_start)
        seg_stops.append(t_stop)

    segments = np.column_stack((seg_starts, seg_stops))

    return segments


def compute_total_time(windows):
    """Compute total time of analysis given overlap."""

    total_time = 0

    t_start = windows[0, 0]
    for i in range(len(windows) - 1):
        if windows[i + 1, 0] > windows[i, 1]:
            t_stop = windows[i, 1]
            total_time = total_time + t_stop - t_start
            t_start = windows[i + 1, 0]
        if i == len(windows) - 2:
            t_stop = windows[i + 1, 1]
            total_time = total_time + t_stop - t_start

    return total_time


def generate_segments_from_windows(windows):
    t_starts = []
    t_ends = []
    win_starts = windows[:, 0]
    win_ends = windows[:, 1]
    t_starts.append(windows[0, 0])

    for i in range(len(windows) - 1):
        if (
            win_ends[i] >= win_starts[i + 1]
        ):  # Consecutive or overlapping windows: same segment
            continue
        if win_ends[i] < win_starts[i + 1]:  # Non-consecutive windows: new segment
            t_ends.append(win_ends[i])
            t_starts.append(win_starts[i + 1])
    t_ends.append(windows[-1, 1])
    segments = np.column_stack((t_starts, t_ends))
    return segments


def compute_analyzed_time(segments):
    t_obs = 0
    for i in range(len(segments)):
        t_seg = segments[i, 1] - segments[i, 0]
        t_obs += t_seg
    return t_obs
