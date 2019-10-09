#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 10 13:57:13 2019

@author: amacquet
"""

import numpy as np


def windows_from_segments2(seg_file, win_file, p, start = np.NINF, stop = np.inf, overlap=0.0, buffer=0.0):

    dt_max = np.max(p['DELTA_T'])
    buffer = dt_max * p['TIME_BUFFER']

    # Read segments file
    try:
        segments = np.loadtxt(seg_file)
    except OSError:
        print('Warning : no segments file found. Will assume continuous data.')
        segments = np.array([[start - buffer, stop + buffer]])

    # Divide segments into windows
    win_starts = []
    win_stops = []
    for seg_start, seg_stop in zip(segments[:,0], segments[:,1]):
        starts, stops = divide_segment(seg_start, seg_stop, p["MAP_DUR"], buffer=buffer, dt_max=dt_max, overlap=overlap)
        win_starts = np.append(win_starts, starts)
        win_stops = np.append(win_stops, stops)

    windows = np.column_stack((win_starts, win_stops))

    # Select windows that overlap [start stop]
    mask = np.where((win_starts >= start) & (win_stops <= stop))
    windows = windows[mask]
    np.savetxt(win_file, windows, fmt = "%10.0f")

    return windows

def windows_from_segments(segments, p, start = np.NINF, stop = np.inf, overlap=0.0, buffer=0.0):

    dt_max = np.max(p['DELTA_T'])
    buffer = dt_max * p['TIME_BUFFER']

    # Read segments file
    if segments == 0:
        print('Warning : no segments file found. Will assume continuous data.')
        segments = np.array([[start - buffer, stop + buffer]])

    # Divide segments into windows
    win_starts = []
    win_stops = []
    for seg_start, seg_stop in zip(segments[:,0], segments[:,1]):
        starts, stops = divide_segment(seg_start, seg_stop, p["MAP_DUR"], buffer=buffer, dt_max=dt_max, overlap=overlap)
        win_starts = np.append(win_starts, starts)
        win_stops = np.append(win_stops, stops)

    windows = np.column_stack((win_starts, win_stops))

    # Select windows that overlap [start stop]
    mask = np.where((win_starts >= start) & (win_stops <= stop))
    windows = windows[mask]

    return windows

def divide_segment(seg_start, seg_stop, map_duration, buffer=0.0, dt_max = 1.0, overlap=0.0):
    """
    Divides a segment [seg_start seg_stop] into windows of duration map_duration. Manages overlap.
    - Buffer
    - %
    """
    start = np.ceil(seg_start / dt_max) * dt_max
    start = start + buffer
    win_start = start
    win_stop = min(start + map_duration, seg_stop)
    starts = []
    stops = []
    if win_stop == seg_stop:
        return starts, stops

    while win_stop  <= seg_stop - map_duration:
        starts = np.append(starts,win_start)
        stops = np.append(stops,win_stop)

        win_start = win_stop - overlap
        win_stop = win_start + map_duration

    return starts, stops


def select_windows(wins, start, stop):
    "Returns indexes off all windows that overlap [start, stop]."""
    i_good_wins = np.where((wins[:,0] <= stop) & (wins[:,1] >= start))

    return i_good_wins


def segments_from_windows(windows):

    seg_starts = []
    seg_stops = []

    seg_starts = np.append(seg_starts, windows[0,0])

    for i in range(len(windows) - 1):
        if windows[i,1] != windows[i+1, 0]:

            seg_stops = np.append(seg_stops, windows[i,1])
            seg_starts = np.append(seg_starts, windows[i + 1, 0])

    seg_stops = np.append(seg_stops, windows[-1,1])

    segments = np.column_stack((seg_starts, seg_stops))

    return segments

def intersect_segments(seg1, seg2):

    seg_starts = []
    seg_stops = []

    start = min(seg1[0,0], seg2[0,0])
    stop = min(seg1[-1,1], seg2[-1,1])
    i1 = 0
    i2 = 0
    t_start = start
    t_stop = start

    while(t_stop < stop):
        print(i1, i2)
        t_start = max(seg1[i1,0], seg2[i2,0])
        t_stop = min(seg1[i1,1], seg2[i2,1])

        if seg1[i1,1] == t_stop:
            i1 = i1 + 1
        if seg2[i2,1] == t_stop:
            i2 = i2 + 1
        if t_start >= t_stop:
            continue
        seg_starts.append(t_start)
        seg_stops.append(t_stop)

    segments = np.column_stack((seg_starts, seg_stops))

    return segments













