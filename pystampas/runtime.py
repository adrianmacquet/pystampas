#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu May  2 09:20:15 2019

@author: mabizoua
"""

import os

import yaml
from gwpy.time import from_gps, tconvert


def previous_monday(dd, gpstime):
    hh = dd.hour
    mm = dd.minute
    ss = dd.second

    nb_of_seconds = hh * 3600 + mm * 60 + ss
    monday = gpstime - nb_of_seconds - dd.weekday() * 86400

    return monday


def runtime(run, week):
    print("Run information for run {0} and week {1}".format(run, week))
    rt_dict = yaml.load(
        open(os.environ["STAMPASDIR"] + "/config/run.yml"), Loader=yaml.FullLoader
    )

    if run in rt_dict:
        select = rt_dict.get(run)
        gps_start = select.get("START")
        gps_stop = select.get("STOP")

        if gps_stop == -1:
            gps_stop = tconvert("now")

        print("----------------------------------")
        print("{} start and stop times".format(run))
        print("----------------------------------")
        print("{}              {}".format(gps_start, gps_stop))
        print("{} UTC {} UTC".format(from_gps(gps_start), from_gps(gps_stop)))

        max_week = int((gps_stop - gps_start) / 86400.0 / 7.0)

        if int(week) > max_week:
            raise Exception(
                "The week index ({}) cannot be larger than the number of weeks ({}) in run {}".format(
                    week, max_week, run
                )
            )

        dd = from_gps(gps_start)
        gps_first_monday = previous_monday(dd, gps_start)

        week_start = gps_first_monday + int(week) * 86400 * 7
        week_stop = gps_first_monday + (int(week) + 1) * 86400 * 7

        week_start = max(week_start, gps_start)
        week_stop = min(week_stop, gps_stop)

        print("----------------------------------")
        print("Start and stop times of week {}".format(week))
        print("----------------------------------")
        print("{}              {}".format(week_start, week_stop))
        print("{} UTC {} UTC".format(from_gps(week_start), from_gps(week_stop)))
