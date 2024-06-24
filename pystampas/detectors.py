#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
This module contains the Detector class with functions to compute antenna 
factors and time delay.
"""

import os

import numpy as np
import yaml


class Detector:
    """
    Represent a GW detector.

    Parameters
    ----------
    name : str
        Name of the detector.
    position : 3x1 array
        Coordinates of the position vector of the detector.
    x_arm : 3x1 array
        Coordinates of the unit vector parallel to the x-arm.
    y_arm : 3x1 array
        Coordinates of the unit vector parallel to the y-arm.
    response : 3x3 array
        Coordinates of the response tensor of the detector.
    params : dict
        Dictionary containing informations about the detector.

    Methods
    -------
    compute_antenna_factor(time, ra, dec)
        Return antenna factors for both polarizations for a given time and sky position.
    compute_delay(time, ra, dec)
        Return delay of arrival between the detector and the center of the Earth for a given time
        and sky position.

    Notes
    -----
    Coordinates of geometric objects are expressed in an Earth-centered, Earth-fixed basis (ECEF).
    """

    def __init__(self, name):
        # Read detector config file
        cfg_file = os.environ.get("STAMPASDIR") + "/config/ifo.yml"
        with open(cfg_file, "r") as fp:
            p = yaml.load(fp, Loader=yaml.FullLoader)
        self.params = p["DETECTORS"][name]
        self.name = name

        # Compute the response tensor of the detector (in Earth co-rotating basis)
        x_arm = arm_position(
            self.params["XARM"]["AZ"],
            self.params["XARM"]["ALT"],
            self.params["POSITION"]["LAT"],
            self.params["POSITION"]["LON"],
        )
        y_arm = arm_position(
            self.params["YARM"]["AZ"],
            self.params["YARM"]["ALT"],
            self.params["POSITION"]["LAT"],
            self.params["POSITION"]["LON"],
        )
        self.x_arm = x_arm
        self.y_arm = y_arm
        self.response = 0.5 * (np.outer(x_arm, x_arm) - np.outer(y_arm, y_arm))

        self.position = position(
            self.params["POSITION"]["LAT"],
            self.params["POSITION"]["LON"],
            self.params["POSITION"]["HEIGHT"],
        )

    def compute_antenna_factor(self, time, ra, dec):
        """Compute the + and x antenna factors for this detector for a given time and sky position.

        Parameters
        ----------
        time : 'float'
            GPS time of arrival at the center of the Earth
        ra : 'float'
            right ascension of the GW source (in hours)
        dec : 'float'
            declination of the GW source (in degrees)

        Returns
        -------
        F_p : 'float'
            P-Polarization antenna factor
        F_x : 'float'
            X-Polarization antenna factor
        """
        psi = np.pi / 12 * (gps_to_sidereal(time) - ra)
        theta = -np.pi / 2 + (np.pi / 180) * dec

        cp = np.cos(psi)
        sp = np.sin(psi)
        ct = np.cos(theta)
        st = np.sin(theta)
        p_p = np.array(
            [
                [
                    (ct**2) * (cp**2) - sp**2,
                    -(1 + ct**2) * cp * sp,
                    ct * cp * st,
                ],
                [0, (ct**2) * (sp**2) - cp**2, -ct * sp * st],
                [0, 0, st**2],
            ],
            dtype=object,
        )
        p_x = np.array(
            [
                [-2 * ct * cp * sp, ct * (sp**2 - cp**2), -st * sp],
                [0, 2 * ct * cp * sp, -st * cp],
                [0, 0, 0],
            ],
            dtype=object,
        )
        p_p[1, 0] = p_p[0, 1]
        p_p[2, 0] = p_p[0, 2]
        p_p[2, 1] = p_p[1, 2]
        p_x[1, 0] = p_x[0, 1]
        p_x[2, 0] = p_x[0, 2]
        p_x[2, 1] = p_x[1, 2]

        F_p = np.sum(self.response * p_p)  # F+ = det.response : e+
        F_x = np.sum(p_x * self.response)

        return F_p, F_x

    def compute_delay(self, time, ra, dec):
        """Compute the delay of arrival of a GW between the detector and the center of the Earth.

        Parameters
        ----------
        time : float or 1d array
            GPS time of arrival at the center of the Earth
        ra : float
            right ascension of the GW source (in hours)
        dec : float
            declination of the GW source (in degrees)

        Returns
        -------
        Delay : float
            Time delay (in seconds)
        """

        psi = np.pi / 12 * (gps_to_sidereal(time) - ra)
        theta = -np.pi / 2 + (np.pi / 180) * dec
        Omega1 = -np.cos(psi) * np.sin(theta)
        Omega2 = np.sin(psi) * np.sin(theta)
        Omega3 = np.cos(theta)

        det = position(
            self.params["POSITION"]["LAT"],
            self.params["POSITION"]["LON"],
            self.params["POSITION"]["HEIGHT"],
        )
        Omega = np.array([Omega1, Omega2, Omega3], dtype=object)

        delay = np.dot(Omega, det) / 299792458

        return delay


def arm_position(az, alt, lat, lon):
    """Compute the coordinates of the unit vector associated to an arm in the Earth-fixed basis.

    Parameters
    ----------
    az : float
        azimuth of the arm [rad]
    alt : float
        relative elevation of the arm
    lat : float
        latitude of the detector [rad]
    lon :float
        longitude of the detector [rad]

    Returns
    -------
    u : numpy array
        Coordinates of the unit vector in the Earth-fixed basis
    """
    # Compute the coordinates of the arm in the (East, North, Up) basis of the detector
    loc = np.array([np.cos(alt) * np.sin(az), np.cos(alt) * np.cos(az), np.sin(alt)])

    # Transformation matrix from (E,N,U) to cylindrical basis ()
    R1 = np.array(
        [[0, -np.sin(lat), np.cos(lat)], [1, 0, 0], [0, np.cos(lat), np.sin(lat)]]
    )
    # Transformation matrix from cylindrical basis to cartesian, Earth-fixed basis
    R2 = np.array(
        [[np.cos(lon), -np.sin(lon), 0], [np.sin(lon), np.cos(lon), 0], [0, 0, 1]]
    )

    # Apply transformation
    R = np.dot(R2, R1)
    u = np.dot(R, loc)

    return u


def position(lat, lon, z):
    """Compute the position vector of a detector in the Earth-fixed basis.

    Parameters
    ----------
    lat : float
        latitude of the detector (in radians)
    lon : float
        longitude of the detector (in radians)
    z : float
        altitude of the detector (in meters)
    Returns
    -------
    pos : numpy array
        Coordinates of the position vector in the Earth-fixed basis
    """
    # Semimajor and Semiminor axis of the Earth
    a = 6.378137e6
    b = 6.356752314e6

    R = np.sqrt((a**2) * np.cos(lat) ** 2 + (b**2) * np.sin(lat) ** 2)
    R1 = (a**2 / R + z) * np.cos(lat)
    R2 = (b**2 / R + z) * np.sin(lat)
    pos = np.array([R1 * np.cos(lon), R1 * np.sin(lon), R2])

    return pos


def gps_to_sidereal(gps):
    """Convert GPS time into sideral time.

    Parameters
    ----------
    gps : 'float'
        gps time to convert

    Returns
    -------
    sT : 'float'
        sidereal time (in hours)
    """

    wearth = 2.0 * np.pi * (1.0 / 365.2425 + 1.0) / 86400.0
    w = wearth * 12 / np.pi  # Earth rotation speed in hours/s
    gps2000 = 630720013.0  # GPS time for 01/01/2000 00:00:00 UTC
    sT0 = (
        6.0 + 39.0 / 60.0 + 51.251406103947375 / 3600
    )  # Sideral time at gps2000 (hours)

    sT = np.mod(w * (gps - gps2000) + sT0, 24)

    return sT


def compute_omega_from_sky_pos(time, ra, dec):
    psi = np.pi / 12 * (gps_to_sidereal(time) - ra)
    theta = -np.pi / 2 + (np.pi / 180) * dec
    Omega1 = -np.cos(psi) * np.sin(theta)
    Omega2 = np.sin(psi) * np.sin(theta)
    Omega3 = np.cos(theta)

    Omega = np.array([Omega1, Omega2, Omega3])

    return Omega


## ANNEX - MATLAB CODE

# function g = calF(det1, det2, GPSTimes, source, params)
# % function g = calF(det1, det2, GPSTimes, source, params)
# % E. Thrane - moved from ccSpecReadout_stamp
# %   calculates the antenna factors, e.g., F1p = F(det1, plus polarization)
# % det1, det2: detector structs.
# % GPSTimes: row vector of mid-segment GPS times.
# % source: Nx2 matrix containing right ascension and declination for all N
# %   sky locations to look at.
# % g: struct containing antenna factors F

# % make sure that ra and dec are in range
# if any(source(:,1)<0 | source(:,1)>24)
#   error('ra out of range');
# end
# %
# if any(source(:,2)<-90 | source(:,2)>90)
#   error('dec out of range');
# end

# % calculate sidereal time
# time = GPStoGreenwichMeanSiderealTime(GPSTimes);
# disp(time)
# % replicate time, ra, and dec so we can calculate the filter
# % for multiple combinations of GPS times and sky directions.
# time = repmat(time,size(source,1),1);
# ras = repmat(source(:,1),1,size(time,2));
# decs = repmat(source(:,2),1,size(time,2));

# % convert hours into radians: 24 hrs / 2pi rad
# w = pi/12;
# N = length(GPSTimes);

# % calculate ingredients needed for antenna factors
# psi = w*(time-ras);
# theta = -pi/2+pi/180*decs;
# ctheta = cos(theta);
# stheta = sin(theta);
# cpsi = cos(psi);
# spsi = sin(psi);
# Omega1 = -cpsi .* stheta;
# Omega2 = spsi .* stheta;
# Omega3 = ctheta;
# pp11 = (ctheta.^2) .* (cpsi.^2) - (spsi.^2);
# pp12 = -(ctheta.^2+1) .* cpsi .* spsi;
# pp13 = ctheta .* cpsi .* stheta;
# pp22 = (ctheta.^2) .* (spsi.^2) - (cpsi.^2);
# pp23 = -ctheta .* spsi .* stheta;
# pp33 = stheta.^2;
# px11 = -2*ctheta .* cpsi .* spsi;
# px12 = ctheta .* ((spsi.^2)-(cpsi.^2));
# px13 = -stheta .* spsi;
# px22 = 2*ctheta .* cpsi .* spsi;
# px23 = -stheta .* cpsi;
# %px33 = 0;

# % calculate vector for the separation between sites.
# s = det2.r - det1.r;

# % distance between sites
# distance = norm(s);

# % time delay between detectors
# g.tau=(Omega1*s(1)+Omega2*s(2)+Omega3*s(3))/params.c;

# % define antenna factors
# g.F1p = det1.d(1,1)*pp11+2*det1.d(1,2)*pp12 + 2*det1.d(1,3)*pp13+ ...
#       det1.d(2,2)*pp22+2*det1.d(2,3)*pp23+det1.d(3,3)*pp33;
# g.F2p = det2.d(1,1)*pp11+2*det2.d(1,2)*pp12 + 2*det2.d(1,3)*pp13+ ...
#       det2.d(2,2)*pp22+2*det2.d(2,3)*pp23+det2.d(3,3)*pp33;
# g.F1x = det1.d(1,1)*px11+2*det1.d(1,2)*px12 + 2*det1.d(1,3)*px13+ ...
#       det1.d(2,2)*px22+2*det1.d(2,3)*px23;%+det1.d(3,3)*px33;
# g.F2x = det2.d(1,1)*px11+2*det2.d(1,2)*px12 + 2*det2.d(1,3)*px13+ ...
#       det2.d(2,2)*px22+2*det2.d(2,3)*px23;%+det2.d(3,3)*px33;


# return;
