#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
generate alpha factors
"""

import sys

import numpy as np


def isPower(x, y):
    # test conditions
    if x == 1:
        return y == 1

    # Repeatedly compute
    pow = 1
    while pow < y:
        pow = pow * x

    # return
    return pow == y


if len(sys.argv) != 5:
    print("arg 1: hrss nominal")
    print("arg 2: hrss @ 50%")
    print("arg 3: alphas nb")
    print("arg 4: hrss range (power of 10)")
    exit(1)

hrss0 = float(sys.argv[1])
hrss50p = float(sys.argv[2])
nb = int(sys.argv[3])
width = int(sys.argv[4])

if isPower(10, width) == False:
    print("Oops!  width should be a power of 10.  Try again...")
    exit(1)

# alpha = (hrss / hrss0)**2
hrss_min = hrss50p / np.sqrt(width)
hrss_max = hrss50p * np.sqrt(width)
print("hrss min:", hrss_min, "hrss_max:", hrss_max)

alpha_min = (hrss_min / hrss0) ** 2
alpha_max = (hrss_max / hrss0) ** 2

alpha = np.logspace(np.log10(alpha_min), np.log10(alpha_max), nb)
print(alpha)
print(nb, " factors written in file: test")

fmt = ""
for i in range(nb):
    if i == 0:
        fmt = fmt + " %2.1e"
    else:
        fmt = fmt + ", %2.1e"

np.savetxt("test", np.flip(alpha.reshape(1, alpha.shape[0])), fmt=fmt)
