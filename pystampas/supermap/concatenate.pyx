#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Nov 18 15:32:03 2019

@author: amacquet
"""

import time

import numpy as np

cpdef complex[:,::1] merge_ftmaps(complex[:,::1] ftmap1, complex[:,::1] ftmap2):

    t0 = time.time()

    cdef int nt1, nt2, nf1, nf2
    nt1 = ftmap1.shape[0]
    nt2 = ftmap2.shape[0]
    nf1 = ftmap1.shape[1]
    nf2 = ftmap2.shape[1]
    cdef int i, j, i1, i2, j1, j2

    cdef int nt = max(nt1, nt2)
    cdef int nf = max(nf1, nf2)

    cdef double rt1, rt2, rf1, rf2

    cdef double[:,::1] map1, map2
    map1 = np.abs(ftmap1)
    map2 = np.abs(ftmap2)
    rt1 = nt / nt1
    rt2 = nt / nt2
    rf1 = nf / nf1
    rf2 = nf / nf2


    cdef complex[:,::1] merged_ftmap = np.zeros((nt, nf), dtype=complex)

    t1 = time.time()
    print('overhead :')
    print(t1-t0)

    t2 = time.time()

    for i in range(nt):
        i1 = int(i/ rt1)
        i2 = int(i/ rt2)
        for j in range(nf):
            j1 = int(j / rf1)
            j2 = int(j / rf2)
            if map1[i1,j1] >= map2[i2,j2]:
                merged_ftmap[i,j] = ftmap1[i1,j1]
            else:
                merged_ftmap[i,j] = ftmap2[i2,j2]
    t3 = time.time()
    print(t3-t2)
    return merged_ftmap








