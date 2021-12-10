#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Post-processing vetos definitions.
"""

from gwpy.segments import SegmentList, Segment

def apply_Rveto(triggers, thr):

    # Rveto only works for 2 detectors for now
    
    ratio = triggers['snr1'] / triggers['snr2']
    pass_veto = ((ratio <= thr)&(ratio >= 1 / thr))
    
    surviving_triggers = triggers[pass_veto]
    
    return surviving_triggers

def remove_frequency(triggers, freq):
    
    fmean = 0.5 * (triggers['fmin'] + triggers['fmax'])
    mask = (fmean <= freq - 5)|(fmean >= freq + 5)
    surviving_triggers = triggers[mask]

    return surviving_triggers


def apply_SNRfrac(triggers, thr):
    
    if 'snrfrac3' in triggers.dtype.fields:
        pass_veto = ((triggers['snrfrac1'] <= thr)&(triggers['snrfrac2'] <= thr)\
                     &(triggers['snrfrac3'] <= thr))
    else:
        pass_veto = ((triggers['snrfrac1'] <= thr)&(triggers['snrfrac2'] <= thr))

    surviving_triggers = triggers[pass_veto]

    return surviving_triggers


def apply_DQveto(triggers, ifo, DQ_file):

    bad_segments = SegmentList.read(DQ_file)
    index_bad_triggers = []
    index_good_triggers = []
    for i, tr in enumerate(triggers):
        if ifo == tr['ifo1']:
            start = tr['start1']
        elif ifo == tr['ifo2']:
            start = tr['start2']
        elif ifo == tr['ifo3']:
            start = tr['start3']

        seg = Segment(start, start + tr['duration'])
        
        if bad_segments.intersects_segment(seg):
            index_bad_triggers.append(i)
        else:
            index_good_triggers.append(i)

    surviving_triggers = triggers[index_good_triggers]
    return surviving_triggers

def apply_CutLowFreq(triggers, fmin):
    
    mean_frequency = 0.5 * (triggers['fmin'] + triggers['fmax'])
    pass_veto = mean_frequency > fmin
    surviving_triggers = triggers[pass_veto]
    return surviving_triggers
