#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Nov  8 09:26:52 2019

@author: amacquet
Contains functions to generate html report pages.
"""

import os
import glob

from flask import render_template

import flask
import yaml
import numpy as np

def make_bkg_html(html_dir, dets):
    '''Generates html report pages for background analysis.'''

    print('Generate html pages for bkg (stage2)...')

    os.makedirs(html_dir, exist_ok=True)
    os.popen('cp -r report ' + html_dir)
    os.popen('cp templates/style.css ' + html_dir)

    app = flask.Flask('my app')

    det1 = dets[0:2]
    det2 = dets[2:4]

    # Open info files
    with open('report/dag_infos.yml', 'r') as f:
        dag_infos = yaml.load(f, Loader=yaml.FullLoader)

    with open('postprocessing/vetos.yml', 'r') as f:
        vetos = yaml.load(f, Loader=yaml.FullLoader)

    # Generate report pages for each cut
    vetos_list = {'noCut': 'BKG_noCut.html'}
    make_bkg_cut_html(html_dir, 'noCut')

    for cut in vetos.keys():
        vetos_list[cut] = 'BKG_' + cut + '.html'
        make_bkg_cut_html(html_dir, cut)
    vetos_list['allCut'] = 'BKG_allCut.html'
    make_bkg_cut_html(html_dir, 'allCut')

    # Generate main report page

    # Try to read stage 1 results
    try:
        f = open('report/stage1/' + det1 + '/results_stage1.yml', 'r')
        stage1_infos_det1 = yaml.load(f, Loader=yaml.FullLoader)
    except:
        print('No results found for stage1 ' + det1)
        stage1_infos_det1 = {'No data' : ''}

    try:
        f = open('report/stage1/' + det2 + '/results_stage1.yml', 'r')
        stage1_infos_det2 = yaml.load(f, Loader=yaml.FullLoader)
    except:
        print('No results found for stage1 ' + det2)
        stage1_infos_det2 = {'No data' : ''}


    with open('report/stage2/results_stage2.yml', 'r') as f:
        stage2_infos = yaml.load(f, Loader=yaml.FullLoader)

    parameter_files = {'PREPROC': 'report/stage2/preproc.yml',
                       'BKG': 'report/stage2/bkg.yml'}

    far_plots = glob.glob('report/stage2/FARs/*')
    diagnostic_plots = glob.glob('report/stage2/diagnostic/*.png')
    loudest_triggers = np.load('report/stage2/loudest/loudest_triggers_allCut.npy')
    if os.path.exists('report/stage2/loudest'):
        loudest_plots = glob.glob('report/stage2/loudest/loudest*.png')
    else:
        loudest_plots = None
    # Generate a html page from a template
    with app.app_context():
        rendered = render_template('bkg.html', \
            det1 = det1,
            det2 = det2,
            dag_infos = dag_infos, \
            parameter_files = parameter_files, \
            stage1_infos_det1 = stage1_infos_det1,
            stage1_infos_det2 = stage1_infos_det2,
            stage2_infos = stage2_infos,
            far_plots = far_plots,
            diagnostic_plots = diagnostic_plots,
            stage1_det1 = 'stage1_' + det1 + '.html',
            stage1_det2 = 'stage1_' + det2 + '.html',
            vetos = vetos_list,
            loudest_plots = loudest_plots,
            n_loudest = len(loudest_triggers),
            clusters = loudest_triggers)
        os.makedirs(html_dir, exist_ok=True)
        with open(html_dir + '/bkg.html', 'w') as f:
            f.write(rendered)

    print('html pages generated.')

def make_zerolag_html(html_dir, dets):
    '''Generates html report pages for zero-lag analysis.'''

    print('Generate html pages...\n')

    os.makedirs(html_dir, exist_ok=True)
    os.popen('cp -r report ' + html_dir)
    os.popen('cp templates/style.css ' + html_dir)

    app = flask.Flask('my app')

    det1 = dets[0:2]
    det2 = dets[2:4]

    # Open info files
    with open('report/dag_infos.yml', 'r') as f:
        dag_infos = yaml.load(f, Loader=yaml.FullLoader)

    with open('postprocessing/vetos.yml', 'r') as f:
        vetos = yaml.load(f, Loader=yaml.FullLoader)

    # Generate report pages for each cut
    vetos_list = {'noCut': 'ZL_noCut.html'}
    make_bkg_cut_html(html_dir, 'noCut')

    for cut in vetos.keys():
        vetos_list[cut] = 'ZL_' + cut + '.html'
        make_bkg_cut_html(html_dir, cut)
    vetos_list['allCut'] = 'ZL_allCut.html'
    make_bkg_cut_html(html_dir, 'allCut')

    # Generate main report page

    # Try to read stage 1 results
    try:
        f = open('report/stage1/' + det1 + '/results_stage1.yml', 'r')
        stage1_infos_det1 = yaml.load(f, Loader=yaml.FullLoader)
    except:
        print('No results found for stage1 ' + det1)
        stage1_infos_det1 = {'No data' : ''}

    try:
        f = open('report/stage1/' + det2 + '/results_stage1.yml', 'r')
        stage1_infos_det2 = yaml.load(f, Loader=yaml.FullLoader)
    except:
        print('No results found for stage1 ' + det2)
        stage1_infos_det2 = {'No data' : ''}


    with open('report/zerolag/results_zerolag.yml', 'r') as f:
        stage2_infos = yaml.load(f, Loader=yaml.FullLoader)

    parameter_files = {'PREPROC': 'report/zerolag/params/preproc.yml',
                       'BKG': 'report/zerolag/params/bkg.yml',
                       'Frequency notch' : 'report/zerolag/freqs_H1.txt'}

    far_plots = glob.glob('report/zerolag/FARs/*')
    diagnostic_plots = glob.glob('report/zerolag/diagnostic/*.png')
    loudest_triggers = np.load('report/zerolag/loudest/triggers.npy')

    falsealarm = np.load('report/zerolag/loudest/falsealarm.npy')
    far = falsealarm[:,0]
    fap = falsealarm[:,1]

    if os.path.exists('report/zerolag/loudest'):
        loudest_plots = glob.glob('report/stage2/loudest/loudest*.png')
    else:
        loudest_plots = None
    # Generate a html page from a template
    with app.app_context():
        rendered = render_template('zerolag.html', \
            det1 = det1,
            det2 = det2,
            dag_infos = dag_infos, \
            parameter_files = parameter_files, \
            stage1_infos_det1 = stage1_infos_det1,
            stage1_infos_det2 = stage1_infos_det2,
            stage2_infos = stage2_infos,
            far_plots = far_plots,
            diagnostic_plots = diagnostic_plots,
            stage1_det1 = 'stage1_' + det1 + '.html',
            stage1_det2 = 'stage1_' + det2 + '.html',
            vetos = vetos_list,
            loudest_plots = loudest_plots,
            n_loudest = len(loudest_triggers),
            clusters = loudest_triggers,
            far = far,
            fap = fap)
        os.makedirs(html_dir, exist_ok=True)
        with open(html_dir + '/zerolag.html', 'w') as f:
            f.write(rendered)

    print('html pages generated.')


def make_stage1_html(html_dir, dets):
    '''Generates html report pages for stage 1.'''

    print('Generate html pages for stage 1 (clustering on single-detector ft-maps)...')

    os.makedirs(html_dir, exist_ok=True)
    os.popen('cp -r report ' + html_dir)
    os.popen('cp templates/style.css ' + html_dir)

    app = flask.Flask('my app')

    det1 = dets[0:2]
    det2 = dets[2:4]

    # Open info files
    with open('report/dag_infos.yml', 'r') as f:
        dag_infos = yaml.load(f, Loader=yaml.FullLoader)

    with open('report/stage1/' + det1 + '/results_stage1.yml', 'r') as f:
        stage1_infos_det1 = yaml.load(f, Loader=yaml.FullLoader)

    with open('report/stage1/' + det2 + '/results_stage1.yml', 'r') as f:
        stage1_infos_det2 = yaml.load(f, Loader=yaml.FullLoader)

    parameter_files = {'PREPROC': 'report/stage2/preproc.yml',
                       'BKG': 'report/stage2/bkg.yml'}

    diagnostic_plots_det1 = glob.glob('report/stage1/' + det1+ '/diagnostic/*.png')
    diagnostic_plots_det2 = glob.glob('report/stage1/' + det2+ '/diagnostic/*.png')

    loudest_clusters_det1 = np.load('report/stage1/' + det1 + '/loudest/loudest_clusters.npy')
    loudest_clusters_det2 = np.load('report/stage1/' + det2 + '/loudest/loudest_clusters.npy')

    # Generate html page from template
    with app.app_context():

        rendered = render_template('stage1.html', \
            det = det1,
            dag_infos = dag_infos, \
            parameter_files = parameter_files, \
            stage1_infos = stage1_infos_det1,
            diagnostic_plots = diagnostic_plots_det1,
            n_loudest = len(loudest_clusters_det1),
            clusters = loudest_clusters_det1)

        os.makedirs(html_dir, exist_ok=True)
        with open(html_dir + '/stage1_' + det1 + '.html', 'w') as f:
            f.write(rendered)

    with app.app_context():

        rendered = render_template('stage1.html', \
            det = det2,
            dag_infos = dag_infos, \
            parameter_files = parameter_files, \
            stage1_infos = stage1_infos_det2,
            diagnostic_plots = diagnostic_plots_det2,
            n_loudest = len(loudest_clusters_det2),
            clusters = loudest_clusters_det2)

        os.makedirs(html_dir, exist_ok=True)
        with open(html_dir + '/stage1_' + det2 + '.html', 'w') as f:
            f.write(rendered)

    print('html pages generated.')

def make_inj_html(html_dir, dets):
    '''Generates html report pages for injections analysis.'''

    print('Generate html pages for injection dag...')

    os.makedirs(html_dir, exist_ok=True)
    os.popen('cp -r report ' + html_dir)
    os.popen('cp templates/style.css ' + html_dir)
    app = flask.Flask('my app')

    det1 = dets[0:2]
    det2 = dets[2:4]

    hrss0 = []
    dist0 = []
    energy0 = []
    hrss50 = []
    dist50 = []
    energy50 = []
    waveform_dir = []
    # Open info files
    with open('report/dag_infos.yml', 'r') as f:
        dag_infos = yaml.load(f, Loader=yaml.FullLoader)


    parameter_files = {'INJ': 'report/inj/inj.yml',
                       'VETOS' : 'report/inj/vetos.yml'
                      }

    with open('report/inj/vetos.yml', 'r') as f:
        vetos = yaml.load(f, Loader=yaml.FullLoader)

    cuts = list(vetos.keys())
    cuts.append('allCut')

    for i, cut in enumerate(cuts):
        results = np.genfromtxt('report/inj/results_' + cut + '.txt', dtype=str, encoding='utf-8')
        results = np.atleast_2d(results) # in case there is only one waveform
        waveforms = results[:,0]
        hrss0.append(results[:,1])
        dist0.append(results[:,2])
        energy0.append(results[:,3])
        hrss50.append(results[:,4])
        dist50.append(results[:,5])
        energy50.append(results[:,6])
        waveform_dir.append(np.zeros(len(waveforms), dtype='U50'))

        # Generate specific html page for each waveform
        for j in range(len(waveforms)):
            #print(i,j)
            #print(waveform_dir)
            waveform_dir[i][j]  =  waveforms[j] + '_' + cut + '.html'
            make_waveform_html(html_dir, waveforms[j], cut)

    with app.app_context():

        rendered = render_template('inj.html', \
            dag_infos = dag_infos, \
            parameter_files = parameter_files, \
            n_waveforms = len(waveforms),
            n_cuts = len(cuts),
            cuts = cuts,
            waveforms = waveforms,
            hrss0 = hrss0,
            dist0 = dist0,
            energy0 = energy0,
            hrss50 = hrss50,
            dist50 = dist50,
            energy50 = energy50,
            waveform_dir = waveform_dir)
        os.makedirs(html_dir, exist_ok=True)

        with open(html_dir + '/inj_' + dets + '.html', 'w') as f:
            f.write(rendered)

    print('html pages generated.')

def make_waveform_html(html_dir, waveform, cut):
    '''Generates html report page for a specific waveform.'''

    app = flask.Flask('my app')

    # Open info files
    with open('report/dag_infos.yml', 'r') as f:
        dag_infos = yaml.load(f, Loader=yaml.FullLoader)


    parameter_files = {'INJ': 'report/inj/inj.yml'}

    results = np.genfromtxt('report/inj/results_' + cut + '.txt', dtype=str, encoding='utf-8')
    results = np.atleast_2d(results)
    waveforms = results[:,0]
    hrss0 = results[:,1]
    dist0 = results[:,2]
    energy0 = results[:,3]
    hrss50 = results[:,4]
    dist50 = results[:,5]
    energy50 = results[:,6]
    i = np.where(waveforms==waveform)[0][0]

    efficiency = {'Nominal hrss' : hrss0[i],
                  'Nominal Distance (Mpc)' : dist0[i],
                  'Nominal energy (Msun)' : energy0[i],
                  'hrss @50%' : hrss50[i],
                  'Distance @50% (Mpc)' : dist50[i],
                  'Energy @50%' : energy50[i]}
    diagnostic_plots = glob.glob('report/inj/' + waveform + '/diagnostic/' + cut + '/*')
    efficiency_plots = glob.glob('report/inj/' + waveform + '/efficiencies/' + cut + '/*')
    with app.app_context():

        rendered = render_template('waveform.html', \
            waveform = waveform,
            cut = cut,
            dag_infos = dag_infos, \
            parameter_files = parameter_files, \
            efficiency = efficiency,
            efficiency_plots = efficiency_plots,
            diagnostic_plots = diagnostic_plots)
        os.makedirs(html_dir, exist_ok=True)
        with open(html_dir + '/' + waveform + '_' + cut + '.html', 'w') as f:
            f.write(rendered)

def make_bkg_cut_html(html_dir, cut):

    app = flask.Flask('my app')

    diagnostic_plots = glob.glob('report/stage2/diagnostic/' + cut + '/*')
    far_plot = 'report/stage2/FARs/far_H1L1_' + cut + '.png'

    with app.app_context():

        rendered = render_template('bkg_cut.html', \
            cut = cut,
            far_plot = far_plot,
            diagnostic_plots = diagnostic_plots)
        os.makedirs(html_dir, exist_ok=True)
        with open(html_dir + '/BKG_' + cut  + '.html', 'w') as f:
            f.write(rendered)
