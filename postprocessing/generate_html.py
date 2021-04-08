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


# Structure of html directory :
# Project/
    # /H1L1
    # /V1H1...
        # bkg.html
        # inj.html
        # zerolag.html
        # style.css
        # BKG/ + vetos.html
        # INJ/ + waveforms.html
        # ZEROLAG/ + vetos.html
        # report/ + all plots and data

def set_html_dir(html_dir, ifos):
    """Set-up html directory."""
    
    print('Set-up html directory...')
    os.makedirs(html_dir + '/' + ifos, exist_ok=True)
    os.popen('cp templates/style.css ' + html_dir + '/' + ifos)
    os.popen('cp -r report ' + html_dir + '/' + ifos)


def make_bkg_html(html_dir, ifos):
    """Generate html report pages for background analysis."""

    # Initiate html directory
    set_html_dir(html_dir, ifos)
    os.makedirs(html_dir + '/' + ifos + '/BKG', exist_ok=True)

    # Initiate Flask instance to generate html page from a template
    app = flask.Flask('my app')

    ifo1 = ifos[0:2]
    ifo2 = ifos[2:4]

    # Load dag informations file
    with open('report/dag_infos.yml', 'r') as f:
        dag_infos = yaml.load(f, Loader=yaml.FullLoader)

    # Generate a specific report page for each veto (in html_dir/ifos/BKG)
    with open('postprocessing/vetos.yml', 'r') as f:
        vetos = yaml.load(f, Loader=yaml.FullLoader)

    vetos_list = {'noCut': 'BKG/noCut.html'}
    os.makedirs(html_dir + '/' + ifos + '/BKG', exist_ok=True)
    make_bkg_cut_html(html_dir + '/' + ifos + '/BKG', 'noCut', ifos)

    for cut in vetos.keys():
        vetos_list[cut] = 'BKG/' + cut + '.html'
        make_bkg_cut_html(html_dir + '/' + ifos + '/BKG', cut, ifos)
    vetos_list['allCut'] = 'BKG/allCut.html'
    make_bkg_cut_html(html_dir + '/' + ifos + '/BKG', 'allCut', ifos)

    # Read stage 1 results
    try:
        f = open('report/stage1/' + ifo1 + '/results_stage1.yml', 'r')
        stage1_infos_det1 = yaml.load(f, Loader=yaml.FullLoader)
    except:
        print('No results found for stage1 ' + ifo1)
        stage1_infos_det1 = {'No data' : ''}

    try:
        f = open('report/stage1/' + ifo2 + '/results_stage1.yml', 'r')
        stage1_infos_det2 = yaml.load(f, Loader=yaml.FullLoader)
    except:
        print('No results found for stage1 ' + ifo2)
        stage1_infos_det2 = {'No data' : ''}

    # Read stage 2 results 
    with open('report/stage2/results_stage2.yml', 'r') as f:
        stage2_infos = yaml.load(f, Loader=yaml.FullLoader)

    far_plots = glob.glob('report/stage2/FARs/*')
    diagnostic_plots = glob.glob('report/stage2/diagnostic/allCut/*.png')
    loudest_triggers = np.load('report/stage2/loudest/loudest_triggers_allCut.npy')
    falsealarm = np.load('report/stage2/loudest/falsealarm.npy')
    far = falsealarm[:,0]
    fap = falsealarm[:,1]

    # Generate html page from template
    with app.app_context():
        rendered = render_template('bkg.html', \
            det1 = ifo1,
            det2 = ifo2,
            dag_infos = dag_infos, \
            stage1_infos_det1 = stage1_infos_det1,
            stage1_infos_det2 = stage1_infos_det2,
            stage2_infos = stage2_infos,
            far_plots = far_plots,
            diagnostic_plots = diagnostic_plots,
            stage1_det1 = 'stage1_' + ifo1 + '.html',
            stage1_det2 = 'stage1_' + ifo2 + '.html',
            vetos = vetos_list,
            n_loudest = len(loudest_triggers),
            clusters = loudest_triggers,
            far = far,
            fap = fap)
                                   
        os.makedirs(html_dir, exist_ok=True)
        with open(html_dir + '/' + ifos + '/bkg.html', 'w') as f:
            f.write(rendered)

    print('html pages generated.')



def make_zerolag_html(html_dir, ifos):
    '''Generates html report pages for zero-lag analysis.'''

    print('Generate html pages...\n')
    set_html_dir(html_dir, ifos)
    os.makedirs(html_dir + '/' + ifos + '/ZL', exist_ok=True)

    app = flask.Flask('my app')

    ifo1 = ifos[0:2]
    ifo2 = ifos[2:4]

    # Open info files
    with open('report/dag_infos.yml', 'r') as f:
        dag_infos = yaml.load(f, Loader=yaml.FullLoader)

    with open('postprocessing/vetos.yml', 'r') as f:
        vetos = yaml.load(f, Loader=yaml.FullLoader)

    # Generate report pages for each cut
    vetos_list = {'noCut': 'ZL/noCut.html'}
    make_bkg_cut_html(html_dir + '/' + ifos + '/ZL', 'noCut', ifos)

    for cut in vetos.keys():
        vetos_list[cut] = 'ZL/' + cut + '.html'
        make_bkg_cut_html(html_dir + '/' + ifos + '/ZL', cut, ifos)
    vetos_list['allCut'] = 'ZL/allCut.html'
    make_bkg_cut_html(html_dir + '/' + ifos + '/ZL', 'allCut', ifos)

    # Generate main report page

    # Try to read stage 1 results
    try:
        f = open('report/stage1/' + ifo1 + '/results_stage1.yml', 'r')
        stage1_infos_det1 = yaml.load(f, Loader=yaml.FullLoader)
    except:
        print('No results found for stage1 ' + ifo1)
        stage1_infos_det1 = {'No data' : ''}

    try:
        f = open('report/stage1/' + ifo2 + '/results_stage1.yml', 'r')
        stage1_infos_det2 = yaml.load(f, Loader=yaml.FullLoader)
    except:
        print('No results found for stage1 ' + ifo2)
        stage1_infos_det2 = {'No data' : ''}

    with open('report/zerolag/results_zerolag.yml', 'r') as f:
        stage2_infos = yaml.load(f, Loader=yaml.FullLoader)

    parameter_files = {'PREPROC': 'report/zerolag/params/preproc.yml',
                       'BKG': 'report/zerolag/params/bkg.yml'
                       }

    far_plot = 'report/zerolag/FARs/far_allCut_zl.png'
    diagnostic_plots = glob.glob('report/zerolag/diagnostic/allCut/*.png')
    try:
        loudest_triggers = np.load('report/zerolag/loudest/triggers.npy')
        n_loudest_triggers = len(loudest_triggers)
    except OSError:
        loudest_triggers = None
        n_loudest_triggers = 0
    try:
        falsealarm = np.load('report/zerolag/loudest/falsealarm.npy')
        far = falsealarm[:,0]
        fap = falsealarm[:,1]
    except OSError:
        far = None
        fap = None
    # Generate a html page from a template
    with app.app_context():
        rendered = render_template('zerolag.html', \
            det1 = ifo1,
            det2 = ifo2,
            dag_infos = dag_infos, \
            parameter_files = parameter_files, \
            stage1_infos_det1 = stage1_infos_det1,
            stage1_infos_det2 = stage1_infos_det2,
            stage2_infos = stage2_infos,
            far_plot = far_plot,
            diagnostic_plots = diagnostic_plots,
            stage1_det1 = 'stage1_' + ifo1 + '.html',
            stage1_det2 = 'stage1_' + ifo2 + '.html',
            vetos = vetos_list,
            n_loudest = n_loudest_triggers,
            clusters = loudest_triggers,
            far = far,
            fap = fap)
        os.makedirs(html_dir, exist_ok=True)
        with open(html_dir + '/' + ifos + '/zerolag.html', 'w') as f:
            f.write(rendered)

    print('html pages generated.')

##-- STAGE 1 --##

def make_stage1_html(html_dir, ifos):
    """Generate html report pages for background analysis."""

    ifo1 = ifos[0:2]
    ifo2 = ifos[2:4]

    # Initiate html directory
    set_html_dir(html_dir, ifos)
    os.makedirs(html_dir + '/' + ifos + '/STAGE1/' + ifo1, exist_ok=True)
    os.makedirs(html_dir + '/' + ifos + '/STAGE1/' + ifo2, exist_ok=True)

    # Initiate Flask instance to generate html page from a template
    app = flask.Flask('my app')

    # Load dag informations file
    with open('report/dag_infos.yml', 'r') as f:
        dag_infos = yaml.load(f, Loader=yaml.FullLoader)

    # Generate a specific report page for each veto (in html_dir/ifos/BKG)
    with open('postprocessing/vetos_stage1.yml', 'r') as f:
        vetos = yaml.load(f, Loader=yaml.FullLoader)

    for ifo in [ifo1, ifo2]:
        vetos_list = {'noCut': 'STAGE1/' + ifo + '/' + ifo + '_noCut.html'}
        os.makedirs(html_dir + '/' + ifos + '/STAGE1/' + ifo, exist_ok=True)
        make_stage1_cut_html(html_dir + '/' + ifos + '/STAGE1/' + ifo, 'noCut', ifo)
    
        for cut in vetos.keys():
            vetos_list[cut] = 'STAGE1/' + ifo + '/' + ifo + '_' + cut + '.html'
            make_stage1_cut_html(html_dir + '/' + ifos + '/STAGE1/' + ifo, cut, ifo)
        vetos_list['allCut'] = 'STAGE1/' + ifo + '/' + ifo + '_allCut.html'
        make_stage1_cut_html(html_dir + '/' + ifos + '/STAGE1/' + ifo , 'allCut', ifo)

        # Read stage 1 results 
        with open('report/stage1/' + ifo + '/results_stage1_' + ifo + '.yml', 'r') as f:
            stage1_infos = yaml.load(f, Loader=yaml.FullLoader)
    
        diagnostic_plots = glob.glob('report/stage1/' + ifo + '/diagnostic/allCut/*.png')
        loudest_clusters = np.load('report/stage1/' + ifo + '/loudest/loudest_clusters_allCut.npy')
    
        # Generate html page from template
        with app.app_context():
            rendered = render_template('stage1.html', \
                det = ifo,
                dag_infos = dag_infos, \
                stage1_infos = stage1_infos,
                diagnostic_plots = diagnostic_plots,
                vetos = vetos_list,
                n_loudest = len(loudest_clusters),
                clusters = loudest_clusters)
                                       
            os.makedirs(html_dir, exist_ok=True)
            with open(html_dir + '/' + ifos + '/stage1_' + ifo + '.html', 'w') as f:
                f.write(rendered)

    print('html pages generated.')


#def make_stage1_html(html_dir, ifos):
#    '''Generates html report pages for stage 1.'''
#
#    print('Generate html pages for stage 1...')
#    set_html_dir(html_dir, ifos)
#    
#
#    app = flask.Flask('my app')
#
#    ifo1 = ifos[0:2]
#    ifo2 = ifos[2:4]
#
#    # Open info files
#    with open('report/dag_infos.yml', 'r') as f:
#        dag_infos = yaml.load(f, Loader=yaml.FullLoader)
#
#    with open('report/stage1/' + ifo1 + '/results_stage1.yml', 'r') as f:
#        stage1_infos_det1 = yaml.load(f, Loader=yaml.FullLoader)
#
#    with open('report/stage1/' + ifo2 + '/results_stage1.yml', 'r') as f:
#        stage1_infos_det2 = yaml.load(f, Loader=yaml.FullLoader)
#
#    parameter_files = {'PREPROC': 'report/stage2/preproc.yml',
#                       'BKG': 'report/stage2/bkg.yml'}
#
#    diagnostic_plots_det1 = glob.glob('report/stage1/' + ifo1 + '/diagnostic/*.png')
#    diagnostic_plots_det2 = glob.glob('report/stage1/' + ifo2 + '/diagnostic/*.png')
#
#    loudest_clusters_det1 = np.load('report/stage1/' + ifo1 + '/loudest/loudest_clusters.npy')
#    loudest_clusters_det2 = np.load('report/stage1/' + ifo2 + '/loudest/loudest_clusters.npy')
#
#    # Generate html page from template
#    with app.app_context():
#
#        rendered = render_template('stage1.html', \
#            det = ifo1,
#            dag_infos = dag_infos, \
#            parameter_files = parameter_files, \
#            stage1_infos = stage1_infos_det1,
#            diagnostic_plots = diagnostic_plots_det1,
#            n_loudest = len(loudest_clusters_det1),
#            clusters = loudest_clusters_det1)
#
#        os.makedirs(html_dir, exist_ok=True)
#        with open(html_dir + '/' + ifos + '/stage1_' + ifo1 + '.html', 'w') as f:
#            f.write(rendered)
#
#    with app.app_context():
#
#        rendered = render_template('stage1.html', \
#            det = ifo2,
#            dag_infos = dag_infos, \
#            parameter_files = parameter_files, \
#            stage1_infos = stage1_infos_det2,
#            diagnostic_plots = diagnostic_plots_det2,
#            n_loudest = len(loudest_clusters_det2),
#            clusters = loudest_clusters_det2)
#
#        os.makedirs(html_dir, exist_ok=True)
#        with open(html_dir + '/' + ifos + '/stage1_' + ifo2 + '.html', 'w') as f:
#            f.write(rendered)
#
#    print('html pages generated.')

def make_inj_html(html_dir, ifos):
    '''Generates html report pages for injections analysis.'''

    print('Generate html pages for injection dag...')
    set_html_dir(html_dir, ifos)
    os.makedirs(html_dir + '/' + ifos + '/INJ', exist_ok=True)
    
    app = flask.Flask('my app')

    hrss0 = []
    dist0 = []
    energy0 = []
    hrss50 = []
    dist50 = []
    energy50 = []
    waveform_dir = []
    mean_freqs = []
    durations = []
    # Open info files
    with open('report/dag_infos.yml', 'r') as f:
        dag_infos = yaml.load(f, Loader=yaml.FullLoader)


    parameter_files = {'INJ': 'report/inj/inj.yml',
                       'VETOS' : 'report/inj/vetos.yml'
                      }

    with open('report/inj/vetos.yml', 'r') as f:
        vetos = yaml.load(f, Loader=yaml.FullLoader)

    with open('report/inj/threshold.txt', 'r') as f:
        thr = f.read()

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
        mean_freqs.append(results[:,7])
        durations.append(results[:,8])
        waveform_dir.append(np.zeros(len(waveforms), dtype='U50'))
        
        # Generate specific html page for each waveform
        for j in range(len(waveforms)):
            #print(i,j)
            #print(waveform_dir)
            waveform_dir[i][j]  =  'INJ/' + waveforms[j] + '_' + cut + '.html'
            make_waveform_html(html_dir + '/' + ifos + '/INJ', waveforms[j], cut)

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
            energy50_ergs = [e50.astype(float) * 1.7871e54 for e50 in energy50],
            waveform_dir = waveform_dir,
            thr = thr,
            mf = mean_freqs,
            dur = durations)
        os.makedirs(html_dir, exist_ok=True)

        with open(html_dir + '/' + ifos + '/inj.html', 'w') as f:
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
    diagnostic_plots = ['../' + path for path in diagnostic_plots]
    efficiency_plots = ['../' + path for path in efficiency_plots]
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

def make_bkg_cut_html(html_dir, cut, ifos):

    app = flask.Flask('my app')

    diagnostic_plots = glob.glob('report/stage2/diagnostic/' + cut + '/*.png')
    far_plot = '../report/stage2/FARs/far_' + ifos + '_' + cut + '.png'
    diagnostic_plots = ['../' + path for path in diagnostic_plots]
    with app.app_context():

        rendered = render_template('bkg_cut.html', \
            cut = cut,
            far_plot = far_plot,
            diagnostic_plots = diagnostic_plots)
        os.makedirs(html_dir, exist_ok=True)
        with open(html_dir + '/' + cut  + '.html', 'w') as f:
            f.write(rendered)

def make_stage1_cut_html(html_dir, cut, ifo):

    app = flask.Flask('my app')

    diagnostic_plots = glob.glob('report/stage1/' + ifo + '/diagnostic/' + cut + '/*.png')
    diagnostic_plots = ['../../' + path for path in diagnostic_plots]
    with app.app_context():

        rendered = render_template('stage1_cut.html', \
            ifo = ifo,
            cut = cut,
            diagnostic_plots = diagnostic_plots)
        os.makedirs(html_dir, exist_ok=True)
        with open(html_dir + '/' + ifo + '_' + cut  + '.html', 'w') as f:
            f.write(rendered)
