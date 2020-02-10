#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat Aug 31 14:49:15 2019

@author: amacquet
"""
import os
import yaml

def generate_inj_html(report_folder):

    fname = report_folder + '/analysis.yml'
    with open(fname, 'r') as f:
        analysis = yaml.load(f, Loader=yaml.FullLoader)
    fname = report_folder + '/meta.yml'
    with open(fname, 'r') as f:
        meta = yaml.load(f, Loader=yaml.FullLoader)

    params_file = report_folder + '/inj.yml'

    header = '''<!DOCTYPE html>
    <html>
        <head>
            <meta charset="utf-8" />
            <title>STAMPAS report</title>
        </head>

        <body>
            <h1> STAMPAS report page </h1>

                <h2> DAG informations </h2>

                    <ul>
                '''
    str1 = '<li><strong>Project name :</strong></li>'
    str2 = '<li><strong>Run : </strong>' + analysis['RUN'] +'</li>'
    str3 = '<li><strong>Calibration :</strong>' + analysis['CALIBRATION'] + '</li>'
    str4 = '<li><strong>GPS Start :</strong>' + str(analysis['START']) + '</li>'
    str5 = '<li><strong>GPS Stop :</strong>' + str(analysis['STOP']) + '</li>'
    str6 = '<li><strong>Type :</strong> INJ </li>'
    str7 = '<li><strong>Detector pair : </strong>H1 L1</li>'
    str8 = '<li><strong><a href="' + params_file + '">Parameters file</a></strong></li>'
    #<li><strong>Frequency notchs :</strong></li>
    str10= '<li><strong>Git tag : </strong>' + meta['PIPELINE VERSION'] + '</li>'
    #<li><strong><a href="https://openclassrooms.com">Pipeline diagnostic plots</a> :</strong></li>

    header = header + str1 + str2 + str3 + str4 + str5 + str6 + str7 + str8 + str10 + '</ul>'

    result_links = '<h2> Results </h2>  <ul>'
#    waveforms = os.listdir(results_folder + '/inj')

#    for wvf in waveforms:
#        fname = generate_waveform_html(wvf)
#        text = '<li><strong><a href="' + fname + '">'+ wvf + '</a></strong></li>'
#        result_links = result_links + text
#
    result_links = result_links + '</ul>  </body> </html>'

    big_string = header + result_links

    with open('/home/amacquet/test.html', 'w') as f:
        f.write(big_string)

def generate_waveform_html(wvf):
    print(4)
    return 0


def generate_html_bkg(report_dir):

    # Open params files
    fname = report_dir + '/analysis.yml'
    with open(fname, 'r') as f:
        analysis = yaml.load(f, Loader=yaml.FullLoader)
    fname = report_dir + '/meta.yml'
    with open(fname, 'r') as f:
        meta = yaml.load(f, Loader=yaml.FullLoader)

    fname = report_dir + '/triggers_infos.yml'
    with open(fname, 'r') as f:
        triggers = yaml.load(f, Loader=yaml.FullLoader)

    params_file = report_dir + '/bkg.yml'

    # Header and dag informations
    header = '''<!DOCTYPE html>
    <html>
        <head>
            <meta charset="utf-8" />
            <link rel="stylesheet" href="style.css" />
            <title>STAMPAS report</title>
        </head>

        <body>
            <h1> STAMPAS report page </h1>

                <h2> DAG informations </h2>

                    <ul>
                '''
    str1 = '<li><strong>Project name : </strong>' + analysis['PROJECT_NAME'] + '</li>'
    str2 = '<li><strong>Run : </strong>' + analysis['RUN'] +'</li>'
    str4 = '<li><strong>GPS Start : </strong>' + str(analysis['START']) + '</li>'
    str5 = '<li><strong>GPS Stop : </strong>' + str(analysis['STOP']) + '</li>'
    str6 = '<li><strong>Type : </strong> BKG </li>'
    str7 = '<li><strong>Detector pair : </strong>H1 L1</li>'
    str8 = '<li><strong><a href="' + params_file + '">Parameters file</a></strong></li>'
    #<li><strong>Frequency notchs :</strong></li>
    str10= '<li><strong>Git tag : </strong>' + meta['PIPELINE VERSION'] + '</li>'
    #<li><strong><a href="https://openclassrooms.com">Pipeline diagnostic plots</a> :</strong></li>

    header = header + str1 + str2  + str4 + str5 + str6 + str7 + str8 + str10 + '</ul>'

    # Results

    results = '<h2> Results </h2>  <ul>'
    str1 = '<li><strong>Physical lifetime : </strong>' + format(triggers['PHYSICAL_LIFETIME'] / 86400, '.2f' ) + 'day(s) </li>'
    str2 = '<li><strong>Total lifetime : </strong>' + format(triggers['TOTAL_LIFETIME'] / 86400, '.2f' ) + 'day(s) </li>'
    str4 = '<li><strong>Loudest noise trigger statistic : </strong>' + format(triggers['LOUDEST'], '.2f') + '</li>'
    str5 = '<li><strong>False alarm rate : </strong>' + format(triggers['FAR'], '.2e') + ' /s </li>'

    results = results + str1 + str2 + str4 + str5 + '</ul>'

    # FAR plots

    far = '<h2> FAR Curves </h2>'

    fig1 = '<figure> <img src="far_H1L1_plambda.png" alt="FAR curve p_lambda"> </figure>'
    fig2 = '<figure> <img src="far_H1L1_snr.png" alt="FAR curve snr"> </figure>'

    far = far + fig1 + fig2


    # Create html
    webpage = header + results + far + '</body> </html>'

    with open(report_dir + '/index.html', 'w') as f:
        f.write(webpage)










