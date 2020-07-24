import os
import glob

from flask import render_template

import flask
import yaml


def make_bkg_html(html_dir, dets):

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


    with open('report/stage2/results_stage2.yml', 'r') as f:
        stage2_infos = yaml.load(f, Loader=yaml.FullLoader)

    parameter_files = {'PREPROC': 'report/stage2/preproc.yml',
                       'BKG': 'report/stage2/bkg.yml'}

    far_plots = glob.glob('report/stage2/FARs/*')
    diagnostic_plots = glob.glob('report/stage2/diagnostic/*')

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
            stage1_det2 = 'stage1_' + det2 + '.html')
        os.makedirs(html_dir, exist_ok=True)
        with open(html_dir + '/bkg.html', 'w') as f:
            f.write(rendered)
        print('html done')

def make_stage1_html(html_dir, dets):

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

    diagnostic_plots_det1 = glob.glob('report/stage1/' + det1+ '/diagnostic/*')
    diagnostic_plots_det2 = glob.glob('report/stage1/' + det2+ '/diagnostic/*')

    with app.app_context():

        rendered = render_template('stage1.html', \
            det = det1,
            dag_infos = dag_infos, \
            parameter_files = parameter_files, \
            stage1_infos = stage1_infos_det1,
            diagnostic_plots = diagnostic_plots_det1)
        os.makedirs(html_dir, exist_ok=True)
        with open(html_dir + '/stage1_' + det1 + '.html', 'w') as f:
            f.write(rendered)

    with app.app_context():

        rendered = render_template('stage1.html', \
            det = det1,
            dag_infos = dag_infos, \
            parameter_files = parameter_files, \
            stage1_infos = stage1_infos_det2,
            diagnostic_plots = diagnostic_plots_det2)
        os.makedirs(html_dir, exist_ok=True)
        with open(html_dir + '/stage1_' + det2 + '.html', 'w') as f:
            f.write(rendered)

def make_inj_html(html_dir, dets):

    os.makedirs(html_dir, exist_ok=True)
    os.popen('cp -r report ' + html_dir)
    os.popen('cp templates/style.css ' + html_dir)
    app = flask.Flask('my app')

    det1 = dets[0:2]
    det2 = dets[2:4]

    # Open info files
    with open('report/dag_infos.yml', 'r') as f:
        dag_infos = yaml.load(f, Loader=yaml.FullLoader)

    with open('report/inj/results_injection.yml', 'r') as f:
        stage1_infos_det1 = yaml.load(f, Loader=yaml.FullLoader)

    with open('report/stage1/' + det2 + '/results_stage1.yml', 'r') as f:
        stage1_infos_det2 = yaml.load(f, Loader=yaml.FullLoader)


    parameter_files = {'PREPROC': 'report/stage2/preproc.yml',
                       'BKG': 'report/stage2/bkg.yml'}

    diagnostic_plots_det1 = glob.glob('report/stage1/' + det1+ '/diagnostic/*')
    diagnostic_plots_det2 = glob.glob('report/stage1/' + det2+ '/diagnostic/*')

    with app.app_context():

        rendered = render_template('stage1.html', \
            det = det1,
            dag_infos = dag_infos, \
            parameter_files = parameter_files, \
            stage1_infos = stage1_infos_det1,
            diagnostic_plots = diagnostic_plots_det1)
        os.makedirs(html_dir, exist_ok=True)
        with open(html_dir + '/stage1_' + det1 + '.html', 'w') as f:
            f.write(rendered)

    with app.app_context():

        rendered = render_template('stage1.html', \
            det = det1,
            dag_infos = dag_infos, \
            parameter_files = parameter_files, \
            stage1_infos = stage1_infos_det2,
            diagnostic_plots = diagnostic_plots_det2)
        os.makedirs(html_dir, exist_ok=True)
        with open(html_dir + '/stage1_' + det2 + '.html', 'w') as f:
            f.write(rendered)


