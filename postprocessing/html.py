import os

from flask import render_template

import flask
import yaml


def make_bkg_html():
    app = flask.Flask('my app')

    # Open info files
    with open('report/dag_infos.yml', 'r') as f:
        dag_infos = yaml.load(f, Loader=yaml.FullLoader)

    with open('report/stage1/results_stage1.yml', 'r') as f:
        stage1_infos = yaml.load(f, Loader=yaml.FullLoader)


    with open('report/stage2/results_stage2.yml', 'r') as f:
        stage2_infos = yaml.load(f, Loader=yaml.FullLoader)

    parameter_files = {'PREPROC': 'report/stage2/preproc.yml',
                       'BKG': 'report/stage2/bkg.yml'}

    far_plots = os.listdir('report/stage2/FARs')

    with app.app_context():

        rendered = render_template('bkg.html', \

            dag_infos = dag_infos, \
            parameter_files = parameter_files, \
            stage1_infos = stage1_infos,
            stage2_infos = stage2_infos,
            far_plots = far_plots)

        print(rendered)