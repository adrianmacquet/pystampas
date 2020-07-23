from flask import render_template

import flask
import yaml
app = flask.Flask('my app')

data = yaml.load(open('bkg.yml', 'r'), Loader=yaml.FullLoader)

dag_infos = {'Run' : 'O3', 'DETS' : 'H1L1'}
parameter_files = {'Run' : 'O3', 'DETS' : 'H1L1'}
stage1_infos = {'Run' : 'O3', 'DETS' : 'H1L1'}

if __name__ == "__main__":

    with app.app_context():

        rendered = render_template('bkg.html', \

            dag_infos = dag_infos, \
            parameter_files = parameter_files, \
            stage1_infos = stage1_infos,
            stage2_infos = stage1_infos)

        print(rendered)