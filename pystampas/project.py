#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Apr 19 14:11:11 2019

@author: amacquet
"""

import sys, os, yaml, datetime, pathlib

def new_project(folder, run, start, stop):
    """Create a repository for a new project.
    Parameters
    ----------
    folder : str
        name of the repository
    run : str
        observation run
    start : float, optional
        analysis start time
    stop : float
        analysis end time
    """

    # Create project directory
    try:
        os.mkdir(folder)
    except OSError:
        print('folder ({}) already exists.'.format(folder))
        sys.exit(1)

    # Read config file
    cfg = yaml.load(open(os.environ["STAMPASDIR"] + '/config/config.yml'), Loader=yaml.FullLoader)

    # Set up project directory
    try:
        os.chdir(folder)
    except OSError:
        print("Can't move to folder.")
        sys.exit(1)

    # Create subdirectories
    for d in cfg['DIRECTORIES'].values() :
        os.mkdir(d)
    os.mkdir('dag/logs')
    print('Subdirectories created.')

    # Copy LVC runs information file
#    f = cfg.get('RUN_FILE')
#    src = os.environ["STAMPASDIR"] + '/config/' + f
#    dest = cfg['DIRECTORIES']['LOG_DIR'] + '/' + f
#    os.popen('cp ' + src + ' ' + dest)
#
#    print('Run information file copied.')

    # Copy default parameters files
    for f in cfg['PARAMS_FILES'].values() :
        src = os.environ["STAMPASDIR"] + '/params/' + f
        dest = cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + f
        os.popen('cp ' + src + ' ' + dest)

    print('Parameters files copied.')

    # Copy frequency notch and veto files
    for f in cfg['FREQUENCY_NOTCH'].values() :
        src = os.environ["STAMPASDIR"] + '/params/' + f
        dest = cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + f
        os.popen('cp ' + src + ' ' + dest)

    print('Frequency notch files copied.')

    for f in cfg['FREQUENCY_VETOS'].values() :
        src = os.environ["STAMPASDIR"] + '/params/' + f
        dest = cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + f
        os.popen('cp ' + src + ' ' + dest)

    print('Frequency veto files copied.')


    # Copy dag .sub files
    for f in cfg['SUB_FILES'].values() :
        src = os.environ["STAMPASDIR"] + '/params/' + f
        dest = cfg['DIRECTORIES']['DAG_DIR'] + '/' + f
        os.popen('cp ' + src + ' ' + dest)

    print('Condor sub files copied.')

    # Copy post-processing scripts
    src = os.environ["STAMPASDIR"] + '/postprocessing'
    dest = '.'
    os.popen('cp -r ' + src + ' ' + dest)

    src = os.environ["STAMPASDIR"] + '/postprocessing/templates'
    dest = '.'
    os.popen('cp -r ' + src + ' ' + dest)


    # Create ANALYSIS file
    with open('analysis.yml','w') as f :
        f.write("# Analysis config file\n")
        f.write("# syntax : yaml\n\n")
        f.write("PROJECT_NAME : {}\n".format(folder))

        f.write("RUN : {}\n".format(run))
        f.write("START : {}\n".format(start))
        f.write("STOP : {}\n".format(stop))

    print ('ANALYSIS file created.')


    # Create META file
    with open('meta.yml', 'w') as f :
        f.write("# Meta data file\n")
        f.write("# syntax : yaml\n")
        f.write("# file automaticaly generated. Do not modify !\n")
        f.write("USER : {}\n".format(os.environ["USER"]))
        f.write("CWD : {}\n".format(os.getcwd()))
        f.write("HOSTNAME : {}\n".format(os.environ.get("HOSTNAME", default='local')))
        f.write("DATE : {}\n".format(datetime.datetime.now()))
        f.write("PIPELINE VERSION : {}\m".format(get_git_revision(os.environ['STAMPASDIR'])))

    print ('META file created.\n')

    print ("Please check all created files and customize the segment file if need be (cat definer file)")



def get_git_revision(base_path):
    git_dir = pathlib.Path(base_path) / '.git'
    with (git_dir / 'HEAD').open('r') as head:
        ref = head.readline().split(' ')[-1].strip()

    with (git_dir / ref).open('r') as git_hash:
        return git_hash.readline().strip()


