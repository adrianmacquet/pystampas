#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Apr 19 14:11:11 2019

@author: amacquet
"""

import sys, os, yaml, datetime

def new_project(folder, run, start, stop, calib, det1, det2):

    # Create analysis directory
    try:
        os.mkdir(folder)
    except OSError:
        print('folder ({}) already exists.'.format(folder))
        sys.exit(1)

    # Read config files
    gcfg_dict = yaml.load(open(os.environ["STAMPASDIR"] + '/config/config.yml'),Loader=yaml.FullLoader)

    # Check that the parameters are coherent

    # Set up analysis directory
    try:
        os.chdir(folder)
    except OSError:
        print("Can't move to folder.")
        exit(1)

    # Create subdirectories
    for d in gcfg_dict['DIRECTORIES'].values() :
        os.mkdir(d)
    os.mkdir('dag/logs')
    print('Subdirectories created.')
    #Copy the executable

    src = os.environ["STAMPASDIR"] + '/bin/stampas.py'
    os.popen('cp ' + src + ' ./')

    # Copy LVC runs information file
    f=gcfg_dict.get('RUN_FILE')
    src = os.environ["STAMPASDIR"] + '/config/' + f
    dest = gcfg_dict['DIRECTORIES']['PARAMS_DIR'] + '/' + f
    os.popen('cp ' + src + ' ' + dest)

    print('Run information file copied.')

    # Copy default params files
    for f in gcfg_dict['PARAMS_FILES'].values() :
        src = os.environ["STAMPASDIR"] + '/params/' + f
        dest = gcfg_dict['DIRECTORIES']['PARAMS_DIR'] + '/' + f
        os.popen('cp ' + src + ' ' + dest)

    print('Parameters files copied.')

    # Copy frequency notch files
    for f in gcfg_dict['FREQUENCY_NOTCH'].values() :
        src = os.environ["STAMPASDIR"] + '/params/' + f
        dest = gcfg_dict['DIRECTORIES']['PARAMS_DIR'] + '/' + f
        os.popen('cp ' + src + ' ' + dest)

    print('Frequency notch files copied.')

    # Copy dag .sub files
    for f in gcfg_dict['SUB_FILES'].values() :
        src = os.environ["STAMPASDIR"] + '/params/' + f
        dest = gcfg_dict['DIRECTORIES']['DAG_DIR'] + '/' + f
        os.popen('cp ' + src + ' ' + dest)

    print('Condor sub files copied.')



    # Create ANALYSIS file
    with open(gcfg_dict.get('ANALYSIS_FILE'),'w') as f :
        f.write("# Analysis config file\n")
        f.write("# syntax : yaml\n\n")
        f.write("RUN : {}\n".format(run))
        f.write("START : {}\n".format(start))
        f.write("STOP : {}\n".format(stop))
        f.write("CALIBRATION : {}\n".format(calib))
        f.write("DET : [" + det1 + " , " + det2 + "]\n")
        f.write("SEGMENTS_FILE : " + gcfg_dict["DIRECTORIES"]["SEGMENTS_DIR"] + "/segments-" + det1 + det2 + ".txt\n")


    print ('ANALYSIS file created.')


    # Create META file
    with open(gcfg_dict.get('META_FILE'), 'w') as f :
        f.write("# Meta data file\n")
        f.write("# syntax : yaml\n")
        f.write("# file automaticaly generated. Do not modify !\n")
        f.write("USER : {}\n".format(os.environ["USER"]))
        f.write("CWD : {}\n".format(os.getcwd()))
        #f.write("HOSTNAME : {}\n".format(os.environ["HOSTNAME"]))
        f.write("DATE : {}\n".format(datetime.datetime.now()))

    print ('META file created.\n')

    print ("Please check all created files and customize the segment file if need be (cat definer file)")


# preproc projects differ from other types of project because it takes only one detector

def new_preproc_project(folder, run, start, stop, calib, det):

    # Create analysis directory
    try:
        os.mkdir(folder)
    except OSError:
        print('folder ({}) already exists.'.format(folder))
        sys.exit(1)

    # Read config files
    gcfg_dict = yaml.load(open(os.environ["STAMPASDIR"] + '/config/config.yml'),Loader=yaml.FullLoader)

    # Check that the parameters are coherent

    # Set up analysis directory
    try:
        os.chdir(folder)
    except OSError:
        print("Can't move to folder.")
        exit(1)

    # Create subdirectories
    for d in gcfg_dict['DIRECTORIES'].values() :
        os.mkdir(d)

    print('Subdirectories created.')
    #Copy the executable

    src = os.environ["STAMPASDIR"] + '/bin/stampas.py'
    os.popen('cp ' + src + ' ./')

    # Copy default params files
    for f in gcfg_dict['PARAMS_FILES'].values() :
        src = os.environ["STAMPASDIR"] + '/params/' + f
        dest = gcfg_dict['DIRECTORIES']['PARAMS_DIR'] + '/' + f
        os.popen('cp ' + src + ' ' + dest)

    print('Parameters files copied.')

    # Copy frequency notch files
    for f in gcfg_dict['FREQUENCY_NOTCH'].values() :
        src = os.environ["STAMPASDIR"] + '/params/' + f
        dest = gcfg_dict['DIRECTORIES']['PARAMS_DIR'] + '/' + f
        os.popen('cp ' + src + ' ' + dest)

    print('Frequency notch files copied.')

    # Copy dag .sub files
    for f in gcfg_dict['SUB_FILES'].values() :
        src = os.environ["STAMPASDIR"] + '/params/' + f
        dest = gcfg_dict['DIRECTORIES']['DAG_DIR'] + '/' + f
        os.popen('cp ' + src + ' ' + dest)

    print('Condor sub files copied.')


    # Create ANALYSIS file
    with open(gcfg_dict.get('ANALYSIS_FILE'),'w') as f :
        f.write("# Analysis config file\n")
        f.write("# syntax : yaml\n\n")
        f.write("RUN : {}\n".format(run))
        f.write("START : {}\n".format(start))
        f.write("STOP : {}\n".format(stop))
        f.write("CALIBRATION : {}\n".format(calib))
        f.write("DET : " + det + "\n")


    print ('ANALYSIS file created.')


    # Create META file
    with open(gcfg_dict.get('META_FILE'), 'w') as f :
        f.write("# Meta data file\n")
        f.write("# syntax : yaml\n")
        f.write("# file automaticaly generated. Do not modify !\n")
        f.write("USER : {}\n".format(os.environ["USER"]))
        f.write("CWD : {}\n".format(os.getcwd()))
        #f.write("HOSTNAME : {}\n".format(os.environ["HOSTNAME"]))
        f.write("DATE : {}\n".format(datetime.datetime.now()))

    print ('META file created.\n')

    print ("Please check all created files and customize the segment file if need be (cat definer file)")

def new_debug_project(folder, run, calib):

    # Create analysis directory
    try:
        os.mkdir(folder)
    except OSError:
        print('folder ({}) already exists.'.format(folder))
        sys.exit(1)

    try:
        os.chdir(folder)
    except OSError:
        print("Can't move to folder.")
        exit(1)




    # Create ANALYSIS file
    with open('analysis.yml','w') as f :
        f.write("# Analysis config file\n")
        f.write("# syntax : yaml\n\n")
        f.write("RUN : {}\n".format(run))
        f.write("CALIBRATION : {}\n".format(calib))


    print ('META file created.\n')



