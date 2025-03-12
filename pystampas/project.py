#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Functions used to create and manage projects.
"""

import datetime
import glob
import os
import pathlib
import sys

from loguru import logger


def new_project(folder, osg_deploy=False):
    """
    Create a directory for a new project. Several subdirectories and default
    configuration files are copied, which can be customized by the user.

    Parameters
    ----------
    folder : str
        name of the repository
    osg_deploy : bool, optional
        Specifies whether to include Condor OSG related files for PyStampas deployment on OSG.
        Default is False.
    """

    # Create project directory
    try:
        os.mkdir(folder)
    except OSError:
        logger.error("folder ({}) already exists.".format(folder))
        sys.exit(1)

    try:
        os.chdir(folder)
    except OSError:
        logger.error("Can't move to folder.")
        sys.exit(1)

    try:
        os.mkdir("DQflags")
    except OSError:
        logger.error("folder ({}) already exists.".format(folder))
        sys.exit(1)

    logger.info("Create project directory")

    logger.info("Create project directory")

    logger.debug("Copy parameter files")
    src = os.environ["STAMPASDIR"] + "/params"
    os.popen("cp -r " + src + " ./")

    if osg_deploy:
        # Copy dag .sub files for OSG
        logger.debug("Copy Condor OSG related files")
        src = os.environ["STAMPASDIR"] + "/dag-osg"
        os.popen("cp -r " + src + " ./dag")
    else:
        # Copy dag .sub files
        logger.debug("Copy Condor related files")
        src = os.environ["STAMPASDIR"] + "/dag"
        os.popen("cp -r " + src + " ./")

    # Copy post-processing and scripts
    logger.debug("Copy post-processing scripts")
    src = os.environ["STAMPASDIR"] + "/postprocessing"
    dest = "."
    os.popen("cp -r " + src + " " + dest)

    scripts = glob.glob("postprocessing/*.py")
    for script in scripts:
        print(script)
        os.popen("chmod +x " + script)

    logger.debug("Copy HTML templates")
    src = os.environ["STAMPASDIR"] + "/postprocessing/templates"
    dest = "."
    os.popen("cp -r " + src + " " + dest)

    logger.debug("Copy standalone scripts")
    src = os.environ["STAMPASDIR"] + "/scripts"
    dest = "."
    os.popen("cp -r " + src + " " + dest)

    logger.debug("Copy run informations")
    src = os.environ["STAMPASDIR"] + "/runs"
    dest = "."
    os.popen("cp -r " + src + " " + dest)

    logger.debug("Copy PSD files")
    src = os.environ["STAMPASDIR"] + "/psd"
    dest = "."
    os.popen("cp -r " + src + " " + dest)

    logger.debug("Copy XGBoost scripts")
    src = os.environ["STAMPASDIR"] + "/XGBoost"
    dest = "."
    os.popen("cp -r " + src + " " + dest)

    # Create ANALYSIS file
    # with open('analysis.yml','w') as f :
    #    f.write("# Analysis config file\n")
    #    f.write("# syntax : yaml\n\n")
    #    f.write("PROJECT_NAME : {}\n".format(folder))

    #    f.write("RUN : {}\n".format(run))
    #    f.write("START : {}\n".format(start))
    #    f.write("STOP : {}\n".format(stop))
    #    f.write('HTML_DIR : /home/' + os.environ['USER'] + '/public_html/PySTAMPAS/' + folder)

    # Create symbolic link to log directory
    log_dir = "/scratch/" + os.environ["USER"] + "/" + folder + "/logs"
    try:
        os.makedirs(log_dir, exist_ok=True)
        os.popen("ln -s " + log_dir + " logs")
    except (PermissionError, FileNotFoundError, OSError) as err:
        print(err)
        logger.warning(
            "No scratch directory found. Logs will be writeen in the main directory instead."
        )
        os.makedirs("logs", exist_ok=True)
    os.makedirs("segments", exist_ok=True)
    # print ('ANALYSIS file created.')

    # Create META file
    with open("meta.yml", "w") as f:
        f.write("# Meta data file\n")
        f.write("# syntax : yaml\n")
        f.write("# file automaticaly generated. Do not modify !\n")
        f.write("USER : {}\n".format(os.environ["USER"]))
        f.write("CWD : {}\n".format(os.getcwd()))
        f.write("HOSTNAME : {}\n".format(os.environ.get("HOSTNAME", default="local")))
        f.write("DATE : {}\n".format(datetime.datetime.now()))
        f.write(
            "PIPELINE VERSION : {}\m".format(get_git_revision(os.environ["STAMPASDIR"]))
        )

    logger.info("META file created.\n")

    logger.success(
        "Please check all created files. Remember to change the accounting group in Condor \
sub files depending on the type of analysis you plan to run."
    )


def get_git_revision(base_path):
    git_dir = pathlib.Path(base_path) / ".git"
    with (git_dir / "HEAD").open("r") as head:
        ref = head.readline().split(" ")[-1].strip()

    with (git_dir / ref).open("r") as git_hash:
        return git_hash.readline().strip()
