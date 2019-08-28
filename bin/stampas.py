#!/usr/bin/env python

######!/home/amacquet/PyStampas/pystampas/env/bin/python3

import argparse
from pystampas import project
from pystampas import dag, jobs
#from pystampas import runtime
#from pystampas import utils
from pystampas import tuning
print('NEW STAMPAS')

def parse_command_line():

    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group()

    # Tools
    group.add_argument("--runtime", nargs=2, metavar=('<Run>', '<W>'), help="get GPS times of the runs (whole run or given week)")
    group.add_argument("--psd", action="store_true", help="generate a psd")
    group.add_argument("--preproc", nargs=3, metavar=('<Start>','<Stop>','<Det>'), help="preprocess single ifo windows from parameters")

    # Projects
    group.add_argument("--project", nargs=5, metavar=('<Name>','<Run>','<Start>','<Stop>','<Calibration>'), help="create a new project folder")
    group.add_argument("--project_debug", nargs=3, metavar=('<Name>','<Run>','<Calibration>'), help="Create a new project for debugging purpose ")


    # Dags
    group.add_argument("--dag_preproc", nargs=1, metavar=('<det>'), help="generates preproc dag")
    group.add_argument("--dag_stage1", action = 'store_true', help="clustering dag")
    group.add_argument("--dag_bkg", nargs=2, metavar=('<det1>', '<det2>'), help="generates BKG dag")
    group.add_argument("--dag_inj", nargs=2, metavar=('<det1>', '<det2>'), help="generates INJ dag")
    group.add_argument("--tuning_dag",action ='store_true', help='creates tuning dag')


    # Jobs
    group.add_argument("--dag_preproc_job", nargs=3, metavar=('<Det>','<wstart>','<wstop>'), help="preproc job")
    group.add_argument("--dag_stage1_job", nargs=3, metavar=('<Det>','<wstart>','<wstop>'), help="stage1 job")
    group.add_argument("--dag_bkg_job", nargs=4, metavar=('<lag>','<wstart>','<wstop>'), help="background job")
    group.add_argument("--dag_inj_job", nargs=5, metavar=('<det1>', '<det2>', '<waveform>','<alpha>','<istart>'), help="injection job")
    group.add_argument("--dag_tuning_job", nargs=2, metavar=('<thr>','<radius>'), help="tuning job")

    parser.add_argument("--verbosity", metavar="<level>", type=int, help="verbose level")

    args=parser.parse_args()

    return args


args = parse_command_line()

if args.project:

    print("Creating project : " + args.project[0] + '\n')
    project.new_project(args.project[0],args.project[1],args.project[2],args.project[3],args.project[4])
    print('Project created.')

if args.project_debug:

    print("Creating debugging folder : " + args.project_debug[0] + '\n')
    project.new_debug_project(args.project[0],args.project[1],args.project[2])
    print('Project created.')



#-- DAGS --#

if args.dag_preproc:

    print("Creating preproc dag... \n" )
    dag.dag_preproc(args.dag_preproc[0])
    print('Preproc dag created.')


if args.dag_bkg:

    print("Creating BKG dag... \n" )
    dag.dag_bkg(args.dag_bkg[0], args.dag_bkg[1])
    print('BKG dag created.')

if args.dag_inj:

    print("Creating INJ dag... \n" )
    dag.dag_inj(args.dag_inj[0], args.dag_inj[1])
    print('INJ dag created.')

if args.tuning_dag:

    print("Creating tuning dag... \n" )
    tuning.tuning_dag()
    print('Tuning dag created.')

#-- JOBS --#

if args.dag_preproc_job:

    wstart = int(args.dag_preproc_job[1])
    wstop = int(args.dag_preproc_job[2])
    jobs.dag_preproc_job(args.dag_preproc_job[0],wstart,wstop)

if args.dag_stage1_job:

    wstart = int(args.dag_stage1_job[1])
    wstop = int(args.dag_stage1_job[2])
    jobs.dag_stage1_job(args.dag_stage1_job[0],wstart,wstop)

if args.dag_bkg_job:

    wstart = int(args.dag_bkg_job[2])
    wstop = int(args.dag_bkg_job[3])
    jobs.dag_bkg_job(args.dag_bkg_job[0], args.dag_bkg_job[1], wstart,wstop)

if args.dag_inj_job:
    det1 = args.dag_inj_job[0]
    det2 = args.dag_inj_job[1]
    wvf = args.dag_inj_job[2]
    alpha = float(args.dag_inj_job[3])
    istart = int(args.dag_inj_job[4])
    jobs.dag_inj_job(det1, det2, wvf, alpha, istart)

if args.dag_tuning_job:

    thr = float(args.dag_tuning_job[0])
    r = int(args.dag_tuning_job[1])
    tuning.tuning_job(thr, r)


#-- TOOLS --#

#if args.runtime:
#
#    runtime.runtime(args.runtime[0], args.runtime[1])
#
#if args.preproc:
#    start = float(args.preproc[0])
#    stop = float(args.preproc[1])
#    utils.preproc_debug(start, stop, args.preproc[2])
