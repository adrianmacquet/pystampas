#!/usr/bin/env python
import argparse
import os
import sys

sys.path.append(os.environ['STAMPASDIR'] + '/pystampas/supermap')

try:
    import astropy
except Exception as e:
    filename = '/home/' + os.environ['USER'] + '/.astropy/config/astropy.cfg'
    try:
        os.remove(filename)
        print('Astropy config file is corrupted and has been removed')
    except:
        print('already done')

from pystampas import project
from pystampas import dag, jobs


print('-- PySTAMP --')

def parse_command_line():

    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group()

    # Tools
    group.add_argument("--runtime", nargs=2, metavar=('<Run>', '<W>'), help="get GPS times of the runs (whole run or given week)")
    group.add_argument("--psd", action="store_true", help="generate a psd")

    # Projects
    group.add_argument("--project", nargs=4, metavar=('<Name>','<Run>','<Start>','<Stop>'), help="create a new project folder")


    # Dags
    group.add_argument("--dag_preproc", nargs=1, metavar=('<det>'), help="generates preproc dag")
    group.add_argument("--dag_stage1", nargs=2, metavar=('<det1>', '<det2>'), help="generates stage 1 BKG dag")
    group.add_argument("--dag_stage2", nargs=2, metavar=('<det1>', '<det2>'), help="generates stage 2 BKG dag")
    group.add_argument("--dag_zerolag", nargs=2, metavar=('<det1>', '<det2>'), help="generates stage 2 BKG dag for zero-lag")
    group.add_argument("--dag_inj", nargs=2, metavar=('<det1>', '<det2>'), help="generates INJ dag")
    group.add_argument("--dag_psd", nargs=1, metavar=('<det>'), help="generates psd dag")

    # Jobs
    group.add_argument("--job_preproc", nargs=3, metavar=('<Det>','<wstart>','<wstop>'), \
                       help="preproc job")

    group.add_argument("--job_stage1", nargs=4, metavar=('<det>','<start_win>', '<stop_sin>' , '<jobId>'), \
                       help="stage 1 job")

    group.add_argument("--job_inj", nargs=5, metavar=('<det1>', '<det2>', '<waveform>',\
                                                          '<alpha>','<istart>'), help="injection job")
    group.add_argument("--job_psd", nargs=3, metavar=('<Det>','<wstart>','<wstop>'), \
                       help="psd job")

    group.add_argument("--job_stage2", nargs=7, metavar=('<det1>', '<det2>', '<cl_start>', \
                                                             '<cl_stop>', '<lag_start>', '<lag_stop>', '<id>'), help="stage 2 job")
    group.add_argument("--job_zerolag", nargs=5, metavar=('<det1>', '<det2>', '<cl_start>', \
                                                             '<cl_stop>', '<id>'), help="stage 2 ZL job")
    group.add_argument("--merge_windows", nargs=1, metavar=('<det1>'), help="stage 2 job")


    # Post-processing
    group.add_argument("--extract_triggers", nargs=2, metavar=('search dir','analysis'), \
                       help="Merge triggers, remove doubles and apply vetos")

    group.add_argument("--efficiency_estimation", nargs=2, metavar=('injections dir', 'threshold'),\
                       help="Runs post-processing for INJ dag")

    group.add_argument("--background_estimation", nargs=1, metavar=('search dir'), \
                       help="Merge triggers, remove doubles and apply vetos")


    parser.add_argument("--verbosity", metavar="<level>", type=int, help="verbose level")

    args=parser.parse_args()

    return args


args = parse_command_line()

if args.project:

    print("Creating project : " + args.project[0] + '\n')
    project.new_project(args.project[0],args.project[1],args.project[2],args.project[3])
    print('Project created.')



#-- DAGS --#

if args.dag_preproc:

    dag.dag_preproc(args.dag_preproc[0])

if args.dag_stage1:

    dag.dag_stage1(args.dag_stage1[0], args.dag_stage1[1])


if args.dag_stage2:

    dag.dag_stage2(args.dag_stage2[0], args.dag_stage2[1])

if args.dag_zerolag:

    dag.dag_zerolag(args.dag_zerolag[0], args.dag_zerolag[1])

if args.dag_inj:

    dag.dag_inj(args.dag_inj[0], args.dag_inj[1])


if args.dag_psd:

    dag.dag_psd(args.dag_psd[0])


#-- JOBS --#

if args.job_preproc:

    wstart = int(args.job_preproc[1])
    wstop = int(args.job_preproc[2])
    jobs.job_preproc(args.job_preproc[0],wstart,wstop)

if args.job_stage2:

    wstart1 = int(args.job_stage2[2])
    wstop1 = int(args.job_stage2[3])
    wstart2 = int(args.job_stage2[4])
    wstop2 = int(args.job_stage2[5])
    jobId = int(args.job_stage2[6])
    jobs.job_stage2(args.job_stage2[0], args.job_stage2[1], wstart1, wstop1, wstart2, wstop2, jobId)

if args.job_zerolag:

    wstart1 = int(args.job_zerolag[2])
    wstop1 = int(args.job_zerolag[3])
    jobId = int(args.job_zerolag[4])
    print(wstart1, wstop1, jobId)
    jobs.job_zerolag(args.job_zerolag[0], args.job_zerolag[1], wstart1, wstop1, jobId)

if args.job_stage1:

    start = int(args.job_stage1[1])
    stop = int(args.job_stage1[2])
    ids = int(args.job_stage1[3])
    jobs.job_stage1(args.job_stage1[0], start, stop, ids)

if args.job_inj:
    det1 = args.job_inj[0]
    det2 = args.job_inj[1]
    wvf = args.job_inj[2]
    alpha = float(args.job_inj[3])
    istart = int(args.job_inj[4])
    jobs.job_inj(det1, det2, wvf, alpha, istart)

if args.job_psd:

    wstart = int(args.job_psd[1])
    wstop = int(args.job_psd[2])
    jobs.job_psd(args.job_psd[0],wstart,wstop)


#-- POST-PROCESSING --#

if args.extract_triggers:
    extract_triggers(args.extract_triggers[0], args.extract_triggers[1])

if args.efficiency_estimation:
    thr = float(args.efficiency_estimation[1])
    efficiency_estimation(args.efficiency_estimation[0], thr)

if args.background_estimation:

    background_estimation(args.background_estimation[0])



















