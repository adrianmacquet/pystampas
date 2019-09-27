#!/usr/bin/env python

######!/home/amacquet/PyStampas/pystampas/env/bin/python3

import argparse
from pystampas import project
from pystampas import dag, jobs
from pystampas import postproc
print('NEW STAMPAS')

def parse_command_line():

    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group()

    # Tools
    group.add_argument("--runtime", nargs=2, metavar=('<Run>', '<W>'), help="get GPS times of the runs (whole run or given week)")
    group.add_argument("--psd", action="store_true", help="generate a psd")

    # Projects
    group.add_argument("--project", nargs=5, metavar=('<Name>','<Run>','<Start>','<Stop>','<Calibration>'), help="create a new project folder")


    # Dags
    group.add_argument("--dag_preproc", nargs=1, metavar=('<det>'), help="generates preproc dag")
    group.add_argument("--dag_stage1", nargs=2, metavar=('<det1>', '<det2>'), help="generates stage 1 BKG dag")
    group.add_argument("--dag_stage2", nargs=2, metavar=('<det1>', '<det2>'), help="generates stage 2 BKG dag")
    group.add_argument("--dag_bkg", nargs=2, metavar=('<det1>', '<det2>'), help="generates BKG dag")
    group.add_argument("--dag_inj", nargs=2, metavar=('<det1>', '<det2>'), help="generates INJ dag")
    group.add_argument("--dag_stage2_2", nargs=2, metavar=('<det1>', '<det2>'), help="generates stage 2 BKG dag")


    # Jobs
    group.add_argument("--dag_preproc_job", nargs=3, metavar=('<Det>','<wstart>','<wstop>'), help="preproc job")
    group.add_argument("--job_stage1", nargs=4, metavar=('<det>','<start_win>', '<stop_sin>' , '<jobId>'), \
                       help="stage 1 job")

    group.add_argument("--job_stage2_2", nargs=4, metavar=('<det1>', '<det2>', '<win1>', \
                                                         '<win2>'), help="stage 2 job")
    group.add_argument("--dag_bkg_job", nargs=4, metavar=('<lag>','<wstart>','<wstop>'),\
                       help="background job")

    group.add_argument("--dag_inj_job", nargs=5, metavar=('<det1>', '<det2>', '<waveform>',\
                                                          '<alpha>','<istart>'), help="injection job")

    group.add_argument("--job_stage2", nargs=7, metavar=('<det1>', '<det2>', '<s1>', '<e1>', '<s2>', '<e2>', '<id>'), help="stage 2 job")
    group.add_argument("--merge_windows", nargs=1, metavar=('<det1>'), help="stage 2 job")


    # Post-processing
    group.add_argument("--extract_triggers", nargs=2, metavar=('search dir','analysis'), \
                       help="Merge triggers, remove doubles and apply vetos")

    group.add_argument("--post_process_inj", nargs=1, metavar=('search dir'), \
                       help="Runs post-processing for INJ dag")

    group.add_argument("--post_process_bkg", nargs=1, metavar=('search dir'), \
                       help="Merge triggers, remove doubles and apply vetos")


    parser.add_argument("--verbosity", metavar="<level>", type=int, help="verbose level")

    args=parser.parse_args()

    return args


args = parse_command_line()

if args.project:

    print("Creating project : " + args.project[0] + '\n')
    project.new_project(args.project[0],args.project[1],args.project[2],args.project[3],args.project[4])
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

if args.dag_stage1:

    dag.dag_stage1(args.dag_stage1[0], args.dag_stage1[1])

if args.dag_stage2:


    dag.dag_stage2(args.dag_stage2[0], args.dag_stage2[1])
if args.dag_stage2_2:

    dag.dag_stage2_2(args.dag_stage2_2[0], args.dag_stage2_2[1])


if args.dag_inj:

    print("Creating INJ dag... \n" )
    dag.dag_inj(args.dag_inj[0], args.dag_inj[1])
    print('INJ dag created.')


if args.dag_preproc_job:

    wstart = int(args.dag_preproc_job[1])
    wstop = int(args.dag_preproc_job[2])
    jobs.dag_preproc_job(args.dag_preproc_job[0],wstart,wstop)


if args.job_stage2:

    wstart1 = int(args.job_stage2[2])
    wstop1 = int(args.job_stage2[3])
    wstart2 = int(args.job_stage2[4])
    wstop2 = int(args.job_stage2[5])
    jobId = int(args.job_stage2[6])
    jobs.job_stage2(args.job_stage2[0], args.job_stage2[1], wstart1, wstop1, wstart2, wstop2, jobId)

if args.job_stage1:

    start = int(args.job_stage1[1])
    stop = int(args.job_stage1[2])
    ids = int(args.job_stage1[3])
    jobs.job_stage1(args.job_stage1[0], start, stop, ids)

#if args.job_stage2:
#
#    win1 = int(float(args.job_stage2[2]))
#    win2 = int(float(args.job_stage2[3]))
#    jobs.job_stage2(args.job_stage2[0], args.job_stage2[1], win1, win2)
#

if args.dag_inj_job:
    det1 = args.dag_inj_job[0]
    det2 = args.dag_inj_job[1]
    wvf = args.dag_inj_job[2]
    alpha = float(args.dag_inj_job[3])
    istart = int(args.dag_inj_job[4])
    jobs.dag_inj_job(det1, det2, wvf, alpha, istart)

if args.merge_windows:

    jobs.merge_windows(args.merge_windows[0])



#-- POST-PROCESSING --#

if args.extract_triggers:

    postproc.extract_trigger(args.extract_triggers[0], args.extract_triggers[1])

if args.post_process_inj:
    postproc.post_process_inj(args.post_process_inj[0])

if args.post_process_bkg:

    postproc.post_process_bkg(args.post_process_bkg[0])




















