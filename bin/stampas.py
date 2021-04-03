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
from pystampas import dag, jobs, utilities
from pystampas import multidetector as md

print('-- PySTAMPAS -- Long duration GW search pipeline\n')

def parse_command_line():

    parser = argparse.ArgumentParser()
    
    # Utilities
    utilities = parser.add_argument_group(title='Utilities')
    group1 = utilities.add_mutually_exclusive_group()


    group1.add_argument("--project", nargs=4, metavar=('<Name>','<Run>','<Start>','<Stop>'), help="create a new project folder")
    group1.add_argument("--runtime", nargs=2, metavar=('<Run>', '<W>'), help="get GPS times of the runs (whole run or given week)")
    group1.add_argument("--psd", nargs=3, metavar=('<Det>','<Start>','<Stop>'), \
                        help="Generate a psd (Welch's method)")
    group1.add_argument('--build_ftmap', nargs=3, metavar=('<Det>','<Start>','<Stop>'), \
                        help='Build a time-frequency map')
    
    group1.add_argument('--build_coherent_ftmap', nargs=6, metavar=('<Det1>', '<Det2>','<Start>', \
                        '<Stop>', '<Ra>', '<Dec>'), help='Build a coherent time-frequency map')

    
    group1.add_argument('--inject', nargs=4, metavar=('<Waveform>', '<Alpha>', '<Det>',\
                        '<Start>'), help='Build a time-frequency map with injected signal')
    group1.add_argument('--inject_coherently', nargs=9, metavar=('<Waveform>', '<Alpha>', '<Det1>',\
                        '<Det2>, ''<Start>', '<Ra>', '<Dec>', '<Iota>', '<Psi>'), \
    help='Build a coherent time-frequency map with injected signal')

    # Dag commands
    dag_cmd = parser.add_argument_group('Condor dag commands')
    group2 = dag_cmd.add_mutually_exclusive_group()
    
    group2.add_argument("--dag_preproc", nargs=1, metavar=('<det>'), help="generates preproc dag")
    group2.add_argument("--dag_stage1", nargs=2, metavar=('<det1>', '<det2>'), help="generates stage 1 dag")
    group2.add_argument("--dag_stage2", nargs=2, metavar=('<det1>', '<det2>'), help="generates stage 2 BKG dag")
    group2.add_argument("--dag_zerolag", nargs=2, metavar=('<det1>', '<det2>'), help="generates stage 2 ZL dag for zero-lag")
    group2.add_argument("--dag_inj", nargs=2, metavar=('<det1>', '<det2>'), help="generates INJ dag")
    group2.add_argument("--dag_stage2_mdet", nargs=3, metavar=('<det1>', '<det2>',  '<det3>'), help="generates stage 2 3 det dag")

    # Job commands 
    job_cmd = parser.add_argument_group('Condor job commands (to be run by Condor)')
    group3 = job_cmd.add_mutually_exclusive_group()
    group3.add_argument("--job_preproc", nargs=3, metavar=('<Det>','<wstart>','<wstop>'), \
                       help="preproc job")

    group3.add_argument("--job_stage1", nargs=4, metavar=('<det>','<start_win>', '<stop_sin>' , '<jobId>'), \
                       help="stage 1 job")

    group3.add_argument("--job_inj", nargs=5, metavar=('<det1>', '<det2>', '<waveform>',\
                                                          '<alpha>','<istart>'), help="injection job")
    group3.add_argument("--job_psd", nargs=3, metavar=('<Det>','<wstart>','<wstop>'), \
                       help="psd job")

    group3.add_argument("--job_stage2", nargs=7, metavar=('<det1>', '<det2>', '<cl_start>', \
                        '<cl_stop>', '<lag_start>', '<lag_stop>', '<id>'), help="stage 2 job")
    
    group3.add_argument("--job_stage2_3det", nargs=8, metavar=('<det1>', '<det2>', '<det3>', '<cl_start>', \
                    '<cl_stop>', '<lag_start>', '<lag_stop>', '<id>'), help="stage 2 3 detjob")

    group3.add_argument("--job_zerolag", nargs=5, metavar=('<det1>', '<det2>', '<cl_start>', \
                       '<cl_stop>', '<id>'), help="stage 2 ZL job")
    # Projects



    args=parser.parse_args()

    return args


args = parse_command_line()

# Utilities
if args.project:

    print("Creating project : " + args.project[0] + '\n')
    project.new_project(args.project[0],args.project[1],args.project[2],args.project[3])
    print('Project created.')

if args.build_ftmap:
    print('Build ft-map...')
    ifo, t_start, t_end = args.build_ftmap
    
    utilities.build_ftmap(ifo, float(t_start), float(t_end))
    print('Done.')
    
if args.build_coherent_ftmap:
    print('Build coherent ft-map...')
    ifo1, ifo2, t_start, t_end, ra, dec = args.build_coherent_ftmap
    
    utilities.build_coherent_ftmap(ifo1, ifo2, float(t_start), float(t_end), float(ra), float(dec))
    print('Done.')

    
if args.psd:
    print('Estimate PSD...')
    ifo, t_start, t_end = args.psd   
    utilities.estimate_psd(ifo, float(t_start), float(t_end))
    print('Done.')

if args.inject:
    print('Start injection...')
    wvf, alpha, ifo, t_start = args.inject   
    utilities.inject(wvf, float(alpha), ifo, float(t_start))
    print('Done.')

if args.inject_coherently:
    print('Start coherent injection...')
    wvf, alpha, ifo1, ifo2, t_start, ra, dec, iota, psi = args.inject_coherently
    utilities.inject_coherently(wvf, float(alpha), ifo1, ifo2, float(t_start), float(ra), \
                                float(dec), float(iota), float(psi))
    print('Done.')

#-- DAGS --#

if args.dag_preproc:

    dag.dag_preproc(args.dag_preproc[0])

if args.dag_stage1:

    dag.dag_stage1(args.dag_stage1[0], args.dag_stage1[1])


if args.dag_stage2:

    dag.dag_stage2(args.dag_stage2[0], args.dag_stage2[1])

if args.dag_stage2_3det:

    md.dag_stage2_3det(args.dag_stage2_3det[0], args.dag_stage2_3det[1], args.dag_stage2_3det[2])

if args.dag_zerolag:

    dag.dag_zerolag(args.dag_zerolag[0], args.dag_zerolag[1])

if args.dag_inj:

    dag.dag_inj(args.dag_inj[0], args.dag_inj[1])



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

if args.job_stage2_3det:

    wstart1 = int(args.job_stage2_3det[3])
    wstop1 = int(args.job_stage2_3det[4])
    wstart2 = int(args.job_stage2_3det[5])
    wstop2 = int(args.job_stage2_3det[6])
    jobId = int(args.job_stage2_3det[7])
    md.job_stage2_3det(args.job_stage2_3det[0], args.job_stage2_3det[1], args.job_stage2_3det[2], wstart1, wstop1, wstart2, wstop2, jobId)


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




















