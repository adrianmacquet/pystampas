#!/usr/bin/env python3
"""Main executable for PySTAMPAS."""
import argparse
import os
import sys

sys.path.append(os.environ['STAMPASDIR'] + '/pystampas/supermap')

#print(os.path.exists('/cvmfs/oasis.opensciencegrid.org/ligo/sw/conda/envs/igwn-py38/bin/python'))

try:
    import astropy
except Exception as e:
    filename = '/home/' + os.environ['USER'] + '/.astropy/config/astropy.cfg'
    try:
        os.remove(filename)
        print('Astropy config file is corrupted and has been removed')
    except:
        print('already done')

# Test modification
from pystampas import project
from pystampas.preproc import dag_preproc, job_preproc
from pystampas.stage1 import dag_stage1, job_stage1
from pystampas.stage2 import dag_stage2, job_stage2
from pystampas.injections import dag_inj, job_inj, job_inj_single_det
from pystampas.injections_quick import dag_inj_quick, job_inj_quick
from pystampas import utilities

print('-- PySTAMPAS -- Long duration GW search pipeline')
print('The Python Stochastic Transient Analysis Multi-detector Pipeline - All sky\n')
print('Type stampas -h for list of available commands.\n')

def parse_command_line():
    """Parse arguments for main 'stampas' command."""    
    parser = argparse.ArgumentParser()

    # Utilities
    utilities = parser.add_argument_group(title='Utilities')
    group1 = utilities.add_mutually_exclusive_group()

    group1.add_argument("--new_project", nargs=1, metavar=('<Name>'), \
                        help="Create a new project directory.")

    
    # FT-map commands: generation of ft-maps outside a DAG for visualization
    ftmap_cmd = parser.add_argument_group(title='FT-maps')
    group_ftmap = ftmap_cmd.add_mutually_exclusive_group()
    
    group_ftmap.add_argument('--build_ftmap', nargs=4, \
                        metavar=('<Det>','<Start>','<Stop>', '<ParamsFile>'),\
                        help='Build and save a time-frequency map')
        
    group_ftmap.add_argument('--build_coherent_ftmap', nargs=7, \
                        metavar=('<ifo1>', '<ifo2>', '<Start>', '<Stop>', '<ra>', '<dec>',\
                                 '<ParamsFile>'), \
                            help='Build and save a coherent time-frequency map')
   
    group_ftmap.add_argument('--build_coherent_ftmap_polarized', nargs=9, \
                        metavar=('<ifo1>', '<ifo2>', '<Start>', '<Stop>', '<ra>', '<dec>',\
                                 '<iota>', '<psi>', '<ParamsFile>'), \
                            help='Build and save a coherent polarized time-frequency map')
    
    group_ftmap.add_argument("--psd", nargs=4, metavar=('<Det>','<Start>','<Stop>','<ParamsFile>'), \
                            help="Generate a psd using Welch's method")
    
    ftmap_cmd.add_argument('--wvf', type=str, help='Waveform', default=None)
    
    ftmap_cmd.add_argument('--alpha', type=float, help='Amplitude factor for injection', \
                           default=None)
        
    ftmap_cmd.add_argument('--output', type=str, help='Output file', default=None)

    ftmap_cmd.add_argument('--freq_crop', type=float, 
                             help='Crop the frequencies', default=None, nargs='+')
    
    # Dag commands: to set up an analysis
    dag_cmd = parser.add_argument_group('Condor dag commands')
    
    group2 = dag_cmd.add_mutually_exclusive_group()
    
    group2.add_argument("--dag_preproc", action='store_true', \
                        help="Set up preprocessing.")
        
    group2.add_argument("--dag_stage1", action='store_true', \
                        help="Set up stage 1 for background and zero-lag analyses.")
    
    group2.add_argument("--dag_stage2", action='store_true', \
                        help="Set up stage 2 for background and zero-lag analyses.")
        
    group2.add_argument("--dag_inj", action='store_true', \
                        help="Set up injections campaign.")

    group2.add_argument("--dag_inj_single_det", action='store_true', \
                        help="Set up injections campaign for single detector search.")
    group2.add_argument("--dag_inj_quick", action='store_true', \
                        help="Set up quick injections campaign.")

    dag_cmd.add_argument('--paramsFile', metavar='params file', type=str,
                     help='Path to parameters file', default=None)

    dag_cmd.add_argument('--windowsFile', metavar='custom windows file', type=str,
                     help='Path to custom windows file (optional)', default=None)

    # Job commands: commands called by Condor jobs
    job_cmd = parser.add_argument_group('Condor job commands')
    group3 = job_cmd.add_mutually_exclusive_group()
    
    group3.add_argument("--job_preproc", nargs=5, metavar=('<ifo>', \
                        '<start_win>', '<stop_win>' , '<jobId>', '<paramsFile>'), \
                        help="Run PREPROC job")

    group3.add_argument("--job_stage1", nargs=5, metavar=('<ifo>', \
                        '<start_win>', '<stop_win>' , '<jobId>', '<paramsFile>'), \
                        help="Run STAGE1 job")

    group3.add_argument("--job_stage2", nargs=7, metavar=('<ifo1>', '<cl_start>', \
                        '<cl_stop>', '<lag_start>', '<lag_stop>', '<id>',\
                        '<paramsFile>'), help="Run STAGE2 job")

    group3.add_argument("--job_inj", nargs=4, metavar=('<waveform>',\
                        '<alpha>','<istart>', '<paramsFile>'), \
                        help="Run INJ job")
    group3.add_argument("--job_inj_quick", nargs=6, metavar=('<waveform>',\
                        '<alpha_min>',  '<alpha_max>', '<istart>', '<jobId>', '<paramsFile>'), \
                        help="Run quick INJ job")

    group3.add_argument("--job_inj_single_det", nargs=4, metavar=('<waveform>',\
                        '<alpha>','<istart>', '<paramsFile>'), \
                        help="Run INJ job for single detector search.")

    args = parser.parse_args()
    
    return args

args = parse_command_line()

# Call required functions

# Utilities
if args.new_project:
    project.new_project(args.new_project[0])

if args.build_ftmap:
    ifo, t_start, t_end, params_file = args.build_ftmap
    utilities.build_ftmap(ifo , float(t_start), float(t_end), params_file, wvf=args.wvf, \
                          alpha=args.alpha, output=args.output, freqs=args.freq_crop)
    
if args.build_coherent_ftmap:
    ifo1, ifo2, t_start, t_end, ra, dec, params_file = args.build_coherent_ftmap
    utilities.build_coherent_ftmap(ifo1, ifo2, float(t_start), float(t_end), \
                                   float(ra), float(dec), params_file,wvf=args.wvf, \
                                    alpha=args.alpha, output=args.output, freqs=args.freq_crop)

if args.build_coherent_ftmap_polarized:
    ifo1, ifo2, t_start, t_end, ra, dec, iota, psi, params_file = args.build_coherent_ftmap_polarized
    utilities.build_coherent_ftmap(ifo1, ifo2, float(t_start), float(t_end), \
                                   float(ra), float(dec), params_file,wvf=args.wvf, \
                                    alpha=args.alpha, output=args.output, do_polar=True,\
                                    iota=float(iota), psi=float(psi), freqs=args.freq_crop)

if args.psd:
    ifo, t_start, t_end, params_file = args.psd   
    utilities.estimate_psd(ifo, float(t_start), float(t_end), params_file)

# Dag
if args.dag_preproc:
    if args.paramsFile is not None:
        dag_preproc(params_file=args.paramsFile, windows_file=args.windowsFile)
    else:
        dag_preproc()

if args.dag_stage1:
    if args.paramsFile is not None:
        dag_stage1(params_file=args.paramsFile, windows_file=args.windowsFile)
    else:
        dag_stage1(windows_file=args.windowsFile)

if args.dag_stage2:
    if args.paramsFile is not None:
        dag_stage2(params_file=args.paramsFile)
    else:
        dag_stage2()

if args.dag_inj:
    if args.paramsFile is not None:
        dag_inj(params_file=args.paramsFile, windows_file=args.windowsFile)
    else:
        dag_inj(windows_file=args.windowsFile)

if args.dag_inj_quick:
    if args.paramsFile is not None:
        dag_inj_quick(params_file=args.paramsFile)
    else:
        dag_inj_quick()


if args.dag_inj_single_det:
    if args.paramsFile is not None:
        dag_inj(params_file=args.paramsFile, single_det=True, windows_file=args.windowsFile)
    else:
        dag_inj(single_det=True, windows_file=args.windowsFile)

# Jobs

if args.job_preproc:
    ifo = args.job_preproc[0]
    start = int(args.job_preproc[1])
    stop = int(args.job_preproc[2])
    ids = int(args.job_preproc[3])
    params_file = args.job_preproc[4]
    job_preproc(ifo, start, stop, ids, params_file)

if args.job_stage2:
    ifo1 = args.job_stage2[0]
    wstart1 = int(args.job_stage2[1])
    wstop1 = int(args.job_stage2[2])
    wstart2 = int(args.job_stage2[3])
    wstop2 = int(args.job_stage2[4])
    jobId = int(args.job_stage2[5])
    params_file = args.job_stage2[6]
    job_stage2(ifo1, wstart1, wstop1, wstart2, wstop2, jobId, params_file)

if args.job_stage1:
    ifo = args.job_stage1[0]
    start = int(args.job_stage1[1])
    stop = int(args.job_stage1[2])
    ids = int(args.job_stage1[3])
    params_file = args.job_stage1[4]
    job_stage1(ifo, start, stop, ids, params_file)

if args.job_inj:
    wvf = args.job_inj[0]
    alpha = float(args.job_inj[1])
    istart = int(args.job_inj[2])
    params_file = args.job_inj[3]
    job_inj(wvf, alpha, istart, params_file)

if args.job_inj_quick:
    wvf = args.job_inj_quick[0]
    alpha_min = float(args.job_inj_quick[1])
    alpha_max = float(args.job_inj_quick[2])

    istart = int(args.job_inj_quick[3])
    jobID = int(args.job_inj_quick[4])
    params_file = args.job_inj_quick[5]
    print(params_file)
    job_inj_quick(wvf, alpha_min, alpha_max, istart, jobID, params_file)

if args.job_inj_single_det:
    wvf = args.job_inj_single_det[0]
    alpha = float(args.job_inj_single_det[1])
    istart = int(args.job_inj_single_det[2])
    params_file = args.job_inj_single_det[3]
    job_inj_single_det(wvf, alpha, istart, params_file)
