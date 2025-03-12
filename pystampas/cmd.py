#!/usr/bin/env python3
import argparse
import os
import sys

sys.path.append(os.environ["STAMPASDIR"] + "/pystampas/supermap")

# print(os.path.exists('/cvmfs/oasis.opensciencegrid.org/ligo/sw/conda/envs/igwn-py38/bin/python'))

try:
    import astropy
except Exception as e:
    filename = "/home/" + os.environ["USER"] + "/.astropy/config/astropy.cfg"
    try:
        os.remove(filename)
        print("Astropy config file is corrupted and has been removed")
    except:
        print("already done")

# print(sys.executable)
# print(sys.path)

try:
    from gwpy.spectrogram import Spectrogram
except Exception as e:
    print(e)
    print(sys.executable)
    print(sys.path)
    sys.exit(1)
# Test modification
from pystampas import project, utilities
from pystampas.injections import dag_inj, job_inj
from pystampas.preproc import dag_preproc, job_preproc
from pystampas.segments import generate_intersected_segments
from pystampas.singlestage import dag_singlestage, job_singlestage
from pystampas.stage1 import dag_stage1, job_stage1
from pystampas.stage2 import dag_stage2, job_stage2

print("-- PySTAMPAS -- Long duration GW search pipeline")
print("The Python Stochastic Transient Analysis Multi-detector Pipeline - All sky\n")
print("Type stampas -h for list of available commands.")


def parse_command_line():
    parser = argparse.ArgumentParser()

    # Utilities
    utilities = parser.add_argument_group(title="Utilities")
    group1 = utilities.add_mutually_exclusive_group()

    # group1.add_argument("--new_project", nargs=1, metavar=('<Name>'), \
    #                     help="Create a new project directory.")
    group1.add_argument(
        "--new_project",
        nargs="+",
        metavar=("<Name>"),
        help="Create a new project directory.\
                        use '--osg-deploy' to configure PyStampas deployment on OSG.",
    )

    parser.add_argument(
        "--osg_deploy",
        action="store_true",
        help="Deploy OSG-related files with the project setup.",
    )

    # group1.add_argument("--runtime", nargs=2, metavar=('<Run>', '<W>'), help="get GPS times of the runs (whole run or given week)")

    # group1.add_argument('--build_coherent_ftmap', nargs=6, metavar=('<Det1>', '<Det2>','<Start>', \
    #                     '<Stop>', '<Ra>', '<Dec>'), help='Build a coherent time-frequency map')

    # group1.add_argument('--inject', nargs=4, metavar=('<Waveform>', '<Alpha>', '<Det>',\
    #                     '<Start>'), help='Build a time-frequency map with injected signal')

    # group1.add_argument('--inject_coherently', nargs=9, metavar=('<Waveform>', '<Alpha>', '<Det1>',\
    #                     '<Det2>', '<Start>', '<Ra>', '<Dec>', '<Iota>', '<Psi>'), \
    # help='Build a coherent time-frequency map with injected signal')

    ## -- FT-MAP GROUP -- ##
    ftmap_cmd = parser.add_argument_group(title="FT-maps")
    group_ftmap = ftmap_cmd.add_mutually_exclusive_group()
    group_ftmap.add_argument(
        "--build_ftmap",
        nargs=4,
        metavar=("<Det>", "<Start>", "<Stop>", "<ParamsFile>"),
        help="Build and save a time-frequency map",
    )
    group_ftmap.add_argument(
        "--build_coherent_ftmap",
        nargs=7,
        metavar=(
            "<ifo1>",
            "<ifo2>",
            "<Start>",
            "<Stop>",
            "<ra>",
            "<dec>",
            "<ParamsFile>",
        ),
        help="Build and save a coherent time-frequency map",
    )

    group_ftmap.add_argument(
        "--build_coherent_ftmap_polarized",
        nargs=9,
        metavar=(
            "<ifo1>",
            "<ifo2>",
            "<Start>",
            "<Stop>",
            "<ra>",
            "<dec>",
            "<iota>",
            "<psi>",
            "<ParamsFile>",
        ),
        help="Build and save a coherent polarized time-frequency map",
    )

    group_ftmap.add_argument(
        "--psd",
        nargs=3,
        metavar=("<Det>", "<Start>", "<Stop>"),
        help="Generate a psd (Welch's method)",
    )

    ftmap_cmd.add_argument("--wvf", type=str, help="Waveform", default=None)
    ftmap_cmd.add_argument(
        "--alpha", type=float, help="Amplitude factor for injection", default=None
    )
    ftmap_cmd.add_argument("--output", type=str, help="Output file", default=None)

    # Dag commands
    dag_cmd = parser.add_argument_group("Condor dag commands")

    group2 = dag_cmd.add_mutually_exclusive_group()

    group2.add_argument(
        "--dag_preproc", action="store_true", help="generates dag for preprocessing"
    )
    group2.add_argument(
        "--dag_stage1", action="store_true", help="generates dag for stage 1"
    )
    group2.add_argument(
        "--dag_stage2", action="store_true", help="generates dag for stage 2"
    )
    group2.add_argument(
        "--dag_zerolag",
        nargs=2,
        metavar=("<det1>", "<det2>"),
        help="generates stage 2 ZL dag for zero-lag",
    )
    group2.add_argument("--dag_inj", action="store_true", help="generates INJ dag")

    group2.add_argument(
        "--dag_singlestage",
        action="store_true",
        help="generates dag for single stage analysis",
    )

    dag_cmd.add_argument(
        "--paramsFile",
        metavar="params file",
        type=str,
        help="Path to parameters file",
        default=None,
    )

    dag_cmd.add_argument(
        "--windowsFile",
        metavar="custom windows file",
        type=str,
        help="Path to custom windows file",
        default=None,
    )

    # Job commands
    job_cmd = parser.add_argument_group("Condor job commands")

    group3 = job_cmd.add_mutually_exclusive_group()
    group3.add_argument(
        "--job_preproc",
        nargs=5,
        metavar=("<ifo>", "<start_win>", "<stop_win>", "<jobId>", "<paramsFile>"),
        help="preproc job",
    )

    group3.add_argument(
        "--job_stage1",
        nargs=5,
        metavar=("<ifo>", "<start_win>", "<stop_win>", "<jobId>", "<paramsFile>"),
        help="stage 1 job",
    )

    group3.add_argument(
        "--job_inj",
        nargs=4,
        metavar=("<waveform>", "<alpha>", "<istart>", "<paramsFile>"),
        help="injection job",
    )

    group3.add_argument(
        "--job_stage2",
        nargs=7,
        metavar=(
            "<ifo1>",
            "<cl_start>",
            "<cl_stop>",
            "<lag_start>",
            "<lag_stop>",
            "<id>",
            "<paramsFile>",
        ),
        help="Run stage 2 job",
    )

    group3.add_argument(
        "--job_singlestage",
        nargs=6,
        metavar=(
            "<win_start>",
            "<win_stop>",
            "<lag_start>",
            "<lag_stop>",
            "<id>",
            "<paramsFile>",
        ),
        help="Run single stage job",
    )

    # Segment commands (deprecated - use generate_segments.py instead)
    # segment_cmd = parser.add_argument_group('Segment commands')
    # group4 = segment_cmd.add_mutually_exclusive_group()

    # group4.add_argument('--generate_segments', action='store_true',\
    #                     help= 'Generate analysis segments')

    # segment_cmd.add_argument('--ifos', nargs='+')

    # segment_cmd.add_argument('--calibration', nargs='+')

    # segment_cmd.add_argument('--run', type=str)
    # segment_cmd.add_argument('--outputFile', type=str, default=None)
    # segment_cmd.add_argument('--t0', type=float)
    # segment_cmd.add_argument('--tend', type=float)

    args = parser.parse_args()
    return args


def run_stampas():
    args = parse_command_line()

    # Call required functions

    # Utilities

    if args.new_project:
        print("Create project : " + args.new_project[0] + "\n")
        project.new_project(args.new_project[0])
        print("Project created.")

    if args.build_ftmap:
        ifo, t_start, t_end, params_file = args.build_ftmap

        utilities.build_ftmap(
            ifo,
            float(t_start),
            float(t_end),
            params_file,
            wvf=args.wvf,
            alpha=args.alpha,
            output=args.output,
        )

    if args.build_coherent_ftmap:
        ifo1, ifo2, t_start, t_end, ra, dec, params_file = args.build_coherent_ftmap

        utilities.build_coherent_ftmap(
            ifo1,
            ifo2,
            float(t_start),
            float(t_end),
            float(ra),
            float(dec),
            params_file,
            wvf=args.wvf,
            alpha=args.alpha,
            output=args.output,
        )

    if args.build_coherent_ftmap_polarized:
        (
            ifo1,
            ifo2,
            t_start,
            t_end,
            ra,
            dec,
            iota,
            psi,
            params_file,
        ) = args.build_coherent_ftmap_polarized

        utilities.build_coherent_ftmap(
            ifo1,
            ifo2,
            float(t_start),
            float(t_end),
            float(ra),
            float(dec),
            params_file,
            wvf=args.wvf,
            alpha=args.alpha,
            output=args.output,
            do_polar=True,
            iota=float(iota),
            psi=float(psi),
        )

    if args.psd:
        print("Estimate PSD...")
        ifo, t_start, t_end = args.psd
        utilities.estimate_psd(ifo, float(t_start), float(t_end))
        print("Done.")

    # -- DAGS --#

    if args.dag_preproc:
        if args.paramsFile is not None:
            dag_preproc(params_file=args.paramsFile, windows_file=args.windowsFile)
        else:
            dag_preproc()

    if args.dag_stage1:
        if args.paramsFile is not None:
            dag_stage1(params_file=args.paramsFile, windows_file=args.windowsFile)
        else:
            dag_stage1()

    if args.dag_stage2:
        if args.paramsFile is not None:
            dag_stage2(params_file=args.paramsFile)
        else:
            dag_stage2()

    if args.dag_inj:
        if args.paramsFile is not None:
            dag_inj(params_file=args.paramsFile, windows_file=args.windowsFile)
        else:
            dag_inj()

    if args.dag_singlestage:
        dag_singlestage(params_file=args.paramsFile, windows_file=args.windowsFile)

    # -- JOBS --#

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

    if args.job_singlestage:
        win_start = int(args.job_singlestage[0])
        win_stop = int(args.job_singlestage[1])
        lag_start = int(args.job_singlestage[2])
        lag_stop = int(args.job_singlestage[3])
        jobID = int(args.job_singlestage[4])
        params_file = args.job_singlestage[5]

        job_singlestage(win_start, win_stop, lag_start, lag_stop, jobID, params_file)


# -- SEGMENTS --#

# if args.generate_segments:
#     generate_intersected_segments(args.paramsFile, args.run, args.ifos, \
#                                   args.calibration, args.t0, args.tend, \
#                                   args.outputFile)
