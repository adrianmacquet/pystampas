import argparse
from pystampas import dag, project, jobs
import sys

def parse_command_line():

    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group()

    # UTILS COMMANDS
    group.add_argument("--runtime",nargs=2,metavar=('<Run>', '<W>'),help="get GPS times of the runs (whole run or given week)")
    group.add_argument("--project",metavar="<Name>",help="create a new project folder")
    group.add_argument("--psd", action="store_true",help="generate a psd")
    
    # DAG COMMANDS
    group.add_argument("--dag_preproc", nargs=2,metavar=('<Start>','<Stop>'),help="Creates a preproc dag.")
    group.add_argument("--dag_bkg", nargs=2,metavar=('<Start>','<Stop>'),help="Creates a BKG dag.")
    group.add_argument("--dag_inj", nargs=2,metavar=('<Start>','<Stop>'),help="Creates an INJ dag.")

    # JOB COMMANDS
    group.add_argument("--dag_preproc_job", nargs=3,metavar=('<det>','<wstart>','<wstop>'),help="Preproc job.")
    #group.add_argument("--dag_bkg-job", nargs=2,metavar=('<Start>','<Stop>'),help="Creates a BKG dag.")
    #group.add_argument("--dag_inj-job", nargs=2,metavar=('<Start>','<Stop>'),help="Creates an INJ dag.")

    parser.add_argument("--verbosity", metavar="<level>",type=int, help="verbose level")

    args=parser.parse_args()
    print(args)

    return args


args = parse_command_line()

if args.project:
    
    folder = args.project
    print(folder)
    project.new_project(folder)
  
if args.dag_preproc:

    # Check inputs
    try:
        start = float(args.dag_preproc[1])
        stop = float(args.dag_preproc[2])
    except ValueError :
        print('Start and Stop must be real numbers.')
        sys.exit(1)
    print("Creating preproc dag...")
    dag.dagPreproc(start, stop)


if args.dag_preproc_job:
    
    det = args.dag_preproc_job[0]
    # Check inputs
    try:
        wstart = int(args.dag_preproc[1])
        wstop = int(args.dag_preproc[2])
    except ValueError :
        print('wstart and wstop must be integers.')
        sys.exit(1)

    jobs.dagPreprocJob(det, start, stop)



















