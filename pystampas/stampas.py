import argparse
import project

def parse_command_line():

    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group()

    group.add_argument("--runtime",nargs=2,metavar=('<Run>', '<W>'),help="get GPS times of the runs (whole run or given week)")
    group.add_argument("--project",metavar="<Name>",help="create a new project folder")
    group.add_argument("--psd", action="store_true",help="generate a psd")
    group.add_argument("--preproc", nargs=3,metavar=('<Start>','<Stop>','<Calibration>'),help="preprocess single ifo windows")
    group.add_argument("--dag_preproc", nargs=2,metavar=('<Start>','<Stop>'),help="preprocess single ifo windows")

    parser.add_argument("--verbosity", metavar="<level>",type=int, help="verbose level")

    args=parser.parse_args()
    print(args)

    return args


args = parse_command_line()

if args.project:
   project.project(args.project)

if args.dag_preproc:
    print(args.dag_preproc[0].format())