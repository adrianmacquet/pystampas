"""
Script to get the burst definer file

Arguments
---------
run : str
    Run name (e.g O4)
runFile : str
    Path to run parameters file (e.g params/run.yml).
"""

import argparse
import os
import shutil

import git

from pystampas.params import read_yaml


def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument("run", type=str, help="O4")
    parser.add_argument("runFile", type=str, help="params/run.yml")

    args = parser.parse_args()

    return args


args = parse_input()
runs_cfg = read_yaml(args.runFile)
git_repo = runs_cfg["VETO_DEFINER_REPO"]
veto_repo = runs_cfg["VETO_DEFINER_DIR"]

repo_path = ""
git.Git(repo_path).clone(git_repo)

cmd = (
    "cp veto-definitions/burst/"
    + args.run
    + "/*.xml "
    + veto_repo
    + "/burst/"
    + args.run
    + "/."
)

os.system(cmd)

cmd = (
    "cp veto-definitions/burst/"
    + args.run
    + "/*.md "
    + veto_repo
    + "/burst/"
    + args.run
    + "/."
)

os.system(cmd)

cmd = "rm -Rf veto-definitions"
os.system(cmd)
