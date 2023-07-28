#!/bin/bash

# Add pystampas package to PYTHONPATH (allows import pystampas)
export PYTHONPATH="${PYTHONPATH}:"$(pwd)

# Creates the environment variable STAMPASDIR
export STAMPASDIR=$(pwd)

# add bin/ to the PATH
export PATH=$PATH:$(pwd)/bin

# activate conda virtual environment
conda activate igwn-py39-testing
