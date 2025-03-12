
# PySTAMPAS - Long transient GW pipeline

PySTAMPAS is a Python implementation of the STAMP pipeline intended to perform unmodelled searches for long-duration transient gravitational-wave signals in LIGO and Virgo data, and optimized for all-sky/all-time analyzes.

## Local installation
Follow these steps to install the pipeline on your own computer. If you intend to run at CIT, you should follow instructions from the paragraph "Installation at CIT" below instead.
### 1 - Clone the git repository

Clone the PySTAMPAS git repository somewhere in your home with
```
git clone git@git.ligo.org:adrian.macquet/pystampas.git
```
or 
```
git clone git@git.ligo.org:pystamp/pystampas.git
```

### 2 - Create a `conda` environment
It is recommended to create a dedicated conda environment to use PySTAMPAS. To do so, run:
```
conda create --name pystampas python=3.9
```

Activate the environment with

    conda activate pystampas

**Note:** *pystampas* can be replaced by any name you prefer for the environment.


### 3 - Install the dependencies 
From the `pystampas/` directory, run the following command to install PySTAMPAS and the required dependencies in your conda environment:
```
pip install .
```

### 4 - Activate the pipeline
To activate the pipeline, source the script `init.sh` within the main `pystampas` repository:
```
source init.sh
```
This will add the main executable `pystampas/bin/stampas` to your PATH and instantiate some environment variables that are needed by the pipeline. This needs to be done each time you want to use PySTAMPAS.

## Installation at  CIT
This is the recommanded way to install PySTAMPAS at CIT. Indeed, reading GWF frames at CIT requires the additional dependencies _python-ldas-tools-framecpp_ and _python-lalframe_ that cannot be installed via _pip_. Therefore, a working conda environment for PySTAMPAS can be configured directly using the file `env.yml`.

### 1 - Clone the git repository

Clone the PySTAMPAS git repository somewhere in your home with
```
git clone git@git.ligo.org:adrian.macquet/pystampas.git
```
or
```
git clone https://git.ligo.org/pystamp/pystampas.git
```

### 2 - Create a `conda` environment from env.yml

Run the following command to create a working conda environment for PySTAMPAS:
```
conda env create -f env.yml 
```
The environment is called _pystampas_conda_ by default and should contain all the required dependencies to run at CIT.To specify a specific name, ie pystampas, add " --name pystampas". If third partie libraries are missing install them with "pip install <libname>"

Activate the environment with
```
conda activate pystampas
```

### 4 - Activate the pipeline
To activate the pipeline, source the script `init.sh` within the main `pystampas` repository:
```
source init.sh
```
This will add the main executable `pystampas/bin/stampas` to your PATH and instantiate some environment variables that are needed by the pipeline. This needs to be done each time you want to use PySTAMPAS.

## Quick start
To start using PySTAMPAS, activate your dedicated conda environment (here called _pystampas_) and source the init script from the main `pystampas` directory:
```
conda activate pystampas
source init.sh
```

Most of the features of the pipeline are available through command line with the _stampas_ executable. Type
```
stampas -h
```
to get a list of the different commands available.

To create a new project directory, type:
```
stampas --new_project $name 
```

If you plan to submit your project on OSG sites from one of the OSG submit nodes (ldas-osg, ldas-osg2 and ldas-osg3 at CIT LLO or LHO) , type:

```
stampas --new_project $name --osg_deploy
```

You will then need to customize the parameter files to set up your analysis. See the tutorials in the _documentation/_ directory for more information. 

In addition to the commands accessible with the _stampas_ executable, standalone utility scripts are also available in the _scripts/_ subdirectory, which is copied into the project directory, as well as post-processing scripts.

## Tutorials and examples

All examples and tutorials, including OSG stuff are in the _documentation/_ directory.

## Bibliography

* Original STAMP method: 10.1103/PhysRevD.83.083004 <https://arxiv.org/abs/1012.2150>
* Seedless clustering: 10.1103/PhysRevD.88.083010 <https://arxiv.org/abs/1308.5292>
* Hierarchical method: 10.1103/PhysRevLett.115.181102 <https://arxiv.org/abs/1507.00537>
* PySTAMPAS method paper: 10.1103/PhysRevD.104.102005 <https://arxiv.org/abs/2108.10588>
* Chapter 3 of Adrian Macquet's thesis <https://tel.archives-ouvertes.fr/tel-03416102>
* Docker File reference: https://docs.docker.com/reference/dockerfile/
* OSPool Documentation: Containers - Apptainer/Singularity: https://portal.osg-htc.org/documentation/htc_workloads/using_software/containers-singularity/

## Getting help

* To report a bug or suggest new features, feel free to create an issue in the git repository (https://git.ligo.org/pystamp/pystampas/-/issues).
* Ask questions in the mattermost channel https://chat.ligo.org/ligo/channels/pystampas.
* Send an email to the developpers.
* The *documentation* directory contains various tutorials and documentation to understand how the pipeline works.

## Cython file
The supermap module is using Cython that generate a .C file that needs to be compiled whenever igwn version changes. To do that, one needs to go to pystampas/pystampas/supermap and run "python setup.py build_ext --inplace".

## Accounting group
When running jobs with Condor on the LIGO Data Grid, a tag named _accounting_group_ must be defined in the _.sub_ file to account for the computing resources used. By default this tag is set to _ligo.dev.o3.burst.allsky.stamp_, but it needs to be changed according to the type of analysis you plan to run. See the page <https://ldas-gridmon.ligo.caltech.edu/accounting/condor_groups/determine_condor_account_group.html> to select the correct accounting group.















