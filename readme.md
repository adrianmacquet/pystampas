# pystampas


## Installation

### Setting a virtual environment

It is easier to run the program from a python virtual environment.
To create a virtual environment :

```
python36 -m venv path/to/venv
```

To enter a virtual environment :
```
source path/to/env/bin/activate
```

Leave a virtual environment :
```
deactivate

### Prerequisites

Prerequisites python packages are listed in requirements.txt.

```
python 3.6
requirements.txt
```
To install python packages just run

```
pip3 install -r requirements.txt
```


```

### Installation

+ **From outside the virtual environment,** copy the git repository :

```
git clone git@git.ligo.org:adrian.macquet/pystampas.git
```

+ If necessary modify the header of bin/stampas to ensure that it corresponds to your python interpreter (if you use a virtual environment, give the path to the python interpreter that is inside this environment).
```
#!path/to/env/bin/python3.6
```

+ Set environment variables
```
export PYTHONPATH="${PYTHONPATH}:"path/to/pystampas
export STAMPASDIR=path/to/pystampas
export PATH=$PATH:path/to/pystampas/bin
```
(or source the init.sh script from the pystampas directory)



## Utilisation

### Create a new project

There are different types of project : PREPROC, STAGE1, BKG and INJ.

+ PREPROC : build ft-maps for a single detector
+ STAGE 1 : generate clusters for a single detector - requires ft-maps
+ BKG     : background analysis - requires ft-maps and clusters for two detectors
+ INJ     : injections and efficiency estimation

Command :
```
stampas --project $NAME $TYPE $RUN $START $STOP $CALIBRATION $DET $DET2 (only for BKG and INJ)
```
The program will create a directory for the project and copy several useful files inside it.

#### Structure of the project directory
+ ***Analysis.yml*** : contains high-level information about the project : type, start, stop, detectors, calibration...
+ ***META*** : meta-data (user, host, date...)
+ **params** : contains parameter files
+ **dag** : *.dag* and *.sub* files for Condor
+ **segments** : segment files
+ **results** : contains the output of processing - in most case a list of triggers

### Customize parameters

### Manage segments

###  Create and run a dag

### Post-Processing





























