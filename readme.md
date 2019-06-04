# pystampas


## Installation

First clone the git repository
```
git clone git@git.ligo.org:adrian.macquet/pystampas.git
```

####  Virtual environment
It is easier to use a virtual environment in order to avoid dependencies issues.
To set up a virtual environment :
```
python36 -m venv path/to/venv
```
#### Dependencies:
+ Python 3.6+
Packages required are listed in *requirements.txt*
```
pip3 install -r requirements.txt
```
#### Set up environment variables

The first line of the python executable *stampas* must specify the path to the python interpreter. If necessary modify it so that in points to the python interpreter in your virtual environment.

```
in stampas : #!path_to_virtualenv/bin/python3.6
```

To set up environment variables, either add the following in *.bachrc*


```
export STAMPASDIR=path/to/pystampas
export PATH=$PATH:path/to/pystampas/bin
```
or source *init.sh* from the pystampas directory
```
source init.sh
```

## Utilisation

### Create a new project

There are two main types of project : single-detector and multi-detector.


Single-detector projects should be used for PREPROC and STAGE1 steps, which are performed on single-interferometer data.
```
stampas --project_single $NAME $RUN $START $STOP $CALIBRATION $DET 
```
Multi-detector projects are used for background and efficiency estimations, which require coherent analysis.
```
stampas --project_multi $NAME $RUN $START $STOP $CALIBRATION $DET 
```
In both cases the program will create a directory for the project and copy several useful files inside.

#### Structure of the project directory
+ ***Analysis.yml*** : contains high-level information about the project : type, start, stop, detectors, calibration...
+ ***META*** : meta-data (user, host, date...)
+ **params** : contains parameter files
+ **dag** : *.dag* and *.sub* files for Condor
+ **segments** : segment files


### Perform an analysis

**1 -  Customize parameters**


**2 - Fetch segments**

**3 - Create and run a dag**


### Post-Processing





























