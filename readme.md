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


To set up environment variables, either add the following in *.bachrc*

```
export PYTHONPATH=$PYTHONPATH:path/to/pystampas
export STAMPASDIR=path/to/pystampas
export PATH=$PATH:path/to/pystampas/bin
```
or source *init.sh* from the pystampas root directory
```
source init.sh
```

## Utilisation

### Create a new project

#### Standart project
To create a new project you need to specify a name, the run and time boundaries, calibration and detector pair you want to analyze :
```
stampas --project $NAME $RUN $START $STOP $CALIBRATION $DET1 $DET2 
```
The program will create a directory for the project and copy default parameters and configuration files in it.

#### Preprocessing project

Background estimation and zero-lag analysis require preprocessing files.

```
stampas --project_preproc $NAME $RUN $START $STOP $CALIBRATION $DET 
```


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





























