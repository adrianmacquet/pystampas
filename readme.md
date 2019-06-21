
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
The project runs on python3.6+.
Packages required are listed in *requirements.txt*. They can be installed by running
```
pip3 install -r requirements.txt
```
inside the virtual environment.
#### Setting up environment variables
To set up environment variables, either add the following in your *.bashrc*
```
export PYTHONPATH=$PYTHONPATH:path/to/pystampas
export STAMPASDIR=path/to/pystampas
export PATH=$PATH:path/to/pystampas/bin
```
or source *init.sh* from the pystampas root directory
```
source init.sh
```

## Preprocessing

### Running a PREPROC project

1. Run the *stampas --project_preproc* command with the following arguments :
	* *name* : name of the project
	*  *run* : name of the run
	*  *start* : beggining of the analysis
	* *stop* : end of the analysis
	*  *calibration*
	*  *detector*
```
stampas --project preproc_project O3 1240704018 1240812345 C00 H1 
```
2. Jump into the project directory once it is created.
	* Modify as your convenience the parameter file *preproc.yml* located inside the *params* subdirectory.
	* Run *stampas --dag_preproc* to set up the preproc dag. 
	```
	stampas --dag_preproc
	```
	Check that both *windows-det.txt* and *stamp_as_preproc.dag* are present inside the *dag* subdirectory
3. Run the preproc dag :
	```
	condor_submit_dag dag/stamp_as_preproc.dag
	```
### Visualization


## Background and efficiency estimation
### Setting up a new project
Run the *stampas --project* command with the following arguments :
* *name* : name of the project
*  *run* : name of the run
*  *start* : beggining of the analysis
* *stop* : end of the analysis
*  *calibration*
*  *detector 1*
*  *detector 2*

### Background estimation
The parameter file for background is *params/bkg.yml*
#### Parameters overview
* *JOB_SIZE* : number of windows to process inside a single job
*  *MAP_DUR* : duration of a window
*  *OVERLAP* : overlapping between windows
...

#### Running a background job
After modifying the parameter file, run
```
stampas --dag_bkg
```
to set up the background dag. 
Run the dag with condor :
	```
	condor_submit_dag dag/stamp_as_preproc.dag
	```
#### Post-processing
The output of a background dag is a list of triggers.

### Efficiency estimation

#### Parameters

#### Running an injections dag

#### Post-processing



















