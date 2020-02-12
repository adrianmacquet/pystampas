



# PYSTAMPAS

## Installation

Clone the git repository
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


## Create a project

The *project* command creates a new project directory and copy all files required to perform an analysis.
It takes 4 arguments :
* *name* : name of the project
*  *run* : name of the run
*  *start* : start of the analysis
* *stop* : end of the analysis

The following command will create a project called *my_project* to analyse O2 data from 2017/08/01 00:00:00 to 2017/08/02 00:00:00 :
```
stampas --project my_project O2 1185580818 1185667218 
```
### Structure of the project directory
The root folder contains several subdirectories :
* *dag* : contains files relative to the DAGMan and high-level infrastructure (*.sub*, *.dag*, windows files...)
* *params* : contains parameters files. There is one file per type of analysis (preprocessing, injections, and background/zero-lag).
* *segments* : contains segment files
* *report* : contains the results of the analysis after post-processing

In addition, the file *analysis.yml* countains high-level informations : run, start and stop, and *meta.yml* summarises meta-informations such as date, version of the pipeline and host name. 

## Tutorial

A basic tutorial project is already set up. It consists in the analysis of one day of simulated data

### Preproc

* Check parameters in *params/preproc.yml*
* Set up the preproc dags for both H1 and L1 :
```
stampas --dag_preproc H1

stampas --dag_preproc L1
```
* Submit dags to condor :
```
condor_submit_dag dag/PREPROC/stampy_preproc_H1.dag

condor_submit_dag dag/PREPROC/stampy_preproc_H1.dag
```

### Background estimation
#### Stage 1
* Check parameters for stage 1 in *params/bkg.yml*
* Set up the dag for detector pair H1/L1:
```
stampas --dag_stage1 H1 L1
```
* Submit dag to condor :
```
condor_submit_dag dag/BKG/stampy_stage1_H1L1.dag
```

#### Stage 2
* Check parameters for stage 2 in *params/bkg.yml*
* Set up the dag for detector pair H1/L1:
```
stampas --dag_stage2 H1 L1
```
* Submit dag to condor :
```
condor_submit_dag dag/BKG/stampy_stage2_H1L1.dag
```

#### Post-processing

Run *postproc_bkg.py* from the project directory

```
python3 postproc_bkg.py
```

The script will ask you to provide the result directory (here *stage2*), and the ifo pair used for the analysis. It generates FAR curves and diagnostic plots and saves them in *report/stage2*.


### Injections
* Check analysis parameters in *params/inj.yml*
* Select waveforms and amplitude factors in *params/waveforms.yml*
* Set up the dag for H1/L1
```
stampas --dag_inj H1 L1
```
* Submit to condor :
```
condor_submit_dag dag/PREPROC/stampy_inj_H1L1.dag
```
#### Post-processing


Run *postproc_inj.py* from the project directory

```
python3 postproc_inj.py
```

The script will ask you to provide the result directory (here *inj*), and the ifo pair used for the analysis. It generates efficiency curves, computes 50% efficiency and generates some diagnostic plots.


















