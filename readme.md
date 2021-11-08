# PySTAMPAS - Long transient GW pipeline

## Installation

Clone the git repository
```
git clone git@git.ligo.org:adrian.macquet/pystampas.git
```

# PySTAMPAS - Python Stochastic Transient Analysis Multi-detector Pipeline All-Sky

PySTAMPAS is a Python implementation of the STAMP pipeline intended to perform unmodelled searches for long-duration transient gravitational-wave signals in LIGO and Virgo data. These wiki pages provide information on how to configure and run the pipeline.

## Method papers

* Original STAMP method: 10.1103/PhysRevD.83.083004 <https://arxiv.org/abs/1012.2150>
* Seedless clustering: 10.1103/PhysRevD.88.083010 <https://arxiv.org/abs/1308.5292>
* Hierarchical method: 10.1103/PhysRevLett.115.181102 <https://arxiv.org/abs/1507.00537>
* PySTAMPAS method paper: <https://arxiv.org/abs/2108.10588>

## Contents

* [Installation](Installation)
* [Description of the repository](Project%20repository)
* [How to run an analysis](How%20to%20run%20an%20analysis)
* [Decription of the parameters](Parameters)
* [Post-processing](Post-processing)

## Quick start
To start using PySTAMPAS from CIT clusters run the initialization script :
```
source init.sh
```
This will set up environment variables and activate the virtual environment used by the pipeline (currently  igwn-py36).

_Note :_  The virtual environment uses conda. If it is not already set-up on your account you should add the following line to your bash_profile or .bashrc login scripts:
```
source /cvmfs/oasis.opensciencegrid.org/ligo/sw/conda/etc/profile.d/conda.sh
```

See documetation here : https://computing.docs.ligo.org/conda/



### Create a project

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
*  *postprocessing* : contains post-processing scripts
* *report* : contains the results of the analysis after post-processing

In addition, the file *analysis.yml* countains high-level informations : run, start and stop, and *meta.yml* summarises meta-informations such as date, version of the pipeline and host name. 

### Tutorial

A basic tutorial project is already set up within the PySTAMPAS root folder. It consists in the analysis of one day of simulated data. 

#### Preprocessing

* Check the parameters in *params/preproc.yml*
* Set up the preproc dags for both H1 and L1 :
```
stampas --dag_preproc H1

stampas --dag_preproc L1
```
* Submit dags to condor :
```
condor_submit_dag dag/PREPROC/pystampas_preproc_H1.dag

condor_submit_dag dag/PREPROC/pystampas_preproc_H1.dag
```

#### Background estimation
##### Stage 1
Stage 1 consists in extracting clusters from single-detector tf-maps. 
* Check parameters for stage 1 in *params/bkg.yml*
* Set up the dag for detector pair H1/L1 (even if clustering is a single-detector process it is required to provide a detector pair to ensure windows correspondance at stage 2) :
```
stampas --dag_stage1 H1 L1
```
* Submit dag to condor :
```
condor_submit_dag dag/BKG/pystampas_stage1_H1L1.dag
```

##### Stage 2
Stage2 consists in matching clusters from stage 1 pixel-by-pixel with tf-maps from the second detector to produce a coherent statistic. Time-shifts are performed to simulate background noise.
Once stage 1 is completed :
* Check parameters for stage 2 in *params/bkg.yml*
* Set up the dag for detector pair H1/L1:
```
stampas --dag_stage2 H1 L1
```
* Submit dag to condor :
```
condor_submit_dag dag/BKG/pystampas_stage2_H1L1.dag
```

#### Injections
Inject waveforms in the data at several amplitudes and try to recover them to estimate the pipeline sensitivity.
* Check analysis parameters in *params/inj.yml*
* Select waveforms and amplitude factors in *params/waveforms.yml*
* Set up the dag for H1/L1
```
stampas --dag_inj H1 L1
```
* Submit to condor :
```
condor_submit_dag dag/INJ/pystampas_inj_H1L1.dag
```
The injection dag performs preprocessing, stage 1 and stage 2 all at once and outputs for each waveform and each amplitude factor a list of injection parameters and a list of potential associated triggers.

#### Post-processing
Post-processing scripts are independant from the main pipeline code and are copied directly into the *postprocessing* folder of the project repository.
This folder also contains a *veto.yml* file which defines the glitch vetos that should be performed.
From the project directory run

```
python3 postprocessing/run_postprocessing.py
```

The script will ask to provide several informations :
* Detector used pair for the analysis 
* Type of analysis (INJ / BKG / STAGE1)
* Results directory
* Directory of the html report pages (~/public_html/...)
* Wether or not skip extract triggers (if it has already been done)
For injections the script will ask for a statistic threshold to considered an injection as recovered.

The results are summarized in html pages located in the html directory provided.




















