# Targeted search with PySTAMPAS

This tutorial is meant to guide the user through running a targeted search with PySTAMPAS, i.e a search for GW signal around a specific event whose sky location and time are known.

As an example, we will consider an event targeted by the O3 search for GW around magnetar bursts (see [paper](https://arxiv.org/abs/2210.10931) in arXiv) that corresponds to SGR 1935+2154 on 2019-11-04 at 10:44:26 UTC.

## Setting up the search
### Create a project directory
Assuming that you already installed PySTAMPAS and set up a conda environment to run it (if it is not the case, please refer to the main readme.md for installation instructions), create a new search project, e.g:
```
stampas --new_project SGR1935+2154
```
and jump into the newly created directory.

### Define on-source and off-source windows
Targeted searches are usually split into two separate analyses: the actual search for a GW counterpart is performed on the *on-source* window, that is a segment of time located around the time of the event, while background and sensitivity estimations are done on an *off-source* window that consists in segments of time close to the event but outside the on-source window, where no GW signal is expected.

The first thing to do is therefore to define the on-source and off-source windows. Another complication comes from the fact that data from GW detectors are usually split into discontinuous segments, because the detectors are not always in observing mode. We can get the list of active segments for a given network of detectors using the following script:
```
./scripts/generate_segments.py O3 1256601618 1257206418 params/run.yml --ifos H1 L1 --calibration C01 C01 --outputFile segments/segments-H1L1.txt
```
This will generate a file containing the lists of intersected H1 and L1 active segments between GPS times 1256601618 (Nov 1 2019) 1257206418 (Nov 8 2019).

**Note:** if you are not able to query the LIGO segments database, you can also copy the pre-made list of segments for O3 H1L1 in `runs/O3/segments-H1L1-O3-C01.txt` into `segments/segments-H1L1.txt` instead.

#### On-source window
The GPS time of the trigger for SGR 1935 + 2154 is T0=1256899484. Looking into the segments file, we can see that it is within an active segment that runs from 1256891012 to 1256902656. You can choose the on-source window at your convenience, depending on the type of signal targeted. In this example, we will take a 1640s-long window between T0 - 16s and T0 + 1624 s, therefore [1256899468 - 1256901108].

#### Off-source window
The off-source window should be longer than the on-source window, in order to analyze a significant amount of background, but should be taken close to the event T0 so that the detectors' noise are comparable. Here we will take the full week from Nov 1 2019 to Nov 8 2019 as the off-source window: [1256601618 - 1257206418]. In order to reproduce the conditions of the on-source window, it will be splitted into 1640s-long windows that are compatible with the analysis segments. PySTAMPAS automatically manages the generation of windows from analysis segments.

### Configure parameter files

PySTAMPAS uses a main parameter file (in the YAML format) to run a given analysis. The `params/`
 directory contains various templates of such files that are adapted for different kind of analyses (background, injections...). They should be tuned according to the search you wants to run.
 
The files `params/bkg_targeted.yml`, `params/inj_targeted.yml`, and `params/zerolag_targeted.yml` are templates of parameter files that are pre-configured for a targeted search.  For this example, it is sufficient to keep the default values, but in a real search,  there are many parameter that can be tuned (see other tutorials for more details).

## Running the analyses
Analyses are split into several jobs that are submitted using Condor. PySTAMPAS provides functions to set up a Condor DAG from a given parameter file, that can then be submitted to the computing grid.

### Background estimation
We will start with background estimation, i.e estimating the rate of background triggers due to noise in the detectors. For that, we will use the off-source window and the parameters file `bkg_targeted.yml`.

The analysis is split into two steps, STAGE 1 and STAGE 2. The first stage consists in running a clustering algorithm over time-frequency maps of single detector data to extract clusters of pixels that will form candidate GW events.

You can set up the dag for STAGE 1 with the following command:

    stampas --dag_stage1 --paramsFile params/bkg_targeted.yml
The file `dag/BKG/windows-H1L1.txt` contains the list of windows that will be analyzed. You can check that the on-source window is not present in this list. In this example, the 175 windows have been generated, corresponding to 3.32 days of data.

You can now submit the dag to Condor:

    condor_submit_dag dag/BKG/pystampas_stage1.dag

The progression of the dag can be monitored via the file

    dag/BKG/pystampas_stage1.dag.dagman.out
The output of STAGE 1 is a list of clusters that have been extracted from the time-frequency maps of H1 and L1 data (they are stored in `stage1/clusters/`).

The next step, STAGE 2, consists in cross-correlating these clusters with the data from the other detector to build coherent triggers.
In order to exclude any potential coherent GW signal, the data will be time-shifted. This also allows to artificially increase the amount of background estimated. In this example, 10 time shifts will be performed so that the total background livetime is 33.2 days.

Set up the dag for STAGE 2 with

    stampas --dag_stage2 --paramsFile params/bkg_targeted.yml
and run it:

    condor_submit_dag dag/BKG/pystampas_stage2.dag
The output is a list of coherent triggers that can be found in `stage2/triggers`.
#### Post-processing

The following script merges the triggers and compute the false-alarm rate (FAR) as a function of the detection statistic:

    ./postprocessing/run_background_postprocessing.py params/bkg_targeted.yml
    
It takes the path to the parameters file used for the search as an argument. The list of triggers, FAR curve and several diagnostic plots are placed in an HTML page placed in your `public_html/` directory.

### On-source analysis (zero-lag)
Once the background has been estimated, you can run the actual analysis of the on-source window (often referred to as zero-lag). 
To do that, we will use a different parameter file, `params/zerolag_targeted.yml`. All parameters are the same than the ones used for background estimation, excepted the windows to run on. Since there is only one window to run, we will not use the automatic function that generates windows from segment, but create a custom windows file instead.
Create the file `window_onsource.txt` and write the times of the on-source window in it:

    1256899468 - 1256901108
Then, generate the STAGE 1 dag as usual, but specifying that this windows file should be used:

    stampas --dag_stage1 --paramsFile params/zerolag_targeted.yml --windowsFile dag/ZL/windows-H1L1.txt

You can check that the windows file created in `dag/ZL/windows-H1L1.txt` contains only the on-source window.
The rest follows as usual: 
* run the STAGE 1 dag with Condor:
```
condor_submit_dag dag/ZL/pystampas_stage1_zl.dag
```
* set up the STAGE 2 dag and run it:
```
stampas --dag_stage2 --paramsFile params/zerolag_targeted.yml
condor_submit_dag dag/ZL/pystampas_stage2_zl.dag
```
#### Post-processing
The post-processing script will compute the FAR of triggers found in the on-source window using the results of background estimation:

    ./postprocessing/run_zerolag_postprocessing params/zerolag_targeted.yml 1640 16400
    
**Arguments:**
* Path to parameter file.
* Total observing time (duration of the on-source window, here 1640 s).
* Background livetime (here 16400 s).

### Efficiency estimation (injections)
We can estimate the efficiency of the search and set upper limits on the GW energy emitted (or other parameters such as hrss, distance...) by injecting simulated GW signals in the data and study their recovery.

The relevant parameters file for this analysis is `params/inj_targeted.yml`. Like the others, it is already configured to run this tutorial so it does not have to be modified. 
The file `params/waveforms.yml` contains the list of waveforms to be injected and the amplitude factors to use. You can uncomment the lines corresponding to the waveforms you want to inject, for example magnetarD (a model of GW emission from a new-born magnetar).

Set up and submit the dag:

    stampas --dag_inj --paramsFile params/inj_targeted.yml
    condor_submit_dag dag/INJ/pystampas_inj.dag

For each waveform and each amplitude factors, 100 injections are performed at random times in the off-source window. The data are then analyzed the same way they are for background and zero-lag, and a list of triggers overlapping each injection is produced in `inj/`.

#### Post-processing
The post-processing consists in trying to associate each injection with a trigger, and compute the fraction of recovered injections for each amplitude factor.

An injection is considered to be recovered if a trigger is present within its time and frequency boundaries, and if this trigger has a detection statistic larger than a given threshold. To fix a threshold, use the results from the background estimation.

Run the post-processing script:

    ./postprocessing/run_inj_postprocessing.py params/inj_targeted.yml --threshold 1.5
HTML pages will be generated that contain efficiency curves and diagnostic plots for each waveform.

