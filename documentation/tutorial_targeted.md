# Targeted search tutorial

This tutorial is meant to guide the user through running a targeted search with PySTAMPAS, i.e a search for GW signal around a specific event whose sky location and time are known.

As an example, we will consider an event targeted by the O3 search for GW around magnetar bursts (see [paper](https://arxiv.org/abs/2210.10931) in arXiv) that corresponds to SGR 1935+2154 on 2019-11-04 at 10:44:26 UTC.

## Setting up the search
### Create a project directory
Assuming that you have already installed PySTAMPAS and set up a conda environment to run it (if it is not the case, please refer to the main readme.md for installation instructions), create a new search project, e.g:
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
Default values of the parameters are set for an all-sky search and therefore they need to be changed. For this tutorial, you can copy the parameter files from this location:
```
cp -r /home/adrian.macquet/test_pystampas/tutorial_targeted/params ./
```

In these files, the GPS time and sky position of the event targeted are specified to compute the corresponding antenna factors and time delay between detectors.

**Main differences between targeted and all-sky searches:**
* We use the parameter *EXCLUDE SEGMENTS* that allow to exclude specific time segments when analysis windows are generated. This allows to exclude the on-source window from the data analyzed.
* We define the sky position (ra and dec) and GPS time of the event targeted. Therefore, instead of scanning many different sky positions when computing the cross-correlation, the pipeline takes the antenna factors and time delay corresponding to the event. 
* For efficiency estimation, signals are injected at random times inside the off-source window, but always with fixed antenna factors and time delay that correspond to the event.


## Running the analyses
Analyses are split into several jobs that are submitted using Condor. PySTAMPAS provides functions to set up a Condor DAG from a given parameter file, that can then be submitted to the computing grid.

### Background estimation
We will start with background estimation, i.e estimating the rate of background triggers due to noise in the detectors. For that, we will use the off-source window and the parameters file `bkg`.

The analysis is split into two steps, STAGE 1 and STAGE 2. The first stage consists in running a clustering algorithm over time-frequency maps of single detector data to extract clusters of pixels that will form candidate GW events.

You can set up the dag for STAGE 1 with the following command:
```
stampas --dag_stage1 --paramsFile params/bkg.yml
```
The file `dag/BKG/windows-H1L1.txt` contains the list of windows that will be analyzed. You can check that the on-source window is not excluded in this list. In this example, 175 windows have been generated, corresponding to 3.32 days of data.

You can now submit the dag to Condor:
```
condor_submit_dag dag/BKG/pystampas_stage1.dag
```
The progression of the dag can be monitored via the file `dag/BKG/pystampas_stage1.dag.dagman.out`.
The output of STAGE 1 is a list of clusters that have been extracted from the time-frequency maps of H1 and L1 data (they are stored in `stage1/clusters/`).

The next step, STAGE 2, consists in cross-correlating these clusters with the data from the other detector to build coherent triggers.
In order to exclude any potential coherent GW signal, the data will be time-shifted. This also allows to artificially increase the amount of background estimated. In this example, 10 time shifts will be performed so that the total background livetime is increased to 33.2 days.

Set up the dag for STAGE 2 with
```
stampas --dag_stage2 --paramsFile params/bkg_targeted.yml
```
and run it:
```
condor_submit_dag dag/BKG/pystampas_stage2.dag
```
The output is a list of coherent triggers that can be found in `stage2/triggers`.
#### Post-processing

The following script merges the triggers and compute the false-alarm rate (FAR) as a function of the detection statistic:
```
./postprocessing/run_background_postprocessing.py params/bkg.yml 
```
It takes the path to the parameters file used for the search as an argument. The list of triggers, FAR curve and several diagnostic plots are placed in an HTML page placed in your `public_html/` directory.


### Efficiency estimation (injections)
We can estimate the efficiency of the search and set upper limits on the GW energy emitted (or other parameters such as hrss, distance...) by injecting simulated GW signals in the data and study their recovery.

The relevant parameters file for this analysis is `params/inj.yml`. Like the others, it is already configured to run this tutorial so it does not have to be modified. 
The file `params/waveforms.yml` contains the list of waveforms to be injected and the amplitude factors to use. You can uncomment the lines corresponding to the waveforms you want to inject, for example adiA.

Set up and submit the dag:
```
stampas --dag_inj --paramsFile params/inj.yml
condor_submit_dag dag/INJ/pystampas_inj.dag
```
For each waveform and each amplitude factors, 100 injections are performed at random times in the off-source window. The data are then analyzed the same way they are for background and zero-lag, and a list of triggers overlapping each injection is produced in `inj/`.

#### Post-processing
The post-processing consists in trying to associate each injection with a trigger, and compute the fraction of recovered injections for each amplitude factor.

An injection is considered to be recovered if a trigger is present within its time and frequency boundaries, and if this trigger has a detection statistic larger than a given threshold. To fix a threshold, use the results from the background estimation.

Run the post-processing script:
```
./postprocessing/run_inj_postprocessing.py params/inj_targeted.yml --threshold 3.5
```
HTML pages will be generated that contain efficiency curves and diagnostic plots for each waveform.

### On-source analysis

Once the background and the efficiency of the search have been estimated using the off-source window, we can analyze the on-source window to search for an actual GW signal.
Contrary to all-sky/all-time searches, where we analyze all the data available in a given run, here the data analyzed in the on-source window are different than the off-source window.
Hence, it is recommended to run the on-source analysis in a different project in order not to mix the data.

```
stampas --new_project SGR1935+2154_onsource
```

For the on-source analysis, we will only run the zero-lag part of the search. Copy the parameter files from this directory:
```
cp -r /home/adrian.macquet/test_pystampas/tutorial_targeted_onsource/params ./
```
We will use the file *zerolag.yml* that is already configured for this tutorial.
Set up and submit the STAGE1 dag as usual. It should be fast as there is only one window to analyze.
```
stampas --dag_stage1 --paramsFile params/zerolag.yml
condor_submit_dag dag/BKG/pystampas_stage1.dag
```

Once it is done, do the same for STAGE2:
```
stampas --dag_stage2 --paramsFile params/zerolag.yml
condor_submit_dag dag/BKG/pystampas_stage2.dag
```

Finally, run the postprocessing script.
```
./run_zerolag_postprocessing params/zerolag.yml 1640 xx --bkg_report_dir path_to_offsource_project/report/bkg
```
We indicate the observing time of 1640 s as well as the background livetime of 2870000 s. The path to the report directory of the background study allows to compute the FAR of triggers found in the on-source window.





