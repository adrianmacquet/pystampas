# Project example
This directory contains an example of a project for PySTAMPAS. It consists in analyzing one day of O3 data from H1 and L1.

### Generate analysis segments
```
stampas --generate_segments O3 C01 --detectors H1 L1 V1
```
A file containing the segments is created in _segments/segments-H1L1.txt_

### Check / edit parameters file

Parameters for background estimation and zero-lag are defined in _params/bkg.yml_. There is no need to modify anything for this simple study. A description of the different parameters can be found in the wiki pages.

### Set up and run background estimation
#### Stage 1
The analysis is separated between two stages. First, set up the Condor dag for stage 1 with the detectors network desired:
```
stampas --dag_stage1 H1 L1
```
In _dag/BKG_, you will find the following files:
* windows-H1L1.txt contains the list of windows to be analyzed (512s long with 50% overlap);
* observing_time.txt contains the total livetime of the analysis (in seconds) and the number of windows;
* pystampas_stage1_H1L1.dag is the DAG file that will be passed to Condor.

Finally, submit the DAG file to condor to start the analysis:
```
condor_submit_dag dag/BKG/pystampas_stage1_H1L1.dag
```
The completion of the dag can be monitored via the file _dag/BKG/pystampas_stage1_H1L1.dag.dagman.out_. Since the amount of data analyzed is small, it should take only a few minutes to complete.

The output of this stage of the analysis is a list of clusters that have been extracted from single-detector time-frequency maps. They are stored in _stage1/clusters_. Run the following post-processing script to extract those cluster:

```
python postprocessing/merge_clusters.py stage1 H1
python postprocessing/merge_clusters.py stage1 L1
```
Files containing the list of clusters for each detector can be found in _stage1/results_. In addition, HTML pages that summarizes their characteristics are created in the _public_html_ directory.

#### Stage 2 with time-slides
In the second stage of the analysis, clusters from each detector are cross-correlated with data from the other detector to compute a coherent detection statistic. To estimate the distribution of background triggers, PySTAMPAS uses the time-slides method where the data streams from each detector are time-shifted with respect to the other.

The number of time-shifts to perform, as well as several other parameters, can be configured in _params/bkg.yml_. With the default parameters, 320 time-slides will be done.
Set up the analysis with
```
stampas --dag_stage2 H1 L1
```
New files have been created in _dag/BKG_:
* pystampas_stage2_H1L1.dag is the DAG file;
* livetime_H1L1.txt contains the simulated background livetime (here around 100 days).

Submit the dag to Condor:
```
condor_submit_dag dag/BKG/pystampas_stage1_H1L1.dag
```

