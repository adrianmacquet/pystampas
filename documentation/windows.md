# Windows
To perform a long-duration search, we typically split the data set we want to analyze into smaller windows of duration ~500 s. Each window is then processed independently, allowing to easily parallelize the analysis. Here we describe how PySTAMPAS deals with windows in practice.

## Windows file

The list of windows to process is stored in a *windows file* (it is often called *job file* by other pipelines). It is a simple text file that contains the start and end GPS time of each window, e.g:
```
1185580818 1185581318
1185581318 1185581818
```
The windows file is a required input for Condor jobs, and its path must be defined in the main parameters file under the field WINDOWS_FILE.

## Automatic windows generation
In most cases, for example when running an all-sky / all-time search, it is not convenient to create a windows file by hand. Given a list of analysis segments, PySTAMPAS can automatically generate a list of windows with the specified duration and overlap. The parameters that control this feature are the following:

* SEGMENTS_FILE : path to a file containing the list of analysis segments. Examples of such files can be found in `pystampas/runs/`.
* WINDOWS_FILE  : path to the file where analysis windows will be written. In this case, this is an output file.
* MAP_DUR       : duration of each window (in seconds).
* OVERLAP       : overlap between each window (in seconds).

The windows file will be created when setting up an analysis, for example with the commands `stampas --dag_preproc`, `stampas --dag_stage1`, or `stampas --dag_inj`. Note that `stampas --dag_stage2` will not create a new windows file, but read the one created during stage 1.

All windows created have the duration specified in MAP_DUR. If some time remains at the end of an analysis segment that cannot be fit into a window, it will not be analyzed. Thus, a small fraction of data may be lost. The amount (typically lower than 0.1%) is indicated when creating the windows file.

## Custom windows
In some cases, one does not want to generate windows automatically, but to define exactly what are the windows to be analyzed (for example for targeted searches). PySTAMPAS allows to use custom windows files. To do so, one should specify the path to a windows flag after the flag `--windowsFile` when setting up an analysis, for example:
```
stampas --dag_stage1 --paramsFile params/bkg.yml --windowsFile my_windows_file.txt
```
or
```
stampas --dag_inj --paramsFile params/inj.yml --windowsFile my_windows_file.txt
```

Note that in this case, there is no check that all windows have the same duration, or that windows correspond to available time segments.

### Different windows list for each detector
It is also possible to use a different windows file for each detector. To do this, one can turn the flag GENERATE_WINDOWS_FROM_SEGMENTS to False in the parameters file, and specify the different windows files the following way:
```
GENERATE_WINDOWS_FROM_SEGMENTS: false
WINDOWS_FILE:
  H1: my_windows_file_H1.txt 
  L1: my_windows_file_L1.txt
```
Note that the two files must contain the same number of windows, and with the same duration.
When the pipeline has to process window *i*, it will actually use the times corresponding to the *ith* window in the file `my_windows_file_H1.txt` for detector H1, and in the file `my_windows_file_L1.txt` for detector L1. These times may be different but the data will be treated as coincident.

This feature has been implemented to perform a targeted search around two separate events, assuming the GW emission mechanism was the same for the two events, while only one detector was observing at the time. Hence it corresponds to a very specific case and is not relevant for standard analyses. 

## Source code

Functions that manage windows are implemented in the module `windows.py`. They are mostly used by the *dag* and *jobs* functions in `stage1.py`, `stage2.py` and `injections.py`.
