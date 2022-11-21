# Windows
Here we describe how to manage windows in PySTAMPAS. A window is a segment of data that is typically ~500 s long. An data set is split into several windows that are processed independently. This allows to parallelize the analysis more easily: each job will read the list of windows and process only a subset of them.

## Automatic windows generation
The list of windows to be analyzed is written in a *windows file*. In most cases, for example when running an all-sky / all-time search, it is not convenient to create a windows file by hand. Given a list of analysis segments, PySTAMPAS can automatically generate a list of windows with the specified duration and overlap. The parameters that control this feature are the following:

* SEGMENTS_FILE: path to a file containing the list of analysis segments. Examples of such files can be found in `pystampas/runs/` directory.
* WINDOWS_FILE: path to the file where analysis windows will be written. In this case, this is an output file.
* MAP_DUR: duration of each window (in seconds).
* OVERLAP: overlap between each window (in seconds).

The windows file will be created when setting up an analysis, for example with the commands `stampas --dag_preproc`, `stampas --dag_stage1`, or `stampas --dag_inj`. Note that `stampas --dag_stage2` will not create a new windows file, but read the one created during stage 1.

All windows created have the duration specified in MAP_DUR: if some time remains at the end of an analysis segment that cannot be fit into a window, it will not be analyzed. Thus, a small fraction of data may be lost. The amount (typically lower than 0.1%) is indicated when creating the windows file.

## Custom windows
In some cases, one does not want to generate windows automatically, but to define exactly what are the windows to be analyzed (for example for targeted searches). PySTAMPAS allows to use custom windows files, which should be text files with the following format:
```
1185580818 1185581318
1185581318 1185581818
...
``` 
To use a custom windows file instead of generating one automatically, use the `--windowsFile` flag when setting up an analysis:
```
stampas --dag_stage1 --paramsFile params/bkg.yml --windowsFile my_windows_file.txt
```
or
```
stampas --dag_inj --paramsFile params/inj.yml --windowsFile my_windows_file.txt
```
### Different windows list for each detector
In very specific cases, one could want to use different windows lists for each detector. To do this, one can turn the flag GENERATE_WINDOWS_FROM_SEGMENTS to False in the parameters file, and specify the different windows files the following way:
```
GENERATE_WINDOWS_FROM_SEGMENTS: false
WINDOWS_FILE:
  H1: my_windows_file_H1.txt 
  L1: my_windows_file_L1.txt
```
Note that the two files must contain the same number of windows, and with the same duration.
When the pipeline has to process window *i*, it will actually use the times corresponding to the *ith* window in the file `my_windows_file_H1.txt` for detector H1, and in the file `my_windows_file_L1.txt` for detector L1. These times may be different but the data will be treated as coincident.

## Source code

Functions that manage windows are implemented in the module `windows.py`. They are mostly used by the *dag* and *jobs* functions in `stage1.py`, `stage2.py` and `injections.py`.
