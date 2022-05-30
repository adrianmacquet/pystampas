# Description of parameters
## Introduction 
A lot of parameters can be specified and modified in order to run PySTAMPAS. To manage parameters, the pipeline uses the YAML format that allows to parse a set of key and values to a python dictionary.

Here is a guide to the different parameter files that can be found in PySTAMPAS.

## Configuration files
Configuration files are stored in the main PySTAMPAS repository, in the *config* subfolder. These files contain pieces of information that are not supposed to change from one project to another, and therefore there should not be modified often.

The two main configuration files are
* *ifo.yml*: contains information about the detectors' location and orientation that are used to compute the response functions. 
* *run.yml*: contains information about the data for each observing run (calibrations, channels, frames, science flags and veto definer files).

## Parameter files

Parameters that are specific to each project and should be tunecustomized by the user are stored in parameter files in the *params* subfolder. Contrary to configuration files, these are copied in a project directory when it is created and should be modified from there (and not directly from the PySTAMPAS repository). 

A few templates of parameter files are defined that correspond to different pieces of the analysis:
* bkg.yml - parameters for a background analysis;
* zerolag.yml - parameters for zero-lag analysis;
* inj.yml - parameters for an injection campaign;
* waveforms.yml - list of waveforms and amplitude factors to inject during an injection campaign.
* burstegard.yml - parameters specific to the *burstegard* clustering algorithm;
* seedless.yml - parameter for seedless clustering;
* frequencies_notched.txt - list of frequency bins to notch.

These files are templates intended to guide the user through the many fields that can be customized. It is also possible not to use them and create a custom parameter file. When parsing parameters, all fields are checked for missing or inconsistent values, and an error is raised in such case. Besides, in order to decrease the risk of misunderstanding, we avoid using default value for parameters when they are not defined and require the user to explicitely define all required fields in the parameters file.

### Standard analysis parameters
These are the parameters that will tell the program how to run the main part of the analysis, i.e pre-processing the data, building ft-maps, doing cross-correlation... Most of them are common to *bkg.yml*, *zerolag.yml*, and *inj.yml* with some specificities related to time-slides (for background) and injection parameters (for injections).

#### Configuration of the analysis
* START [float]: GPS start time of analysis
* STOP  [float]: GPS end time of analysis
* RUN   [str]: Name of the run corresponding to these times
* IFOS  [str]: Detector network to use(currently supported H1, L1 , and V1, exampple: [H1, L1])

* MAP_DUR [float]: duration of a window (s);
* OVERLAP [float]: overlap between windows (s);
* WINDOWS_FILE [str]: path to file where windows will be written and read;
* SEGMENTS_FILE [str]: path to file containing analysis segments (usually *segments/segments-XX.txt*);

#### Condor DAG and output directories

* HTML_DIR [str]: path to HTML report pages (usually in the user's public_html directory)
* DAG_DIR  [str]: path to the directory containing condor-related files (.sub, .dag, windows and jobs...)
* DAG_FILE_PREPROC [str]: name of preproc dag file
* DAG_FILE_STAGE1 [str]: name of STAGE1 dag file
* DAG_FILE_STAGE2_BKG [str]: name of STAGE2 dag file for background estimation
* DAG_FILE_STAGE2_ZEROLAG [str]: name of STAGE2 dag file for zero-lag
* DAG_FILE_INJ [str]: name of INJ dag file
* INJ_DIR [str]: path to output directory for INJ dag
* INJ_REPORT_DIR      : report/inj        # Report directory for efficiency estima
* TRIGGERS_DIR        : stage2/triggers # Output directory of STAGE2 jobs
* MERGED_TRIGGERS_DIR : stage2/results  # Output directory of merged triggers
* STAGE2_REPORT_DIR   : report/bkg # Report directory for STAGE2

Most of these fields can be left with their default value
# User advice: customize these value according to the amount of data to process
JOB_SIZE_PREPROC : 10   # Number of windows processed by a single PREPROC job (o
bsolete if preproc is done on the fly)
JOB_SIZE_STAGE1  : 1   # Number of windows processde by a single STAGE1 job
N_CLUSTER_JOB    : 1   # Number of clusters processed per STAGE2 job
N_LAG_JOB        : 10   # Number of lags performed per STAGE2 job


# User advice: leave these fields unchanged
SAVE_FTMAPS   : false    
PREPROC_DIR   : onthefly # 'onthefly' or directory 
SAVE_FTMAPS_PNG : false  # Save png image of ft-maps
SAVE_PSD : false
PSD_DIR  : psds

# User advice: leave these fields unchanged
CLUSTERS_DIR        : stage1/clusters # Output directory of STAGE1 jobs
MERGED_CLUSTERS_DIR : stage1/results  # Output directory of merged results for S
TAGE1 
STAGE1_REPORT_DIR   : report/stage1   # Report directory for STAGE1

# User advice : change output directories when doing zero-lag (to not mix output
 of zero-lag with background)
TRIGGERS_DIR        : stage2/triggers # Output directory of STAGE2 jobs
MERGED_TRIGGERS_DIR : stage2/results  # Output directory of merged triggers
STAGE2_REPORT_DIR   : report/bkg # Report directory for STAGE2


* SAMPLE_RATE [float]: sample frequency of time series (Hz) (they will be downsampled to this value).;
* DO_MC \[true/false\]: do Monte Carlo analysis (true) or real data analysis (false)
* DO_HP \[true/false\]: apply high pass filter to the time series or not;
* HP_FREQ \[float\]: frequency cutoff of high pass filter;
* DO_GATING \[true/false\]: apply gating to time series (remove short glitches);
* GATING_THRESHOLD \[float\]: threshold on relative glitch amplitude to trigger gating;
* DO_FREQUENCY_NOTCH \[true/false\]: mask frequency bins that correspond to spectral lines;
* FREQUENCY_NOTCH_FILE \[str\]: path to file containing frequency bins to mask (usually *params/frequencies_notched.txt*);
* FIND_LINES \[true/false\]: analyse spectrograms to find problematic frequency bins (do not use in final processing)

* Calibration \[str\]: calibration to use for each detector (for real data analysis)
* PSD_FILES \[str\]: path to PSD file to use for each detector to generate Gaussian noise (for Monte Carlo analysis)

* FMAX \[float\]: maximal frequency of tf-maps (Hz)
* FMIN \[float\]: minimal frequency of tf-maps (Hz)
* DELTA_F \[list of floats\]: list of frequency resolutions of tf-maps (Hz)
* DELTA_F \[list of floats\]: list of time resolutions of tf-maps (s)
**Note:** the behaviour of the pipeline has not been tested when df is not equal to 1/dt
* TIME_BUFFER \[int\]: number of time segments computed before and after each map (to ensure continuity between maps)

* PSD_ESTIMATION: 
  * METHOD \[str\]: PSD method to use ("mean" for time-average / "mmedian" for frequency median);
  * WINDOW \[int\]: length of the window used to compute PSD (pixels);

* SAVE_FTMAPS [true/false]: save tf-maps on disk or not;
* PREPROC_DIR [str]: path to tf-maps directory - **use "onthefly" to do pre-processing on the fly**;

* CLUSTERING_ALGORITHM [str]: name of clustering algorithm to use ("burstegard/seedless");
* CLUSTER_PARAMS_FILE [str]: path to clustering parameters file (e.g*params/burstegard.yml*);

* SAVE_CLUSTERS [true/false]: save clusters on the disk or not (always set true for a 2 stages analysis, can be set to false for INJ dag);
* CLUSTERS_DIR [str]: path to clusters output directory;

* CLUSTER_LIST [str]: path to file containing the list of clusters for each detector (for background/zero-lag only);
* SEARCH [str]: type of search ("all-sky" / "targeted")
* USE_POLARIZED_FILTER [true/false]: use a polarized filter function to recover signal (recommended to keep true);

* N_SKY_POSITIONS [int]: number of sky positions/polarizations to test (for all-sky search only);

**Specific to targeted search:**
* RA [float]: right ascension (hrs)
* DEC [float] : declination (deg)
* FIXED_T0 [float]: GPS time of the event targeted
* IOTA [float]: inclination angle of the source (rad)
* PSI [float]: polarization angle of the source (rad)

* DETECTION_STATISTIC [str]: primary detection statistic used to rank triggers ("p_lambda" / "L_lambda" / "SNR_gamma")
**Note:** p_lambda is the detection statistic described in the PySTAMPAS method paper, but other have been developed since.
* SAVE_TRIGGERS [true/false]: save triggers on disk (always keep true or you will not have results...)
* SAVE_THR [float]: threshold on the detection statistic to save triggers (triggers below this threshold are dismissed to save disk space);
* TRIGGERS_DIR [str]: path to triggers output directory;

* COHERENT_FTMAPS
  * SAVE [true/false]: save tf-maps of loudest triggers (useful for follow-up);
  * PLAMBDA_THR [float]: threshold on the detection statistic to save tf-maps;
  * SAVE_DIR [str]: path to tf-maps output directory.

 ### Parameters specific to background and zero-lag
 These fields are defined only in *bkg.yml* and are related to time-slides.
 
* JOB_SIZE_STAGE1: number of windows processed per stage 1 job
* N_CLUSTER_JOB: number of clusters processed per job for stage 2
* N_LAG_JOB : number of lags performed per job for stage 2

* DO_ZEROLAG [true/false]: do zero-lag search or background estimation;
**Note:** if DO_ZEROLAG is true, the other fields below are irrelevant.
* DO_MINILAGS [true/false]: do minilags (increase background lifetime by shifting tf-maps circularly)
* MINILAG_DT [float]:  amount of time between mini-lags (s)
**Example:** if MAP_DUR is 512s and MINILAG_DT is 128s, then 4 mini-lags will be performed for each lag, multiplying the background lifetime by 4. 
* START_LAG [int]: offset taken for time shifts (in #windows). Take at least 2.
* N_LAGS [int]: number of time shifts (big lags) to perform.

### Parameters specific to injections
They are specific to *inj.yml*.

* DO_INJ \[true/false\]: do injections (keep true for injection dag)
* INJ:
  * TIMES \[str\]: injection times ("random" or path to a file containing GPS times)
  * N_INJ \[int\]: number of injections done per waveform and amplitude factor
  * RA \[str/float\] : right ascension of injections ("random" or value in hours)
  * DEC \[str/float\] : declination of injections ("random" or value in degrees)
  * IOTA \[str/float\] : inclination of injections ("random" or value in radians)
  * PSI \[str/float\] : polarization angle of injections ("random" or value in radians)
  * MAX_DURATION \[float\]: duration of the longest waveform (s)
* INJ_DIR \[str\]: path to injections output directory
* JOB_SIZE \[int]: number of injections to perform per job.



