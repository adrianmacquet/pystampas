
# Description of parameters
## Introduction 

PySTAMPAS can be configured to run a specific analysis using parameter files. These files are written in the YAML format, and they are parsed as python dictionaries by the pipeline.

A lot of parameters can be specified and modified in a parameter file. Some of them are mandatory - the pipeline will output an error if they are not correctly defined, and some are optional. 

## Configuration files
Configuration files are stored in the main PySTAMPAS repository, in the *config* subfolder. These files contain pieces of information that are not supposed to change from one project to another, and therefore there should not be modified often (or at all).

For the moment, the only relevant configuration file is `ifo.yml`. It contains the localization and geometry of the detectors in order to compute antenna factors and time delay.


## Parameter files

Parameters that are specific to each project and should be customized by the user are stored in parameter files in the *params* subfolder. Contrary to configuration files, these are copied in a project directory when it is created and should be modified from there (and not directly from the PySTAMPAS repository). 

A few templates of parameter files are defined that correspond to different pieces of the analysis:
* bkg.yml - parameters for a background analysis;
* zerolag.yml - parameters for zero-lag analysis;
* inj.yml - parameters for an injection campaign;
* waveforms.yml - list of waveforms and amplitude factors to inject during an injection campaign.
* burstegard.yml - parameters specific to the *burstegard* clustering algorithm;
* seedless.yml - parameter for seedless clustering;
* frequencies_notched.txt - list of frequency bins to notch.

These files are templates intended to guide the user through the many fields that can be customized. It is also possible not to use them and create a custom parameter file. When parsing parameters, all fields are checked for missing or inconsistent values, and an error is raised in such case. Besides, in order to decrease the risk of misunderstanding, we avoid using default value for parameters when they are not defined and require the user to explicitly define all required fields in the parameters file.

### Main parameter file
The main commands of the pipeline - that are used to set up and run the analyses (e.g `stampas --dag_stage1`, `stampas --job_inj`, etc) - take as an argument the path to a parameter file that should contain all information needed to run the analysis. Templates for such files are for example `bkg.yml`, `inj.yml`, and `zerolag.yml`. Depending of the type of analysis (background estimation, injections...), different fields are required, but most of them are common to all types of analyses. In the following we give a description of them, section by section.

#### Analysis configuration
*Mandatory fields:*
* START [float]: GPS start time of analysis
* STOP  [float]: GPS end time of analysis
* RUN   [str]: Name of the run corresponding to these times
* IFOS  [str]: Detector network to use(currently supported H1, L1 , and V1, exampple: [H1, L1])

* MAP_DUR [float]: duration of a window (s);
* OVERLAP [float]: overlap between windows (s);
* WINDOWS_FILE [str]: path to file where windows will be written and read;
* SEGMENTS_FILE [str]: path to file containing analysis segments (usually *segments/segments-XX.txt*).

*Optional fields*
* EXCLUDE_SEGMENTS: list of segments to exclude from the analysis (for example the on-source window for targeted searches).
* SEGMENTS_FILE is optional only in the case of a Monte Carlo study. In this case, a continuous data segment will be assumed by default.


#### DAG
Paths to Condor files:
* HTML_DIR [str]: path to HTML report pages 
* DAG_DIR  [str]: path to the directory containing condor-related files (.sub, .dag, windows and jobs...)
* DAG_FILE_PREPROC [str]: name of preproc dag file
* DAG_FILE_STAGE1 [str]: name of STAGE1 dag file
* DAG_FILE_STAGE2_BKG [str]: name of STAGE2 dag file for background estimation
* DAG_FILE_STAGE2_ZEROLAG [str]: name of STAGE2 dag file for zero-lag
* DAG_FILE_INJ [str]: name of INJ dag file

Output of pre-processing (PREPROC dag):
* SAVE_FTMAPS     : true     # Save preproc files (set true if not doing preproc on-the-fky)   
* PREPROC_DIR     : onthefly # Path to preproc files (use "onthefly" to run preproc on-the-fly)
* SAVE_FTMAPS_PNG : true     # Save png image of ft-maps
* SAVE_PSD        : false    # Save PSD file for each window
* PSD_DIR         : psds     # Path to PSD files

Output of stage 1:
* SAVE_CLUSTERS : true 
* CLUSTERS_DIR        : stage1/clusters # Output directory of STAGE1 jobs
* MERGED_CLUSTERS_DIR : stage1/results  # Output directory of merged results for STAGE1 
* STAGE1_REPORT_DIR   : report/stage1   # Report directory for STAGE1

Output of stage 2:
* SAVE_TRIGGERS : true 
* TRIGGERS_DIR        : stage2/triggers # Output directory of STAGE2 jobs
* MERGED_TRIGGERS_DIR : stage2/results  # Output directory of merged triggers
* STAGE2_REPORT_DIR   : report/bkg      # Report directory for STAGE2

Output of injections (INJ dag):
* INJ_DIR [str]: path to output directory for INJ dag
* INJ_REPORT_DIR      : report/inj        # Report directory for efficiency estima

The following fields configure the size of Condor jobs:
 * JOB_SIZE_PREPROC [int]:   number of windows processed by a single PREPROC job 
* JOB_SIZE_STAGE1 [int]:  number of windows processde by a single STAGE1 job
* N_CLUSTER_JOB [int]:   number of clusters processed per STAGE2 job
* N_LAG_JOB [int]: number of lags performed per STAGE2 job
* JOB_SIZE [int]: number of injections per INJ job (only for INJ dag).

### PRE-PROCESSING
* SAMPLE_RATE [float]: sample frequency of time series (Hz) (they will be downsampled to this value).;
* DO_MC \[true/false\]: do Monte Carlo analysis (true) or real data analysis (false)
* DO_HP \[true/false\]: apply high pass filter to the time series or not;
* HP_FREQ \[float\]: frequency cutoff of high pass filter;
* DO_GATING \[true/false\]: apply gating to time series (remove short glitches);
* GATING_THRESHOLD \[float\]: threshold on relative glitch amplitude to trigger gating;
* DO_FREQUENCY_NOTCH \[true/false\]: mask frequency bins that correspond to spectral lines;
* FREQUENCY_NOTCH_FILE \[str\]: path to file containing frequency bins to mask (usually *params/frequencies_notched.txt*);
* FIND_LINES \[true/false\]: analyse spectrograms to find problematic frequency bins (do not use in final processing)
* USE_OPEN_DATA  \[true/false\]: use open data from GWOSC instead of reading frames
* RUN_PARAMS_FILE [str]: Path to run config file (that contains channel and frame names)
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

#### STAGE 1
Parameters relative to stage 1 (clustering on single-detector ft-maps):

* CLUSTERING_ALGORITHM [str]: name of clustering algorithm to use ("burstegard/seedless");
* CLUSTER_PARAMS_FILE [str]: path to clustering parameters file (e.g*params/burstegard.yml*);

Parameters for the clustering algorithm are defined in a specific file. They are described in the documentation about clustering.

#### STAGE 2

* CLUSTER_LIST [str]: path to file containing the list of clusters for each detector (for background/zero-lag only);
* SEARCH [str]: type of search ("all-sky" / "targeted")
* USE_POLARIZED_FILTER [true/false]: use a polarized filter function to recover signal (recommended to keep true);

* N_SKY_POSITIONS [int]: number of sky positions/polarizations to test (for all-sky search only);

* RA [float]: right ascension (hrs)
* DEC [float] : declination (deg)
* FIXED_T0 [float]: GPS time of the event targeted
* IOTA [float]: inclination angle of the source (rad)
* PSI [float]: polarization angle of the source (rad)

* DETECTION_STATISTIC [str]: primary detection statistic used to rank triggers ("p_lambda" / "L_lambda" / "SNR_gamma")
**Note:** p_lambda is the detection statistic described in the PySTAMPAS method paper, but other have been developed since.
* SAVE_THR [float]: threshold on the detection statistic to save triggers (triggers below this threshold are dismissed to save disk space);
* COHERENT_FTMAPS
  * SAVE [true/false]: save tf-maps of loudest triggers (useful for follow-up);
  * PLAMBDA_THR [float]: threshold on the detection statistic to save tf-maps;
  * SAVE_DIR [str]: path to tf-maps output directory.

* DO_ZEROLAG [true/false]: do zero-lag search or background estimation;
**Note:** if DO_ZEROLAG is true, the fields below are irrelevant.
* DO_MINILAGS [true/false]: do minilags (increase background lifetime by shifting tf-maps circularly)
* MINILAG_DT [float]:  amount of time between mini-lags (s)
**Example:** if MAP_DUR is 512s and MINILAG_DT is 128s, then 4 mini-lags will be performed for each lag, multiplying the background lifetime by 4. 
* START_LAG [int]: offset taken for time shifts (in #windows). Take at least 2.
* N_LAGS [int]: number of time shifts (big lags) to perform.

#### Injections
They are specific to *inj.yml*.

* DO_INJ \[true/false\]: do injections (keep true for injection dag)
* DO_OFFSET \[true/false\]: inject in time-shifted data
* WAVEFORM_LIST [str]: path to waveforms file (list of waveforms and amplitude factors to inject)
* INJ:
  * TIMES \[str\]: injection times ("random" or path to a file containing GPS times)
  * N_INJ \[int\]: number of injections done per waveform and amplitude factor
  * RA \[str/float\] : right ascension of injections ("random" or value in hours)
  * DEC \[str/float\] : declination of injections ("random" or value in degrees)
  * IOTA \[str/float\] : inclination of injections ("random" or value in radians)
  * PSI \[str/float\] : polarization angle of injections ("random" or value in radians)
  * MAX_DURATION \[float\]: duration of the longest waveform (s)



