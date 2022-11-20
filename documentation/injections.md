# Injections

An injection campaign consists in injecting waveforms (simulated signals) in the data with different amplitude and counting how many how them are recovered. Hence, for a given waveform, we can estimate the detection efficiency as a function of the amplitude (or equivalently hrss / distance / energy).

## Input files

Within a standard project directory, for example created using
```
stampas --new_project my_injections_project
```
### Main parameters file
This is the parameters file that will be given as an input for each job. It should contains all the information required to analyze the data (pre-processing, PSD estimation, clustering, etc), as well as specific fields to tell the pipeline how to perform the injections. They are the following:

* DO_INJ: set to True to indicate we are going to inject signals in the data.
* DO_OFFSET: in order not to inject in coincident data, one can set this field to True: the time series between each detectors will be shifted by one window.
* WAVEFORM_LIST: path to the file that contains the list of waveforms to inject (described below).
* INJ: parameters for injections. They consist in sky location, polarization, starting time, etc,
	* TIMES: starting time of each injection. Either use a fixed GPS value, or use the keyword *random* to generate random starting time within the data that will be analyzed.
	* N_INJ: the number of injections to perform for a given waveform and amplitude factor. It should be high enough to be able to estimate the detection efficiency (typically 100).
	* RA, DEC, IOTA, and PSI: sky localization, polarization and inclination of the source. As TIMES, all these can be fixed numbers or *random* (see section below to learn how random parameters are generated).
	* MAX_DURATION: maximal duration of an injected signal. This is needed to avoid injecting too close to the end of an analysis segment.

The remaining parameters are common to all types of analyses, they are described more extensively in a dedicated documentation file. The file `params/inj.yml` contains a template of parameters for an injection campaign.

### Waveforms file
This file should contain the list of waveforms and amplitude factors to inject (more about waveforms and amplitude factors can be found in *waveforms.md*). It is a YAML file with the following structure:
* Keys are waveforms' name, e.g *adiA*.
* Values are either:
	* a list of amplitude factors, e.g [0.01, 0.1, 1, 10],
	* a dictionary of the form {LOW: 0.01, HIGH: 10, N: 3}. In this case N amplitude factors will be generated automatically, logarithmically spaced between LOW and HIGH.

Several templates of waveforms file are present in the `params/` directory, e.g *waveforms_O3.yml*, *waveforms_O2.yml*. This is because depending of the sensitivity of the detectors, it may be necessary to tune the amplitude factors. 



* Waveforms and amplitude factors are defined in `params/waveforms.yml`.
* For each waveform and each amplitude factor, N_INJ (e.g 100) injections are done with random parameters.
* For a given amplitude factor, the efficiency is the ratio of recovered injections to N_INJ.
* Efficiency as function of amplitude is fitted to get value at 50% efficiency. Amplitude is translated into hrss and/or distance to get hrss@50% / distance@50%.

## Workflow of an injection campaign

### DAG generation
Once input files are set up, the DAG file can be generated with
```
stampas --dag_inj --paramsFile params/inj.yml
```
The main parameter file should be given as an argument to this command. The following actions will be performed:
* Read the parameters file.
* Read the waveforms file.
* Generate a list of analysis windows according to the settings required, or read a custom windows file (see page dedicated to windows for more detail).
* Generate a list of parameters for each injection: starting time, sky position, polarization... that is saved in *injection_parameters.txt*. That file contains N_INJ rows.
* Split the whole campaign into jobs. One job will perform a given number of injections for a given waveform and amplitude factor.
* Write the *.dag* file to be submitted to Condor. 

### How are injections parameters generated?

Injection parameters are the starting time, right ascension (RA), declination (DEC), inclination (IOTA), and polarization angle (PSI). In the configuration file `params/inj.yml`, it is possible to set these parameters to a fixed value (e.g for a targeted search) or to "random".

Parameters are generated when the DAG file is created (by the `stampas --dag_inj` command). N_INJ values are generated and stored into the file `dag/INJ/injection_parameters.txt`.

Random parameters are generated with the following probability distributions:
* Starting times: uniform along the segments analyzed (an injection cannot fall outside an analysis segment.)
* RA: uniform between 0 and 2 pi.
* DEC: cos(DEC) is uniform between -1 and 1.
* IOTA: cos(IOTA) is uniform between -1 and 1.
* PSI: uniform between 0 and 2 pi

### Injection job

One injection job performs several injections. For a given injection, the workflow is the following:
* Get the waveform and amplitude factor to inject.
* Get the number of the injection (e.g injection 94/100).
* Read the file *injection_parameters.txt* and get the parameters corresponding to this number.
* Instanciate an *Injection* object that contains all these parameters.
* Identify the windows that overlap with the injection time. It is possible that a signal is split between several windows, and each window is analyzed independently. 
* For each window that overlap the signal:
	* Get the time domain data s(t) in each detector.
	* Compute the detectors' response h(t) to the injection (depends on the source's parameters and orientation and location of the detectors): antenna factors and delay of arrival of the signal w.r.t the center of the Earth.
	* Inject the response h(t) into the time series s(t) in each detector (taking the time delay into account). If the time indices do not correspond, the signal is interpolated. If part of the signal is outside the window, it is cut.
	* Analyze the window the standard way: pre-processing, clustering, and cross-correlation.
* Save all triggers extracted  for this injection in a file (e.g `inj/adiA/0.1/triggers_94.npy`) for the injection number 94.

### Computation of detection efficiency
The following postprocessing script analyzes the output of the injections dag and computes the detection efficiency for each waveform (and many other diagnostic plots):
```
./postprocessing/run_injections_postprocessing.py params/inj.yml --threshold 10
```
It takes as an argument the main parameters file, and a threshold on the detection statistic to consider an injection recovered. It is also possible to use post-processing vetos. See the page dedicated to vetos for more detail.

Its workflow is the following:
* All triggers extracted for a given waveform and amplitude factor are merged.
* Each injection is matched with one and only one trigger:
  * Triggers that overlap the time and frequency boundaries of the injected signal are associated with it.
  * When several triggers are associated with the same injection, the one with the largest detection statistic is kept.
  * Post-processing vetos can be applied to triggers at this stage. 
  * When there is no trigger for an injection, a dummy "null trigger" with zero significance is associated with it.
* For each waveform and amplitude factor, the detection efficiency is computed as the ratio of recovered injections over N_INJ by the script.
	* An injection is considered to be recovered if it has a trigger associated with detection statistic higher than the threshold.
 * Detection efficiency as a function of amplitude factors (converted into hrss and distance) is fitted to get hrss/distance at 50%  / 90 %efficiency.
* Several diagnostic plots are generated to study the distribution of recovered/missed signals.

The final results can be visualized in HTML pages generated by the script.

