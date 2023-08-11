This directory contains information and files relative to each specific observing run. For each run _Ox_, the following files are present:
* **waveforms_Ox.yml**: list of waveforms with amplitude factors tuned for this run;
* **frequencies_notched_Ox.txt**: suggested list of frequency bins to be notched for this run;
* **Ox.yml**: name of frames, channels, calibration, science flag, and veto definer files required to generate segments and retrieve data,
* **segments-ifo.txt**: segments file for a given detector (or intersected between several detectors)

* The purpose of each folder is to archive run related files. A project should not use directly these files. All input files used by a
* project should be located in the params/ folder 