# Waveforms
This document explains how waveforms  are managed in PySTAMPAS.

## General purpose
A waveform is a model of GW signal that consists of two time series representing the two polarization modes + and x. In PySTAMPAS, waveforms are typically injected in the data to estimate the ability of a given search to recover a type of GW signal.

Computing the response h(t) of a given GW detector to a given waveform,requires to know the sky location of the source, its orientation and inclination, and the position and orientation of the detector's arms. This is implemented in PySTAMPAS by the method `generate_time_series` of the class `Injection`, in`injections.py`. More details about the geometry can be found in [The Geometry of Gravitational Wave detection](https://dcc.ligo.org/public/0106/T1300666/003/Whelan_geometry.pdf), by J. T. Whelan.

## Waveforms in PySTAMPAS

Waveforms are stored in the `waveforms/` directory. Each available waveform is described by a YAML file that contains basic information about it: duration, frequency range, where to find/generate the data, etc. The actual time series of h+(t) and hx(t) are either stored in an ASCII file (for astrophysical waveforms) or generated on the fly (for adhoc waveforms such as sine Gaussian, etc).

### Waveform parameter files
Each waveform YAML file (e.g `waveforms/adiA.yml`) contains the following fields:

**Mandatory fields:**
* DURATION: duration of the signal (in seconds).
* FS: sampling frequency of the time series (in Hertz, usually 4096 Hz).
* FMIN and FMAX: minimal and maximal frequency of the signal.
* HRSS: total root summed squared amplitude of the signal (standard definition of hrss).
* TYPE: either 'file' or 'onthefly'. Indicates whether the actual time series are stored in a file or have to be generated on the fly by the pipeline.
*If TYPE is 'file':*
	* DATA: path to the file containing the actual time series (most of them are stored in the `data/` subdirectory.
	
	*if TYPE is 'onthefly':*
	* FAMILY: the type of signal to generate (sine Gaussian, damped sine, etc).
	* PARAMETERS: parameters of the signal to generate. For example a sine Gaussian needs an amplitude h0, central frequency h0 and characteristic time tau. 	

**Optional fields:**
* DISTANCE: the nominal distance of the signal (in Mpc).
* ENERGY: the nominal energy of the signal (in solar masses).

### Injecting a waveform
It is possible to perform a single injection in data to get a sense of what a waveform looks like with the `build_ftmap` command, for example:
```
stampas --build_ftmap H1 1185580818 1185581218 params/inj.yml --wvf adiA --alpha 1
```
The arguments needed are the name of the detector, start and end times, a valid parameters file, the name of the waveform and an amplitude factor (alpha). 
* The name of the waveform should be the name of its parameters file, without the *.yml* extension. 
* The alpha factor allows to modulate the amplitude of a waveform: the time series hp(t) and hx(t) are multiplied by the **square root** of alpha.

### Adding a new waveform
It is possible to add new waveforms in the bank available in PySTAMPAS. To do so:
* create a YAML parameters file in `waveforms/` for the waveform, with all the mandatory fields listed above filled.
If it is a *file* injection:
	* Add an ASCII file containing the h+(t) and hx(t) time series in `waveforms/data`.
	* Give the path to this file in the DATA field of the parameters file.
If it is an *on the fly* injection:
	* Specify the type of ad hoc waveform in the field FAMILY (e.g 'sine damped').
	* Specify the parameters of the signal in the field PARAMETERS (e.g f0: 100, h0: 1e-20, tau: 50).
	* Check that this type of ad hoc signal is implemented in `pystampas/waveforms.py`



