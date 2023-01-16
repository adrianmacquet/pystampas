# Data in PySTAMPAS
You can specify which type of data you want to analyze in the DATA_TYPE field of the parameters file. There are 4 types of data:

* private: LVK proprietary data, available e.g at CIT;
* public: public data from GWOSC, available online without restriction;
* local: custom data files located on a given directory, e.g data for mock data challenges;
* MC: simulated data consisting in random Gaussian noise following a  given PSD.

## Private data
To analyze data that are proprietary of LVK collaboration and available at CIT, you need to know which calibration, frames and channels to use.
First, set the field DATA_TYPE to *private* in the main parameters file, and define/customize the following field:
```
    RUN_PARAMS_FILE : params/run.yml  
    CALIBRATION:
      H1 : C01
      L1 : C01
```
The run parameters file should contains all information needed to retrieve the data, i.e the type of frames and channel for each detector and each calibration, with the following format:
```
    O3:
      H1:
        C01:
          SCIENCE_FLAG       : H1:DCS-ANALYSIS_READY_C01:1
          VETO_DEFINER_FILES : [burst/O3/H1L1V1-HOFT_C01_V1ONLINE_O3_BURST.xml]
          CAT     : [1, 4]
          FRAMES  : H1_HOFT_C01
          CHANNEL : H1:DCS-CALIB_STRAIN_CLEAN_C01
```
The file run.yml in the default params folder contains information that are up to date for O2 and O3 (the science flag, veto definer files and CAT fields are used to generate segments and are not relevant here.)
## Public data
The Gravitational Waves Open Science Center ([GWOSC](https://www.gw-openscience.org/)) provides public data from the main GW observatories. 

To use public data, just set the field DATA_TYPE to *public* in the parameters file, and the pipeline will automatically query the GWOSC database to get the data (no need to manage calibration, frames and channels). 

LVK data are usually made public a few months / years after the end of a run. Using public data is the preferred way to proceed if you want to analyze data from outside the collaboration, or analyze data from an old run.

## Local data

It is also possible to analyze custom data frames that are stored locally (for example for mock data challenges).  To do that, you need to know the path to the folder where the data files are stored, as well as the channel you want to read.

### Generate cache files
First, generate cache files that will tell the pipeline where the data are stored. You can use the `lal_cache` command for that. In the following example, we assume that the data are stored in `/home/florent.robinet/BurstBenchmark/` in gwf file with format `ifo_start_duration.gwf`. You can generate cache files for each detector by running:
```
lal_cache /home/florent.robinet/BurstBenchmark/H-H1*.gwf > H1.cache
lal_cache /home/florent.robinet/BurstBenchmark/H-H1*.gwf > L1.cache
lal_cache /home/florent.robinet/BurstBenchmark/H-H1*.gwf > V1.cache
```
**Note:** it sometimes happen that the 2 first lines of a cache file are identical. If it is the case, you need to edit it and remove one of them.

 ### Edit the parameters file
 You need tell the pipeline to use local data in the main parameters file (usually bkg.yml, inj.yml or zerolag.yml depending on the type of analysis to run). Set the field DATA_TYPE to *local*, and give the path to cache files and channels to use the following way:

     LOCAL_DATA:
      H1:
        CACHE_FILE : H1.cache
        CHANNEL    : H1:STRAIN_BURST_0
      L1:
        CACHE_FILE : L1.cache
        CHANNEL    : L1:STRAIN_BURST_0
      V1:
        CACHE_FILE : V1.cache
        CHANNEL    : V1:STRAIN_BURST_0
Do not forget to check that the list of segments you want to analyze corresponds to data that are actually available in the local repository.

## Monte Carlo data
To run a Monte Carlo simulation, i.e analyze simulated data containing randomly generated Gaussian noise, set DATA_TYPE to *MC*, and give the path to the PSD files to use for each detector the following way:

    PSD_FILES: 
      H1 : psd/O2_H1.dat
      L1 : psd/O2_L1.dat
      V1 : psd/O2_V1.dat


