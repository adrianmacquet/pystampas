# Data quality flags

Data Quality (DQ) flags correspond to known sources of instrumental or environmental noise that may affect the quality of the data. See <https://www.gw-openscience.org/techdetails/> for more details.

## Veto definer files

DQ flags are stored in "veto definer files" that contains the name, categories, and descriptions of a sample of flags that are relevant for a given search/run/calibration.

These files can be found at <https://git.ligo.org/detchar/veto-definitions>.

For example, the file `burst/O3/H1L1V1-HOFT_C01_V1ONLINE_O3_BURST.xml` contains flags that are useful for _burst_ searches in the O3 run with the C01 calibration.

However, these files do not contain the list of active segments for each flag. Those must be retrieved by querying the _dqsegdb_ database. The script _populate_vetos.py_ in `pystampas/scripts` directly queries the database and generates an HDF5 file that contains the list of flags defined in the original XML file with the corresponding active segments, under the form of a GWpy _DataQualityDict_. For example, to use this script, run

```
python populate_vetos.py burst/O3/H1L1V1-HOFT_C01_V1ONLINE_O3_BURST.xml --output vetos/burst_O3_C01_vetos.h5
```

Note that the directory `pystampas/vetos` already contain such files for burst analyses in O1, O2, and O3.

## Working with Data Quality flags

When analysis segments are generated with `generate_sements.py`, periods of time where CAT1 and CAT4 flags are active are removed (CAT1 indicates a critical issue with the instrument, and CAT4 correspond to hardware injections, so these segments should not be analyzed).

CAT2 and CAT3 DQ flags correspond to more minor issues, so they are not automatically removed from the analysis segments. However some of these flags may still affect the analysis by generating loud noise triggers. It is therefore useful to analyze the loudest background triggers and look for potential correlations with CAT2 and CAT3 flags. PySTAMPAS provides several tools to do that:

* `scripts/get_DQflags.py`: gives the list of flags that are active for a given detector at a given time.
* `postprocessing/analyze_DQflags.py`: matches DQflags with a list of clusters extracted during stage 1 and generates HTML pages to visualize the effect of each flag.
* `scripts/generate_veto_segments.py`: generates and saves the union of active segments for a list of DQ flags.

#### Analyze DQ flags

```plaintext
python3 postprocessing/analyze_DQflags.py params/bkg.yml ~/pystampas/vetos/H1L1V1-HOFT_C01_V1ONLINE_O3_BURST.h5
```

Arguments of the script:

* path to the parameter file used to generate clusters (usually _params/bkg.yml_);
* path to the HDF5 file that contains the list of active segments for each flag (stored as a GWpy _DataQualityDict_).

This script outputs HTML pages that display information about each flag: the total time during which it is active ("deadtime"), the number of clusters that overlap the flag's active time, and ft-maps of the loudest of these clusters.

**Select relevant DQflags:**

If one or several DQflags are associated with an excess of loud triggers, you may decide to remove them from the analysis. To do so, write the list of DQ flags to use for a given detector in a simple text file, then run the script `generate_veto_segments.py` to generate the union of active time segments for these flags:

```plaintext
python3 scripts/generate_veto_segments.py DQ_flags_H1.txt ~/pystampas/vetos/H1L1V1-HOFT_C01_V1ONLINE_O3_BURST.h5 vetoed_segments_H1.txt
```

Arguments of the script:

* Path to file containing the list of DQflags to use
* Path to HDF5 file containing vetos and segments
* Path to output segments file

Here is an example for the structure of the file DQ_flags_H1.txt:

> H1:DCH-POP_LOUD_GLITCHES:2
>
> H1:DCH-REALLY_CLOSE_EARTHQUAKE:1
>
> H1:DCH-WHISTLES_RF9:1
>
> H1:DCH-WHISTLES:2
>
> H1:DCH-PSL_FSS_BLRMS_GT0P3:1

**Remove triggers overlapping with DQ flags**

It is possible to remove triggers that overlap with a flagged segment in post-processing:
 
```plaintext
python3 postprocessing/run_background_postprocessing.py params/bkg.yml --DQflags H1 L1
```
The corresponding segments file should be named `DQflags/vetoed_segments_H1.txt` and`DQflags/vetoed_segments_L1.txt`. The same veto can be applied for injections and zero-lag post-processing.

