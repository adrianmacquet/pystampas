
# Single-detector search tutorial

## Motivation
An interesting astrophysical event may happen at a time during which only one detector is observing. Since PySTAMPAS relies on cross-correlation, it needs in theory at least two detectors to perform a search. Yet it is possible to perform a single-detector search by using the auto-power instead of the cross-power, at the cost of a reduced sensitivity.

**Since it is not possible to introduce a time shift for a single-detector search, we need an off-source window to estimate the background. Hence it is only possible to perform targeted single-detector searches.**

## Workflow

To perform a single-detector search, we simply run the first stage of the analysis (clustering on single-detector ft-maps) and drop the second stage (cross-correlation).


As usual, create a directory for a new project:
```
stampas --new_project my_project_name
```
### Background estimation
Set up the analysis the same way than for a regular targeted search (edit parameter files, get segments...). Only the parameters relevant for STAGE1 should be used (parameters relative to STAGE2 are irrelevant here).

* Set up a STAGE1 dag for the off-source window and submit it to Condor.

```
stampas --dag_stage1 --paramsFile params/bkg.yml
```
* Run the post-processing script dedicated to single-detector background estimation:
```
python postprocessing/run_background_single_det_postprocessing.py params/bkg.yml $t_obs
```
where $t_obs is the total observing time in the off-source window. The script will produce HTML report pages with the FAR distribution of triggers ranked by their **auto-power statistic $\Lambda$:**
$\Lambda = \frac{1}{N}\sum_{t;f} |y(t;f)|^2$
with N the number of pixels in the cluster.

### Efficiency estimation
Edit the parameter file params/inj.yml at your convenience (ignore parameters related to STAGE2) and run the following command to set up the dag:

```
stampas --dag_inj_single_det --paramsFile params/inj.yml
```
Finally, run the post-processing script:
```
python postprocessing/run_injections_single_det_postprocessing.py params/inj.yml $threshold
```
with $threshold the threshold on $\Lambda$ to consider an injection recovered.



