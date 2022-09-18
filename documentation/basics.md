# Quick tutorial
A quick tutorial with the basic commands and steps required to perform an analysis.
## 1 - Create project
```
stampas --new_project MyProjectName
```
## 2 - Generate analysis segments
```
./scripts/generate_segments.py RUN START STOP params/run.yml --ifos H1 L1 --calibration C01 C01 --outputFile segments.txt
```
## 3 - Set up parameter files
**Main fields to customize:**
* START : e.g 1185580818
* STOP  : e.g 1186790418
* RUN   :  e.g O3
* IFOS  :  detector network, e.g [H1, L1]
* HTML_DIR : path to your public html
*  DO_MC : true or false depending on what you want to do

## 4 - Set up and submit dags
### Stage 1
```
stampas --dag_stage1 --paramsFile params/bkg.yml
```
Output: *dag/BKG/pystampas_stage1.dag*
```
condor_submit_dag dag/BKG/pystampas_stage1.dag
```
### Stage 2 (background and zero-lag)
```
stampas --dag_stage2 --paramsFile params/bkg.yml

stampas --dag_stage2 --paramsFile params/zerolag.yml
```
Output: *dag/BKG/pystampas_stage2.dag* or  *dag/BKG/pystampas_stage2_zl.dag*
```
condor_submit_dag dag/BKG/pystampas_stage2.dag
```
**Advice:**
* Run STAGE2 dag after STAGE1 has finished.
* Avoid running zero-lag before having studied background distribution.
*  Use different parameter files for background and zerolag and check that the output directories are different. 

###  Injections
Edit *params/waveforms.yml* and uncomment the waveforms you want to inject.
```
stampas --dag_inj --paramsFile params/inj.yml
```
Output: *dag/INJ/pystampas_inj.dag* 
```
condor_submit_dag dag/INJ/pystampas_inj.dag
```
## 5 - Run post-processing
For each analysis, run the corresponding post-processing script with in argument the parameter file used by the dag. 
### Background
```
python postprocessing/run_background_postprocessing.py params/bkg.yml
```
### Zero-lag
```
python postprocessing/run_zerolag_postprocessing.py params/zerolag.yml
```
### Injections
Use the --threshold optional argument to place a threshold on the detection statistic to consider an injection recovered
```
python postprocessing/run_injections_postprocessing.py params/inj.yml --threshold 2.5
```

### Post-processing vetos
Vetos can be applied by passing optional arguments to the postprocessing scripts, e.g 
```
python postprocessing/run_background_postprocessing.py params/bkg.yml --SNRfrac 0.4
```
This will remove triggers with SNRfrac higher than 0.4.
