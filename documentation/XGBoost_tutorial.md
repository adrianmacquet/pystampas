# XGBoost / PySTAMPAS Tutorial
## Introduction
This is a tutorial desgined to demonstrate how PySTAMPAS can be run with XGBoost. 
XGBoost is used at the postprocessing level to train, evaluate and apply a machine learning, gradient-boost descion-tree, classifier. 
## Terminology and Basic Logic
- The **Project** embodies everything in the STAMPAS project directory initialized with ` $ stampas --new_project PROJECT_NAME `. 
    - This includes both Phase 1 and Phase 2, which themselves include 2 sets of Stage 1 and Stage 2 PySTAMPAS jobs. 
    - It is the root directory that will contain all of the files needed and generated during a PySTAMPAS/XGBoost project. 
- **Phase 1** encapsulates the steps neccesary to **train** an XGBoost Model. This includes:
    - Running PySTAMPAS (Stage 1 and 2, sans XGBoost) over a *subset* of the total time period that is being studied. 
        - This is needed to generate data to train the model. 
    - Running the XGBoost training script.
    - Analyzing the predicted performance of the model based on the generated HTML page. 
    - Re-running the training script, or running the SaveAndClean script if content with performance. 
- **Phase 2** encapsulates the **application** of the previously-trained XGBoost model from Phase 1. This includes:
    - Re-running Stage 1 of PySTAMPAS over the entire time period to be analyzed.
        - The previous Stage 1 dags (from Phase 1) are relocated during *SaveAndClean*. 
    - Running any/all the Stage 2 PySTAMPAS scripts (background, injections and zerolag postprocessing) *with* the name of the XGBoost model as an commandline arugment.   
    - This will apply the model, and add the ML performance to the associated PySTAMPAS postprocessing HTML page.   
- The **Classifier** is the machine learning *model* created in *Phase 1*. 
- The **Classifier Name** is the unique name that represents the model for a specific xgboost parameter configuration. 
    - Multiple **classifiers** can be created within a single **project**, as long as they are given a unique **classifier name** in the `xgb.yml` file. 
    - Re-running the training script with new xgboost parameters but without changing the **classifier name** will overwrite the previous classifier.
****NOTE**: <ins>Phase 1</ins> and <ins>Phase 2</ins> are different here than <ins>Stage 1</ins> and <ins>Stage 2</ins> in PySTAMPAS.* 

## Workflow Overview and Tutorial
### Phase 1 - Training Phase ###
- **Step 1** - PySTAMPAS parameter files:
    - Configure the `inj.yml`, `bkg.yml` parameter files as usual, *except* for the:
        - `START` and `STOP` fields: Choose a subset of the total time period being studied.
            - *For example: If entire project is 1 month, chose this to be the first two weeks.*
    - Configure the `waveforms.yml` parameter file with a <ins>subset</ins> of all the waveforms being used for the study.
        - *For example: If the entire project aims to study the signal recovery of 50 waveforms, use ~25 for Phase 1.*
- **Step 2** - Submit Phase 1 dags:
    - dag_stage1,
    - dag_inj, 
    - dag_stage2.
- **Step 3** - Run PySTAMPAS postprocessing:
    - Run `run_injections_postprocessing.py` and `run_background_postprocessing.py` postprocessing scripts **without** XGBoost option (run as PySTAMPAS default).
- **Step 4** - XGBoost parameter files:
    - Configure the `xgb.yml` parameter file for XGBoost Training. This includes:
        - Confirming the training period by changing the `START` and `STOP` feilds to match those in `inj.yml` and `bkg.yml`.
        - Saving the model with a **classifier name**.
            - *For example: `CLASSIFIER_NAME : O2_Clsf_3`.*
        - Modyfing the HTML directory path with your name and the name of the **project**.
        - Selecting which frequency data format for training best suits the projects needs. 
        - Selecting the waveforms desired for classifier training (the rest will be used for classifier evaluation)
            - *For example: If 25 waveforms were chosen for Phase 1, choose 11/25 for training and leave 14 for evaluation.*
            - *TIP: Choose waveforms for training that feauture common aspects of all the waveforms. Selecting waveforms that covers the range of frequencies covered by majority of waveforms is usually a good start.*
        - Consulting the *False Alarm Rate VS p_lambda* plot generated from `run_background_postprocessing.py` via the PySTAMPAS HTML page created to select a desired False Alarm Rate. This FAR is used for the classifier evaluation. 
- **Step 5** - Train the model:
    - Run the `run_xgboost_training.py` script. This will train and evaluate an xgboost classifier, and create an HTML summary page for review. 
- **Step 6** - Review model:
    - Read through the genereate HTML page for the classifier evaluation. Examine it's classification effciency via the generated plots. 
    - If unsatisfied with it's performance, repeat Steps 4 and 5 after making any changes to the `xgb.yml` parameter file. 
        **\*Note**, If you would like to save your previous model, update the **classifier name** field before running. Re-running the training script with the same classifier name will overite the previous model.
- **Step 7** - Prepare for Phase 2:
    - If satisfied with the XGBoost model and its performance, conclude Phase 1 by running `run_xgboost_SaveAndClean.py`. This will move all of the data pertaining to Phase 1 into a new directory within the project (root) directory. 

### Phase 2 - Application Phase ###
- **Step 8** - Update the parameter files for Phase 2:
    - Update the `START` and `STOP` fields in `inj.yml` and `bkg.yml` for the full study period.
    - Uncomment the rest of the waveforms in `waveforms.yml` for the full analysis. 
    - *Note, you may need to decrease the number of injections per waveform in `inj.yml` to keep the processing time reasonable. 
    - Configure `zerolag.yml` as you would for a standard project. Ensure that `START` and `STOP` are the same as `inj.yml` and `bkg.yml`.
- **Step 9** - Submit Phase 2 dags:
    - dag_stage1
    - dag_inj
    - dag_stage2
    - dag_zerolag
- **Step 10** - Run all postprocessing scripts <ins>with</ins> XGBoost
    - Run `run_injections_postprocessing.py`, `run_background_postprocessing.py` and `run_zerolag_postprocessing.py`, passing the name of the classifier (**classifier name**) as a commandline argument for `--xgbModel` for each.
        - *For example, if the name of the classifier from Phase 1 is `O2_Clsf_3`, then to run: 
        ```
        $ python3 postprocessing/run_zerolag_postprocessing.py params/zerolag.yml --xgbModel O2_Clsf_3
        ```
- **Step 11** - Complete
    - Consult the results of the machine learning classifier in the generated HTML documents for all three postprocessing scripts. 


<!-- 
TODO
- double check how START and STOP values are used in xgb.yml... I don't think they are used for anythign right now. 
    - So either remove those fields from xgb.yml (not needed), OR (better): implement a check to make sure that the start and stop times in inj/bkg align with start and stop times in xgb.yml 
-->
