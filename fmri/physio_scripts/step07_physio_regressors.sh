#!/bin/bash
# ------------------------------------------------------------------------------------------------------------------------------
# Script to extract and preprocess physiological regressors in order to be used later in the GLM with FSL
# Author: Anastasios Dadiotis
# Date: 31/05/2024
# This script is used to extract and preprocess physiological data from DICOM files.
# It uses two Python scripts (physio_convert.py and physio_preprocess.py) and the FSL's PNM toolbox.
# The script takes five arguments: subject, filepath, txtfile, workdir, and fmri_image.

# subject: The identifier of the subject for which the physiological data is being processed.
# filepath: The path to the DICOM files.
# txtfile: The path to the text file that will be used by the PNM toolbox.
# workdir: The working directory where the script will operate.
# fmri_image: The path to the fMRI image file that corresponds to the physiological regressors.

# To run the script, use the following command:
# ./step07_physio_regressors.sh <subject> <filepath> <txtfile> <workdir> <fmri_image>
# Example: ./step07_physio_regressors.sh sub-01 /path/to/dicom_files /path/to/txtfile /path/to/workdir /path/to/fmri_image

# Note: Check the physio_files_creator.py that creates all the paths needed to run this script in a loop for all the tasks or as an array job if the cluster is used.

# ToDO: change popp with pnm_stage1 and pnm_stage2 --> it does the same thing as the popp but also creates the htmol files for inspection. 

# ------------------------------------------------------------------------------------------------------------------------------


# Ensure that the script fails if any errors occur during the execution of the script
set -e

# Assign the input arguments to variables
subject=$1
filepath=$2
txtfile=$3
workdir=$4
fmri_image=$5
slicetiming="${TIGER_ROOT}/data/bids/derivatives/physio_regressors/slice_timings.txt"

echo "Subject: $subject"


# Step 1: Extract log files from DICOM files
echo "Step1: Extracting log files from DICOM files...$filepath"
python3 physio_convert.py --physio $filepath
echo "Log files extracted successfully!"

# Step 2: Preprocess physiological data
echo "Step 2: Preprocessing physiological data..."
python3 physio_preprocess.py $filepath $subject 
echo "Physiological data preprocessed successfully! for $subject"

# Change to the working directory
cd $workdir


# Step 3: use fsl's PNM toolbox to  create EVs (regressors) that can be used to model the physiological noise within the GLM
echo "Step 3.1: Creating EVs for physiological noise..."
popp -i $txtfile --out=out_ --tr=1.5 --resp=2 --cardiac=1 --trigger=3 --verbose --samplingrate=400 --rvt ### ----> Note: Sampling rate when using the command line is 1000Hz, but when using the GUI it is 200Hz,  we use 200Hz here

echo "Step 3.2"
pnm_evs --tr=1.5 -i $fmri_image -o pnmevs -r out__resp.txt -c out__card.txt --slicetiming=${slicetiming} --oc=4 --or=4 --multc=2 --multr=2 --verbose

# Create a .txt file with the physiological regressors
echo "Step 3.3"
