#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
@author: Anastasios Dadiotis
@date: May 2024 
This script creates a file with the:
    - list of the absolute paths of the physio files for each task
    - the location of the txt preprocessed files compatible with fsl (this file will be created in step 2)
    - names of working directories for each task that we want the PNM output to be saved
    - the location of the fmri image that the physio file corresponds to

Arguments:
    - subject: the subject ID

How to run:
    - python3 physio_files_creator.py $subject
"""

# Import useful libraries
import os
import glob
import argparse
import pandas as pd

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh


# define usefull function to get task name from the file name
def get_task_name(file):
    '''Function to get the task name from the file name
    '''
    if "gambling_1" in file:
        task_name = "SkewedGambling_run-01"
    elif "gambling_2" in file:
        task_name = "SkewedGambling_run-02"
    elif "gambling_3" in file:
        task_name = "SkewedGambling_run-03"
    elif "emotion_1" in file:
        task_name = "Hariri"
    elif "film_1" in file:
        task_name = "BigBuckBunny"
    elif "film_2" in file:
        task_name = "PartlyCloudy"
    return task_name


# Create a parser to get the subject ID as an argument from the command line
parser = argparse.ArgumentParser(description = "Create a file with the relevant information for the physio files")
parser.add_argument("subject", type=str, help="Subject ID")
args = parser.parse_args()

# Define the subject ID
subject = args.subject

# Define the path to the physio files
files_path =f'{TIGER_ROOT}/data/dicom/{subject}/S01/scans/*_PhysioLog/resources/secondary/files/*'
files = glob.glob(files_path)

# Delete files that are from fMRI_QC
files = [file for file in files if "fMRI_QC" not in file]

# Create the file
# Also create additional dir on the way to use it in the future

# direrctory to save the file
physio_files_dir = f'{TIGER_ROOT}/data/bids/derivatives/physio_regressors/{subject}'

# create the directory
os.makedirs(physio_files_dir, exist_ok=True)

# get the task names
task_names = [get_task_name(file) for file in files]

# create the file
images = []
txtfiles = []
working_dirs = []
for task_name in task_names:
    
    image = f"{TIGER_ROOT}/data/bids/derivatives/smoothed_5mm/{subject}/smoothed_5mm_sub-{subject}_ses-S01_task-{task_name}_space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz"
    images.append(image)

    txtfile = f"{TIGER_ROOT}/data/bids/derivatives/physio_regressors/{subject}/{task_name}/{task_name}_physio.txt"
    txtfiles.append(txtfile)

    working_dir = f"{TIGER_ROOT}/data/bids/derivatives/physio_regressors/{subject}/{task_name}"
    working_dirs.append(working_dir)

# Create DataFrame
df = pd.DataFrame(list(zip(files, txtfiles, working_dirs, images)),
                  columns=['filename', 'txtfiles', 'working_dirs', 'images'])


# Save DataFrame to csv
df.to_csv(f"{TIGER_ROOT}/data/bids/derivatives/physio_regressors/{subject}/physio_info.csv", index=False)





