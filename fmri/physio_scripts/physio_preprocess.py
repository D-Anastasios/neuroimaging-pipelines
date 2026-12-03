#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""

Created on May 2024

@author: Anastasios Dadiotis

Based on the script physio_preprocess.py created by @Audrey Mazancieux on Fri Nov 13 09:54:45 2020 who created this script to:

This script performs preprocessing of physiological data recorded during
fMRI sessions to have one .txt file that can be used to perform physiological
noise modelling using the PNM module in FSL.
 
Preprocessing steps are as follow for each session: 
    - Load files (cardiac, respiratory, and scan triggers)
    - Interpolate signal for respiration (that is the signal with the lowest
    frequency rate) to match the frequency rate of the cardiac signal
    - Create a binary vector that informs about volume onsets and that matches 
    cardiac and respirations signals  
    - Save a unique file for cardiac, respiratory, and triggers

@Anastasios Dadiotis on May 2024
Adapted for the physio_preprocess.py script to
1) work with the Tiger_fmri dataset (different set up, multiple tasks)
2) turned into a function and added the possibility to pass the file path as an argument
3) made the script adjastable so it can work both as a standalone script in the Tiger pipeline (step2) or can be imported as fuction in another pipeline 
4) make the plots optional and added the possibility to save them in a directory

"""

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

def physio_preprocess(file, subject, plots = True):
    '''Function to preprocess physiological data for fMRI sessions. The function preprocess and save the data 
    for each session in a pickle file and a txt file that is compatible with fsl PNM toolbox. The txt file is saved in a directory named after the subject and the task.
    The function also saves plots of the cardiac and respiratory signals for the first and last quarter of the task. Finally, it creates 
    
    Parameters
    ----------
    file : str
        Path to the physiological data file of a single fMRI session.
    subject : str
        Subject ID.
    plots : bool, optional
        If True the function saves plots of the cardiac and respiratory signals for the first and last quarter of the task. The default is True.
    output_directory : bool, optional
        If True the function creates a directory for PNM EVS files and prints the path so it can be used as a variable to the command line. The default is True.
        
    Returns
    ----------
    None
    '''

    # Import useful libraries
    import os
    import glob
    import numpy as np
    import re
    import matplotlib.pyplot as plt
    from scipy.interpolate import interp1d
    import pickle

    # useful functions
    def find_nearest(array, value):
        '''Function which select the nearest number to a value in a np array
        '''
        array = np.asarray(array)
        idx = (np.abs(array - value)).argmin()
        return array[idx]

    # get the path of the current file
    
    BASE_DIR = os.path.dirname(file)

    trigger_file = glob.glob(os.path.join(BASE_DIR,'*Info.log'))
    cardiac_file = glob.glob(os.path.join(BASE_DIR,'*PULS.log'))
    resp_file = glob.glob(os.path.join(BASE_DIR,'*RESP.log'))

    with open(trigger_file[0]) as f:
        trigger_data = f.readlines()[10:-2]

    with open(cardiac_file[0]) as f:
        cardiac_data = f.readlines()[8:]

    with open(resp_file[0]) as f:
        resp_data = f.readlines()[8:]


    ## Interpolate signal 
            
    # get values for respi and cardiac data as numpy arrays
    resp_val = np.array([int(re.findall(r'\d+', line)[1]) for line in resp_data])
    resp_time = np.array([int(re.findall(r'\d+', line)[0]) for line in resp_data])
    cardiac_val = np.array([int(re.findall(r'\d+', line)[1]) for line in cardiac_data])
    cardiac_time = np.array([int(re.findall(r'\d+', line)[0]) for line in cardiac_data])


    #------------------------------------------------------------------------
            
            ## Interpolate signal 
            

    # match time for both signals if different
    if cardiac_time[-1] > resp_time[-1]:
        idx_cardiac = int(np.where(cardiac_time == resp_time[-1])[0])
        cardiac_val = cardiac_val[:idx_cardiac+1]
        cardiac_time = cardiac_time[:idx_cardiac+1]

    elif cardiac_time[-1] < resp_time[-1]:
        idx_resp = int(np.where(resp_time == cardiac_time[-1])[0])
        resp_val = resp_val[:idx_resp]
        resp_time = resp_time[:idx_resp]

    # interpolate the respiratory signal 
    interp = interp1d(resp_time, resp_val)
    resp_interpol = interp(cardiac_time)

    resp_interpol
 
    ## Get volume triggers
            
    # get values for scanner data
    trig_vol = np.array([int(re.findall(r'\d+', line)[0]) for line in trigger_data])
    trig_time = np.array([int(re.findall(r'\d+', line)[2]) for line in trigger_data])


    # # delete physio signal recorded before scan acquisition
    first_scan_time = trig_time[0]
    nearest_scan_time = find_nearest(cardiac_time, first_scan_time)
    idx_first_scan = int(np.where(cardiac_time == nearest_scan_time)[0])


    cardiac_time = cardiac_time[idx_first_scan:] 
    cardiac_val = cardiac_val[idx_first_scan:] 
    resp_interpol = resp_interpol[idx_first_scan:] 


    # find nearest trigger time for each physio time point
    nearest = [find_nearest(trig_time, point) for point in cardiac_time] 
    nearest_idx = [int(np.where(trig_time == nearest_nb)[0][0]) for nearest_nb in nearest]
    nearest_idx = [np.where(trig_time == nearest_nb)[0][0] for nearest_nb in nearest]

    # get volume number for each physio time point
    nb_vols = [trig_vol[idx] for idx in nearest_idx]



    # create a list with 1 when a new volume begins
    trigger_val = [] 
    for vol in range(1, len(nb_vols)):
        if nb_vols[vol] != nb_vols[vol-1]:
            value = 1
        else:
            value = 0
        trigger_val.append(value)

    # Note: The idea of the trigger columns is to have a trigger once per volume.

    trigger_val = np.array(trigger_val)
    cardiac_val = cardiac_val[1:]
    resp_interpol = resp_interpol[1:] 

    # Note column 1: cardiac signal, column 2: respiratory signal, column 3: trigger signal
    physio_file = np.stack([cardiac_val, resp_interpol, trigger_val])
    physio_file = physio_file.T

    task_name = get_task_name(file)

    # create a directory to save the files 
    directory = f"{os.environ.get('TIGER_ROOT', '/path/to/Tiger')}/data/bids/derivatives/physio_regressors/{subject}/{task_name}"
    os.makedirs(directory, exist_ok=True)


    # save the pickle file
    with open(f'{directory}/{task_name}_physio.pkl', 'wb') as f:
        pickle.dump(physio_file, f)

    # save the stacked numpy array
    np.savetxt(f'{directory}/{task_name}_physio.txt', physio_file)
    

    # plot the signals and save them for visual inspection
    # make a directory to save the plots
    plot_directory = f'{directory}/plots'
    os.makedirs(plot_directory, exist_ok=True)

    ## Plot cardiac and resp signal for first scans
    if plots:        
        freq_rate = 0.0025 # in sec, find in a better way for get frequency rate
        time_vector = np.array(range(0,len(physio_file)))*freq_rate

        plt.figure(figsize=[8,8])
        plt.subplot(211)
        plt.plot(time_vector[0:30482], physio_file[0:30482, 0])
        plt.xlabel("scan numbers", fontsize=14)
        plt.ylabel("cardiac value", fontsize=16)
        plt.title(f"Cardiac and respiratory signal for the first 1/4 of the {task_name} task", fontsize=18)
        plt.subplot(212)
        plt.plot(time_vector[0:30482], physio_file[0:30482, 1])
        plt.xlabel("time", fontsize=14)
        plt.ylabel("resp value", fontsize=16)
        plt.savefig(f'{plot_directory}/{task_name}_physio_first.png')
        plt.close()

        ## Plot cardiac and resp signal for last scans
        plt.figure(figsize=[8,8])
        plt.subplot(211)
        plt.plot(time_vector[91446:-1], physio_file[91446:-1, 0])
        plt.xlabel("time", fontsize=14)
        plt.ylabel("cardiac value", fontsize=16)
        plt.title(f"Cardiac and respiratory signal for the last 3/4 of the {task_name} task", fontsize=18)
        plt.subplot(212)
        plt.plot(time_vector[91446:-1], physio_file[91446:-1, 1])
        plt.xlabel("time", fontsize=14)
        plt.ylabel("resp value", fontsize=16)
        plt.savefig(f'{plot_directory}/{task_name}_physio_last.png')
        plt.close()
    


# if the script is run as a standalone script
def main():
    # import useful libraries
    import sys
  
    # get the file path and the subject ID from the command line
    file = sys.argv[1]
    subject = sys.argv[2]

    # make the physio data compatible with the PNM toolbox
    physio_preprocess(file, subject)


if __name__ == '__main__':
    main()