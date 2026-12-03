####################`check skewed gambling task log files`####################
# Author: Anastasios Dadiotis
# Date: 11/04/2025
# Last modified: 14/04/2025
# Description: This script checks the log files of the skewed gambling task for the fMRI data and 
#              if the scanner pulses are logged correctly and everything is synchronised between the scanner and psychopy. 
#
#
# Checks: (if checks 1,2 and 6 are ok, then probably no worries)
# 1. Check duration of the run divided by TR against the number of volumes
# 2. Check if we can reconstruct the duration of the run based on the scanner pulses
# 3. Check if the number of logged pulses + the missing pulses is equal to the expected number of volumes
# 4. Check if the task goes to sleep after 10'' after the last pulse
# 5. Check duration of sleeping
# 6. Check if the first image is after the first pulse with tolerance (refresh rate of psychopy + some logging delay)

# How to run: Rscript check_log_files_gamblingTask.R > check_log_files_output.txt 2>&1



rm(list = ls())

# -------------------- Load libraries -------------------- 
if (!requireNamespace("pacman", quietly = TRUE)) {
  install.packages("pacman")
}

pacman::p_load(
  glue,
  tidyverse,
  fslr
)


# -------------------- Script Options -------------------- 
verbose = FALSE # print details for debugging/checking in depth if something is wrong 
tolerance = 0.2 # 1.5/10 of a second, the tolerance we can accept (this could be extremely strict given that this is fmri and we are dealing with HRF)
runs = c(1, 2, 3) # the runs we want to check

# -------------------- Paths -------------------- 
# Set TIGER_ROOT and FSLDIR in the environment (see config/paths.example.sh)
base_path = file.path(Sys.getenv("TIGER_ROOT", "/path/to/Tiger"), "data/")
bids_path = file.path(base_path, "bids")
behavioral_path = file.path(base_path, "behavioural")
output_path = file.path(base_path, "check_log_files_gamblingT")
options(fsl.path = Sys.getenv("FSLDIR", "/usr/local/fsl"))
  



# ---------------- functions -------------------- 

get_subject_files <- function(dir_path) {
  
  files <- list.files(path = dir_path, pattern = "^sub-", full.names = TRUE)
  
  if(length(files) == 0) {
    warning("No files found starting with 'sub-' in the specified directory.")
    return(NULL)
  }
  
  base_names <- basename(files)
  
  subject_ids <- sub("^sub-([^_]+).*", "\\1", base_names)
  
  
  if (length(files) != length(subject_ids)) {
    warning("Mismatch between file list and subject ID list lengths.")
  }
  
  return(list(files = files, subject_ids = subject_ids))
}


read_subject_task_file <- function(dir_path, subject_id, task = "task_isi_fmri") {

  pattern = paste0("^", subject_id, "_", task, "_.*\\.csv$")
  
  
  files = list.files(path = dir_path, pattern = pattern, full.names = TRUE)
  
  # Check that exactly one file is found:
  if (length(files) == 0) {
    stop("No file found for subject '", subject_id, "' with task '", task, "' in directory: ", dir_path)
  } else if (length(files) > 1) {
    stop("Multiple files found for subject '", subject_id, "' with task '", task, "'. Please check the directory: ", 
         paste(files, collapse = ", "))
  }
  
  

  df = readr::read_csv(files[1])
  return(df)
}



convert_scanner_pulse_list <- function(df) {
  # This function takes a dataframe and extracts the scanner_pulses_end column and, converts to a numeric vector
  
  scanner_pulse_end = df %>% 
    select(scanner_pulses_end) %>% 
    na.omit() %>%
    # keep only the last value, because this is the full list of scanner pulses after all the trials are completed
    dplyr::slice(n()) %>% 
    pull()
  
  
  scanner_pulse_end = as.list(scanner_pulse_end)
  
  scanner_str = scanner_pulse_end[[1]]
  
  scanner_str = gsub("\\[|\\]", "", scanner_str)
  
  scanner_vec = unlist(strsplit(scanner_str, split = ","))
  
  scanner_vec = trimws(scanner_vec)
  
  scanner_pulse_end_numeric = as.numeric(scanner_vec)
  
  return(scanner_pulse_end_numeric)
}


count_missing_pulses <- function(gaps, TR = 1.5, tolerance = 0.1, verbose = FALSE) {
  
  # This function takes a vector of gaps (in seconds) and counts the number of missing pulses based on the TR 
  # Default TR is 1.5 sec because this is the TR of the scanner used in the gambling task
  
  missing_total = 0
  missing_detail = numeric(length(gaps))
  
  
  for (i in seq_along(gaps)) {
    gap = gaps[i]
    
    estimated_pulses <- round(gap / TR)
    
    missing = estimated_pulses - 1
    
    if (verbose) {
      if (abs(gap - (estimated_pulses * TR)) > tolerance) {
        warning(sprintf("The gap at index %d (%.3f sec) deviates from the expected timing.", i, gap))
      }
    }
    
    missing_detail[i] = missing
    missing_total = missing_total + missing
  }
  
  
  return(list(total_missing = missing_total, missing_detail = missing_detail))
}

# ---------------------------- Load log file ----------------------------

if (!file.exists(file.path(output_path))) {
  dir.create(file.path(output_path))
}

paths_ids = get_subject_files(bids_path)

paths = paths_ids$files
ids = paths_ids$subject_ids

# create empty data frame to store the results
out_df = data_frame(
  subject_id = character(),
  is_ok = character()
)

for (i in seq_along(ids)) {
  print(glue("Subject {ids[i]}"))

  id = ids[i]

  if (id == "C19") { # manually check this participant
    next
  }

  log_file_path = file.path(behavioral_path, id)

  df = read_subject_task_file(log_file_path, id, task = "task_isi_fmri")

  # initiate is_ok flag for this subject
  is_ok = 0
# ----------------------------- Check data -----------------------------

    for (run in runs) {


        nifti_path = file.path(bids_path, glue("sub-{id}"), "ses-S01", "func", glue("sub-{id}_ses-S01_task-SkewedGambling_run-0{run}_echo-1_bold.nii.gz"))

        # Get volumes
        n_volumes = as.numeric(fslval(nifti_path,keyword="dim4 | sed 's/ //g'"))

        # Get TR
        TR = as.numeric(fslval(nifti_path,keyword="pixdim4 | sed 's/ //g'"))



        if (verbose) {
          print(glue("Number of volumes: {n_volumes}"))
          print(glue("TR: {TR}"))
        }

        if (TR != 1.5) {
          stop(glue("TR is not 1.5 sec, THERE IS SOMETHING REALLY WEIRD. CHECK {nifti_path}"))
        }


        #  1. Check duration of the run divided by TR against the number of volumes

        if (run == 1) {
          run_started = df %>% 
            select(trigger_task) %>% # first run starts with the start of the scanner 
            na.omit() %>% 
            pull()
        } else if (run == 2 | run == 3) {
          run_started = df %>% 
            select(trigger_between_runs) %>% # second and third runs start with the first pulse between runs
            na.omit() %>% 
            dplyr::slice(run - 1) %>%
            pull()
        } else {
          stop("Run number is not valid")
        }

        waiting_routine_started = df %>% 
            select(background_inter.started) %>% 
            na.omit() %>%
            dplyr::slice(run) %>%
            pull()

        scanner_pulse_end_vec = convert_scanner_pulse_list(df)

        # values belong to this run
        if (run == 1) {
            # all pulses from the beginning
            pulses_this_run = scanner_pulse_end_vec[scanner_pulse_end_vec < waiting_routine_started]
        } else if (run == 2 | run == 3) {
            # lla pulses between run_started and waiting_routine_started
            pulses_this_run = scanner_pulse_end_vec[scanner_pulse_end_vec > run_started & scanner_pulse_end_vec < waiting_routine_started]
        } else {
            stop("Run number is not valid")
        }


        if(length(pulses_this_run) > 0) {
          last_pulse_this_run <- max(pulses_this_run)
        } else {
          print(glue("Check the list of scanner pulses for run {run} for participant add_participant"))
        }

        length_run = last_pulse_this_run - run_started

        if (verbose) {
          print(glue("Length of run {} for participant add_participant: {length_run} sec"))
        }

        # check if the length of the run divided by TR is equal to the number of volumes
        expected_vol_numb = round(length_run / TR, 0)

        if (expected_vol_numb != n_volumes) {
          print(glue("The number of volumes ({n_volumes}) does not match the expected number of volumes ({expected_vol_numb}) for run {run} for participant add_participant"))
        } else {
          print(glue("The number of volumes ({n_volumes}) matches the expected number of volumes ({expected_vol_numb}) for run {run} for participant add_participant"))
          check_1 = 1
        }


        # 2. Check if we can reconstruct the duration of the run based on the scanner pulses
        run_pulses = round(pulses_this_run, 2)


        gaps = diff(run_pulses)
        print(gaps) 

        sum_gaps = sum(gaps)

        reconstructed_length = sum_gaps + 3 # the duration of the first 2 pulses that are not included in the log pulses
                                            # They are logged as trigger_task and trigger_theme for the first run
                                            # and trigger_between_runs  and trigger_theme for the second and third runs


        if (abs(reconstructed_length - length_run) < tolerance) {
          check_2 = 1
          if (verbose) {
            print(glue("The reconstructed length ({reconstructed_length}) is equal to the expected length ({run_length})."))
          }
        } else {
          print("The reconstructed length is NOT equal to the expected length.")
        }

        # # 3. Check if the number of logged pulses + the missing pulses is equal to the expected number of volumes
        missing_pulses = count_missing_pulses(gaps, TR = TR, tolerance = tolerance, verbose = verbose)
        # 
        # 
        disrepancy_between_pulses = n_volumes - (length(run_pulses) + missing_pulses$total_missing)
        print(glue("Disrepancy between pulses: {disrepancy_between_pulses}"))
        # 
        # if (disrepancy_between_pulses != 0) {
        #   stop(glue("The number of logged pulses ({length(run_pulses)}) + the missing pulses ({missing_pulses$total_missing}) is NOT equal to the expected number of volumes ({n_volumes}) for run {run} for participant add_participant"))
        #  } else {
        #    check_3 = 1
        #    if (verbose) {
        #      print(glue("The number of logged pulses ({length(run_pulses)}) + the missing pulses ({missing_pulses$total_missing}) is equal to the expected number of volumes ({n_volumes}) for run {run} for participant add_participant"))
        #    }
        # }

        # 4. Check if the task goes to sleep/or ends after 10'' after the last pulse

        sleep_after = waiting_routine_started - last_pulse_this_run

        if (abs(sleep_after - 10 < tolerance)) {
          check_4 = 1
          if (verbose) {
            print(glue("The task goes to sleep after the last pulse for run {run} for participant add_participant"))
          }
        } else {
          print(glue("The task does NOT go to sleep after the last pulse for run {run} for participant add_participant"))
        }

        # 5. Check duration of sleeping

        if (run != 3) {
          next_run = run + 1
          
          next_run_started = df %>% 
            select(trigger_between_runs) %>% 
            na.omit() %>%
            dplyr::slice(run) %>% 
            pull()
          
          sleeping_time = next_run_started - last_pulse_this_run
          
          # filter out the values that are less than than the waiting_routine_started
          cut_off = scanner_pulse_end_vec[scanner_pulse_end_vec > waiting_routine_started]
          
          if (length(cut_off) > 0) {
            cut_off = min(cut_off)
          } else {
            print(glue("There are no scanner pulses after waiting_routine_started for run {run} for participant {id}"))
          }
          
          time_between_pulses = cut_off - last_pulse_this_run - 3 # duration of the first 2 pulses that are not included in the log pulses
          
          if (abs(sleeping_time - time_between_pulses) < tolerance) {
            check_5 = 1
            if (verbose) {
              print(glue("The sleeping time ({sleeping_time}) is equal to the time between the last pulse and the next run ({time_between_pulses}) for run {run} for participant {id}"))
            }
          } else {
            print(glue("The sleeping time ({sleeping_time}) is NOT equal to the time between the last pulse and the next run ({time_between_pulses}) for run {run} for participant {id}"))
          }
        } else if (run == 3) {
          check_5 = 0 # no sleeping time to check because it is the last run 
        }


        # 6. Check if the first image is after the first pulse with tolerance

        first_image = df %>% 
          select(background_ready_message.started) %>%
          na.omit() %>%
          dplyr::slice(run) %>% 
          pull()

        puls_im_dif = (abs(first_image - run_started))

        if (puls_im_dif < tolerance) {
          check_6 = 1
        } else {
          print(glue("The first image does NOT appear after logging the first pulse of the run {run} for participant {id}."))
        }

        is_ok = is_ok + check_1 + check_2 + check_4 + check_5 + check_6


    } # end of for loop for runs

    # check if all checks are ok. 5 checks for each run -1 for the last run with no sleeping time
    if (is_ok == 14){
      print(glue("All checks are ok for participant {ids[i]}"))
      out_df = out_df %>% 
        add_row(subject_id = ids[i], is_ok = "ok")
    } else {
      print(glue("There are some issues with the data for participant {ids[i]}. Please check the log files."))
      out_df = out_df %>% 
        add_row(subject_id = ids[i], is_ok = "not ok")
    }
} # end of for loop for subjects

# save the output with a timestamp so we now when it was created
timestamp = format(Sys.time(), "%Y%m%d_%H%M%S")
output_file = file.path(output_path, glue("check_log_files_gamblingTask_{timestamp}.csv"))
write_csv(out_df, output_file)
print(glue("Output saved to {output_file}"))