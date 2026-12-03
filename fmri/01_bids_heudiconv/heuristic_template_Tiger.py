from __future__ import annotations

import logging
from typing import Optional

from heudiconv.utils import SeqInfo

lgr = logging.getLogger("heudiconv")


def create_key(
    template: Optional[str],
    outtype: tuple[str, ...] = ("nii.gz",),
    annotation_classes: None = None,
) -> tuple[str, tuple[str, ...], None]:
    if template is None or not template:
        raise ValueError("Template must be a valid format string")
    return (template, outtype, annotation_classes)


def infotodict(
    seqinfo: list[SeqInfo],
) -> dict[tuple[str, tuple[str, ...], None], list[str]]:
    """Heuristic evaluator for determining which runs belong where

    allowed template fields - follow python string module:

    item: index within category
    subject: participant id
    seqitem: run number during scanning
    subindex: sub index within group
    """

    # "data" creates sequential numbers which can be for naming sequences.
    # This is especially valuable if you run the same sequence multiple times at the scanner.
    data = create_key('run-{item:03d}')

    # Anatomical images
    # Structural scans (anat specification): MUST end with "T1w" or "T2w" or "FLAIR" or "T1map"...
    # list: https://bids-specification.readthedocs.io/en/stable/04-modality-specific-files/01-magnetic-resonance-imaging-data.html#anatomy-imaging-data
    t1w = create_key('sub-{subject}/{session}/anat/sub-{subject}_{session}_T1w')

    # Functional images
    # Tasks, including movies (func specification): MUST contain "task-" in the name + "bold" or "sbref" or "cbv" or "phase" at the end
    # list: https://bids-specification.readthedocs.io/en/stable/04-modality-specific-files/01-magnetic-resonance-imaging-data.html#task-including-resting-state-imaging-data
    # For tasks and movies, we need to specify the task name in the file name and then all the tasks are in the func folder. 

    # Big Buck Bunny task
    boldBigBuckBunny = create_key('sub-{subject}/{session}/func/sub-{subject}_{session}_task-BigBuckBunny_bold')
    boldBigBuckBunny_sbref = create_key('sub-{subject}/{session}/func/sub-{subject}_{session}_task-BigBuckBunny_sbref')

    # Hariri task
    boldHariri = create_key('sub-{subject}/{session}/func/sub-{subject}_{session}_task-Hariri_bold')
    boldHariri_sbref = create_key('sub-{subject}/{session}/func/sub-{subject}_{session}_task-Hariri_sbref')

    # Partly Cloudy task
    boldPartlyCloudy = create_key('sub-{subject}/{session}/func/sub-{subject}_{session}_task-PartlyCloudy_bold')
    boldPartlyCloudy_sbref = create_key('sub-{subject}/{session}/func/sub-{subject}_{session}_task-PartlyCloudy_sbref')   

    # Skewed gambling task NOTE: this task has multiple runs
    boldSkewedGambling = create_key('sub-{subject}/{session}/func/sub-{subject}_{session}_task-SkewedGambling_run-{item:02d}_bold')
    boldSkewedGambling_sbref = create_key('sub-{subject}/{session}/func/sub-{subject}_{session}_task-SkewedGambling_run-{item:02d}_sbref')


    # field maps (fmap specification): the file name must end with "magnitude" or "phasediff" and include the {subject}
    # Since we are having a break and take participants out of the scanner we are acquiring 2 fields maps
    # specifications: https://bids-specification.readthedocs.io/en/stable/04-modality-specific-files/01-magnetic-resonance-imaging-data.html#fieldmap-data
    fmap_magn = create_key('sub-{subject}/{session}/fmap/sub-{subject}_{session}_acq-{acq}_magnitude')
    fmap_phase = create_key('sub-{subject}/{session}/fmap/sub-{subject}_{session}_acq-{acq}_phasediff')

    # Diffusion scans (dwi speccification): MUST end with "dwi"
    # specifications: https://bids-specification.readthedocs.io/en/stable/04-modality-specific-files/01-magnetic-resonance-imaging-data.html#diffusion-imaging-data
    dwi = create_key('sub-{subject}/{session}/dwi/sub-{subject}_{session}_acq-{acq}_dir-{dir}_dwi')
    dwi_sbref = create_key('sub-{subject}/{session}/dwi/sub-{subject}_{session}_acq-{acq}_dir-{dir}_sbref')


    info: dict[tuple[str, tuple[str, ...], None], list[str]] = {data: [],
                                                                boldHariri: [],
                                                                boldHariri_sbref: [],
                                                                boldBigBuckBunny: [],
                                                                boldBigBuckBunny_sbref: [],
                                                                boldPartlyCloudy: [],
                                                                boldPartlyCloudy_sbref: [],
                                                                boldSkewedGambling: [],
                                                                boldSkewedGambling_sbref: [],
                                                                fmap_magn: [],
                                                                fmap_phase: [],
                                                                t1w: [],
                                                                dwi: [],
                                                                dwi_sbref: []
                                                                }

    for s in seqinfo:
        """
        The namedtuple `s` contains the following fields:

        * total_files_till_now
        * example_dcm_file
        * series_id
        * dcm_dir_name
        * unspecified2
        * unspecified3
        * dim1
        * dim2
        * dim3
        * dim4
        * TR
        * TE
        * protocol_name
        * is_motion_corrected
        * is_derived
        * patient_id
        * study_description
        * referring_physician_name
        * series_description
        * image_type
        """

        lgr.info(f"Processing series: {s}")


        # Hariri task
        if ("emotion" in s.protocol_name and s.dim4 == 3) :
            info[boldHariri_sbref].append(s.series_id)
        if ("emotion" in s.protocol_name and s.dim4 == 1245) :  # change s.dim4
            info[boldHariri].append(s.series_id)

        # Big Buck Bunny
        if ("film_1" in s.protocol_name and s.dim4 == 3) :
            info[boldBigBuckBunny_sbref].append(s.series_id)
        if ("film_1" in s.protocol_name and s.dim4 == 993) : # change s.dim4
            info[boldBigBuckBunny].append(s.series_id)
        
        # Partly Cloudy
        if ("film_2" in s.protocol_name and s.dim4 == 3) :
            info[boldPartlyCloudy_sbref].append(s.series_id)
        if ("film_2" in s.protocol_name and s.dim4 == 751) : # change s.dim4
            info[boldPartlyCloudy].append(s.series_id)

        # Gambling task
        if ("gambling" in s.protocol_name and s.dim4 == 3) :
            info[boldSkewedGambling_sbref].append(s.series_id)
        if ("gambling" in s.protocol_name and s.dim4 > 1700 ) :     # change s.dim4
            info[boldSkewedGambling].append(s.series_id)

        if "field_mapping" in s.series_id:
            print(f"Participant: {s.patient_id}, Series ID: {s.series_id}, dim3: {s.dim3}, Description: {s.series_description}")

        # Fieldmaps Gambling
        # if ("9-gre_field_mapping" in s.series_id and s.dim3 == 106):
        #     info[fmap_magn].append({"item": s.series_id, "acq": "gamblingTask"})
        # if ("10-gre_field_mapping" in s.series_id and s.dim3 == 53):
        #     info[fmap_phase].append({"item": s.series_id, "acq": "gamblingTask"})

        if (s.total_files_till_now == 352): # change
            info[fmap_magn].append({"item": s.series_id, "acq": "gamblingTask"}) 
        if (s.total_files_till_now == 405): # change
            info[fmap_phase].append({"item": s.series_id, "acq": "gamblingTask"}) 

        # Fieldmaps all other tasks
        if ("30-gre_field_mapping" in s.series_id and s.dim3 == 106): # change number in the acq e.g. 36
            info[fmap_magn].append({"item": s.series_id, "acq": "allOtherTasks"})
        if ("31-gre_field_mapping" in s.series_id and s.dim3 == 53): # change number in the acq e.g. 37
            info[fmap_phase].append({"item": s.series_id, "acq": "allOtherTasks"})

        # Anatomical
        if ("T1_SAG" in s.protocol_name) and ('NORM' in s.image_type) :
            info[t1w].append(s.series_id)

        # Difussion
        # multiple b-values
        if ("dmri" in s.protocol_name and "b2700" in s.series_description and "PA" in s.series_description and s.dim4 == 1):
            info[dwi_sbref].append({"item": s.series_id, "acq": "b2700", 'dir': "PA"})
        if ("dmri" in s.protocol_name and "b2700" in s.series_description and "PA" in s.series_description and s.dim4 == 151):
            info[dwi].append({"item": s.series_id, "acq": "b2700", 'dir': "PA"})
        if ("46-dmri" in s.series_id and "b2700" in s.series_description and "AP" in s.series_description and s.dim4 == 1):
            info[dwi_sbref].append({"item": s.series_id, "acq": "b2700", 'dir': "AP"})
        if ("47-dmri" in s.series_id and "b2700" in s.series_description and "AP" in s.series_description and s.dim4 == 151):
            info[dwi].append({"item": s.series_id, "acq": "b2700", 'dir': "AP"})

        # b0
        if ("dmri" in s.protocol_name and "b0" in s.series_description and "AP" in s.series_description and s.dim4 == 1):
            info[dwi_sbref].append({"item": s.series_id, "acq": "b0", 'dir': "AP"})
        if ("dmri" in s.protocol_name and "b0" in s.series_description and "AP" in s.series_description and s.dim4 == 7):
            info[dwi].append({"item": s.series_id, "acq": "b0", 'dir': "AP"})
        if ("dmri" in s.protocol_name and "b0" in s.series_description and "PA" in s.series_description and s.dim4 == 1):
            info[dwi_sbref].append({"item": s.series_id, "acq": "b0", 'dir': "PA"})
        if ("dmri" in s.protocol_name and "b0" in s.series_description and "PA" in s.series_description and s.dim4 == 7):
            info[dwi].append({"item": s.series_id, "acq": "b0", 'dir': "PA"})
    return info


 