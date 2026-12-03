#!/bin/bash
#
# Generate a script that re-runs TEDANA only for missing or incomplete runs.
#

TSV="${TIGER_ROOT}/QC/tedana/tedana_completeness_summary.tsv"
OUT_SCRIPT="${TIGER_ROOT}/code/03_preprocessing/rerun_tedana.sh"

echo "#!/bin/bash" > "${OUT_SCRIPT}"
echo "# Auto-generated re-run list for TEDANA" >> "${OUT_SCRIPT}"
echo "" >> "${OUT_SCRIPT}"

tail -n +2 "${TSV}" | while IFS=$'\t' read -r sub ses task status_fmriprep status_tedana missing path; do
    
    # Only re-run if TEDANA failed or missing
    if [[ "$status_tedana" == "NOT_RUN" || "$status_tedana" == "INCOMPLETE" ]]; then
        
        # Extract run number if present (SkewedGambling_run-02)
        if [[ "$task" == *"run-"* ]]; then
            base_task=$(echo "$task" | cut -d'_' -f1)   # SkewedGambling
            run=$(echo "$task" | grep -o "run-[0-9][0-9]")
        else
            base_task="$task"
            run="01"  # assuming run 01 for single-run tasks
        fi

        echo "sbatch step6_tedana.sh ${sub} ${ses} ${base_task} ${run}" >> "${OUT_SCRIPT}"
    fi

done

chmod +x "${OUT_SCRIPT}"
echo "Created: ${OUT_SCRIPT}"
