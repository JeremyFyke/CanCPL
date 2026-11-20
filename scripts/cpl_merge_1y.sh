#!/bin/bash
set -e
# Perform the 1y merge operation for the coupler cplhist_heat_budget.nc file
#
# Nicolas Lambert, 2026-09-25
#
if (( $with_merge_1y_cpl != 1 )); then
    echo 'cpl_merge_1y skipped (with_merge_1y_cpl != 1)'
    return
fi

if (( $MODEL_CHUNK_SIZE_MONTHS == $POSTPROC_CHUNK_SIZE_MONTHS ));then
    echo 'cpl_merge_1y skipped ( $MODEL_CHUNK_SIZE_MONTHS == $POSTPROC_CHUNK_SIZE_MONTHS )'
    return
fi

if ! fdb exists ${prefix}_${job_start_YYYY}_m01_cplhist_heat_budget.nc; then
    echo "cplhist_heat_budget.nc file does not exist (write_heat_budgets = .true. ?)"
    echo cpl_runtime_diag skipped
    return
fi

# access the model_chunk file and built the concatenate streak
cat_list=" "
for im in $( seq -w 01 $MODEL_CHUNK_SIZE_MONTHS $POSTPROC_CHUNK_SIZE_MONTHS ); do

    access cplhist_m${im}_heat_budget.nc ${prefix}_${job_start_YYYY}_m${im}_cplhist_heat_budget.nc
    cat_list="$cat_list cplhist_m${im}_heat_budget.nc" 
done

# concatenate into 1y files
ncrcat $cat_list -o cplhist_heat_budget.nc

# dtlete the chunk files
for file in $cat_list; do delete $file; done

#Save the 1y file
save cplhist_heat_budget.nc ${prefix}_${job_start_YYYY}_m${job_start_MM}_cplhist_heat_budget.nc

