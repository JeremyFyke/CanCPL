#!/bin/bash
set -e
# Perform the runtime diagnostics operations for the coupler cplhist_heat_budget.nc file
#
# Nicolas Lambert, 2026-09-25
#
if (( $with_rtd_cpl != 1 )); then
    echo cpl_runtime_diag skipped
    return
fi

if ! fdb exists ${prefix}_${job_start_YYYY}_m01_cplhist_heat_budget.nc; then
    echo "cplhist_heat_budget.nc file does not exist (write_heat_budgets = .true. ?)"
    echo cpl_runtime_diag skipped
    return
fi

mkdir tmp_cpl_rtds
cd tmp_cpl_rtds

# define MODEL_FILES_SIZE_MONTHS so it works if with_merge_1y_cpl was `1`  or `0`
if (( $with_merge_1y_cpl == 1 )); then
    # Output files was merge into 1y sequence
    MODEL_FILES_SIZE_MONTHS=$POSTPROC_CHUNK_SIZE_MONTHS
else
    # Output files kept their original chunk size
    MODEL_FILES_SIZE_MONTHS=$MODEL_CHUNK_SIZE_MONTHS
fi

# access previous rtd (if not first year)
year0=$(pad_integer $year_rtdiag_start 4)
mon0=$(pad_integer $month_rtdiag_start 2)
if  [[ "${job_start_YYYY}${job_start_MM}" == "$year0$mon0" ]]; then
    cat_list=" "
else
    cpl_rtdfile_previous="sc_${runid}_${year0}${mon0}_${job_restart_YYYY}${job_restart_MM}_cpl_rtd.nc"
    access cplhist_prev_rtd.nc $cpl_rtdfile_previous
    cat_list="cplhist_prev_rtd.nc "
fi

# access the model_file,make the rtds and concatenate the series
for im in $( seq -w 01 $MODEL_FILES_SIZE_MONTHS $POSTPROC_CHUNK_SIZE_MONTHS ); do

    access cplhist_m${im}_heat_budget.nc ${prefix}_${job_start_YYYY}_m${im}_cplhist_heat_budget.nc
    cdo monmean cplhist_m${im}_heat_budget.nc cplhist_m${im}_rtd.nc
    ncks -A -v Area_YY_glb,Area_ORCA_glb cplhist_m${im}_heat_budget.nc cplhist_m${im}_rtd.nc
    release cplhist_m${im}_heat_budget.nc
    # RTDs calculation
    ncap2 -h -O -s 'BEGT_glb=BEGO_glb+BEGI_glb' cplhist_m${im}_rtd.nc cplhist_m${im}_rtd.nc
    ncatted -O -a long_name,BEGT_glb,o,c,"Non-Solar and Solar Heat Flux Over Ocean and Ice (AGCM)" cplhist_m${im}_rtd.nc
    ncap2 -h -O -s 'O_QtotMix_glb=O_QnsMix_glb+O_QsrMix_glb' cplhist_m${im}_rtd.nc cplhist_m${im}_rtd.nc
    ncatted -O -a long_name,O_QtotMix_glb,o,c,"Non-Solar and Solar Heat Flux Over Ocean and Ice (OGCM)" cplhist_m${im}_rtd.nc
    ncap2 -h -O -s 'BEGT_PCPN_glb=BEGO_glb+BEGI_glb-PCPN_melt_glb' cplhist_m${im}_rtd.nc cplhist_m${im}_rtd.nc
    ncatted -O -a long_name,BEGT_PCPN_glb,o,c,"Total BEGO+BEGI-melt(PCPN) Heat Flux Over Ocean and Ice (AGCM)" cplhist_m${im}_rtd.nc
    ncap2 -h -O -s 'O_QtotMix_PCPN_glb=O_QtotMix_glb-O_QmeltPCPN_glb' cplhist_m${im}_rtd.nc cplhist_m${im}_rtd.nc
    ncatted -O -a long_name,O_QtotMix_PCPN_glb,o,c,"Total O_QtotMix-melt(OTotSnow) Heat Flux Over Ocean and Ice (OGCM)" cplhist_m${im}_rtd.nc
    ncap2 -h -O -s 'O_Qtot_OCN_glb=O_QtotMix_PCPN_glb-hc_corr_glb' cplhist_m${im}_rtd.nc cplhist_m${im}_rtd.nc
    ncatted -O -a long_name,O_Qtot_OCN_glb,o,c,"Total corrected Heat Flux Over Ocean and Ice (OGCM)" cplhist_m${im}_rtd.nc
    # Add geothermal heat from ocean bottom (HARD CODED to 0.03195949 PW)
    ncap2 -h -O -s 'O_Qtot_OCN_hfgeou_glb=O_Qtot_OCN_glb+0.03195949' cplhist_m${im}_rtd.nc cplhist_m${im}_rtd.nc 
    ncatted -O -a long_name,O_Qtot_OCN_hfgeou_glb,o,c,"Total corrected Heat Flux + hfgeou Over Ocean and Ice (OGCM)" cplhist_m${im}_rtd.nc
    # 
    cat_list="$cat_list cplhist_m${im}_rtd.nc " 
    #

done

# save the combine rtd
ncrcat $cat_list -o cplhist_sequence_rtd.nc
rm $cat_list 
cpl_rtdfile_sequence="sc_${runid}_${year0}${mon0}_${job_stop_YYYY}${job_stop_MM}_cpl_rtd.nc"
save cplhist_sequence_rtd.nc $cpl_rtdfile_sequence
release cplhist_sequence_rtd.nc

cd ..
rm -rf tmp_cpl_rtds
