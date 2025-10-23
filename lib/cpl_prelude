#!/bin/bash
#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#
# Coupler set up prior to execution
#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#=#
#
# NOTE:
#   - this script relies on CanESM_shell_functions.sh

echo " "
echo "#################### Start coupler pre-processing #################"

# ======================================================
# Make sure we have necessary variables from parent code
# ======================================================
is_defined $model                               || bail "cpl_prelude: model must be defined"
is_defined $coupler_exec                        || bail "cpl_prelude: coupler_exec must be defined"
is_defined $chunk_start_year                    || bail "cpl_prelude: chunk_start_year must be defined"
is_defined $chunk_start_month                   || bail "cpl_prelude: chunk_start_month must be defined"
is_defined $chunk_start_date                    || bail "cpl_prelude: chunk_start_date must be defined"
is_defined $run_start_date                      || bail "cpl_prelude: run_start_date must be defined"
is_defined $input_rs_date_string                || bail "cpl_prelude: input_rs_date_string must be defined"
is_defined $cancpl_cpl_use_initial_conditions   || bail "cpl_prelude: cancpl_use_initial_conditions must be defined!"

# Touch cpl_access_log so that it will exist even if it never gets apppended to
rm -f cpl_access_log
touch cpl_access_log

#~~~~~~~~~~~~~~~~~~~~~~
# Bring in input files
#~~~~~~~~~~~~~~~~~~~~~~
#-- executable
! is_file $coupler_exec && cp ${EXEC_STORAGE_DIR}/${coupler_exec} .
sha1sum $coupler_exec >> cpl_access_log

#-- namelists
for f in $coupler_namelists; do
  ! is_file $f && cp ${WRK_DIR}/config/namelists/${f} .
done

#-- Restart (if necessary)
echo "===== cpl_prelude:  chunk_start_year = $chunk_start_year  chunk_start_month = $chunk_start_month"
if [[ "$cancpl_cpl_use_initial_conditions" == ".true." ]] && [[ "$chunk_start_date" == "$run_start_date" ]]; then
    echo "==== cpl_prelude: initializing new restart for the coupler.."
    cpl_use_initial_conditions=".true."
    mod_nl nl_coupler_par cpl_use_initial_conditions
else
    if [[ "$cancpl_cpl_use_initial_conditions" == ".true." ]]; then
        # toggle the namelist switch to .false. so the coupler expects a restart as we
        # are no longer at the start of a run
        cpl_use_initial_conditions=".false."
        mod_nl nl_coupler_par cpl_use_initial_conditions
    fi

    # Set coupler restart name
    cplrs_sfx="cplrs.tar"
    cplrs_file=${uxxx}_${runid}_${input_rs_date_string}_${cplrs_sfx}

    echo "===== cpl_prelude:  model = $model  cplrs_file = $cplrs_file"

    rm -f cplrs_cpl_main cplrs_cpl_restart.nc
    rm -f CPL_RESTART_ARC

    # Try to access the restart directory. If that fails, look for the tar file.
    access CPL_RESTART_ARC $(basename $cplrs_file .tar) nocp=off || access CPL_RESTART_ARC $cplrs_file

    if ! tar tf CPL_RESTART_ARC &> /dev/null; then
       # This is the directory. Checksum all files inside it.
       sha1sum CPL_RESTART_ARC/* >> cpl_access_log
       mv CPL_RESTART_ARC/* . || bail "Cannot get files from restart directory"
    else
       # This is the tar file. Checksum it.
       sha1sum CPL_RESTART_ARC >> cpl_access_log
       # Ensure that we can overwrite existing files with files from the restart
       tar tf CPL_RESTART_ARC | grep -v '\.nc$' | xargs -I'{}' chmod u+rw {} || :
       tar xf CPL_RESTART_ARC || bail "Cannot extract files from $cplrs_file"
    fi

    release CPL_RESTART_ARC
    chmod 644 cplrs_*

    release cpl_restart.nc
    [ -s cplrs_cpl_restart.nc ] && mv cplrs_cpl_restart.nc cpl_restart.nc
fi

# new river routing parameters if desired
if [[ "$cancpl_river_route" == ".true." ]]; then
    rm -f cpl_river_parameters.nc
    if is_defined $cancpl_river_param_file; then
        # user has given a new river param file - access it
        access cpl_river_parameters.nc $cancpl_river_param_file nocp=off
    else
        # assume that there should be a 'cplrs_river_parameters.nc' file present
        if is_file cplrs_river_parameters.nc; then
            mv cplrs_river_parameters.nc cpl_river_parameters.nc
        else
            bail "Coupler river routing is activated but no river params file is present!"
        fi
    fi

    rm -f cpl_river_restart.nc
    if is_file cplrs_river_restart.nc; then
       mv cplrs_river_restart.nc cpl_river_restart.nc
    fi
fi

# output main namelist for logging
cat nl_coupler_par

# Create a file containing a snapshot of the shell environment
# This will be saved in the restart archive after the current run completes
set > coupler_env

echo " "
echo "#################### Stop coupler pre-processing #################"
