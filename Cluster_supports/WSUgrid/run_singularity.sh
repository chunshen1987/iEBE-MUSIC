#!/usr/bin/env bash

set -e

workFolder=$1
parafile=$2
processId=$3
nHydroEvents=$4
nTransport=$5
nthreads=$6
seed=$7
bayesFile=${8:-}


# Run the singularity container
export PYTHONIOENCODING=utf-8
export PATH="${PATH}:/usr/lib64/openmpi/bin:/usr/local/gsl/2.5/x86_64/bin"
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH}:/usr/local/lib:/usr/local/gsl/2.5/x86_64/lib64"

printf "Start time: `/bin/date`\n"
printf "Job is running on node: `/bin/hostname`\n"
printf "system kernel: `uname -r`\n"
printf "Job running as user: `/usr/bin/id`\n"

generator=/opt/iEBE-MUSIC/generate_jobs.py
generator_help=$("$generator" --help)
transport_flag=-n_transport
# Older container images expose only the UrQMD-named flag.
if [[ $generator_help != *--n_transport_per_hydro* ]]; then
    transport_flag=-n_urqmd
fi
# generate_singularity_jobs.py --pipeline_hydro sets the threads that run the
# next event's initial state and hydro while this event is in transport.
pipeline=()
hydroThreads=${IEBE_HYDRO_THREADS:-0}
if [ "$hydroThreads" -gt 0 ]; then
    if [[ $generator_help == *--pipeline_hydro* ]]; then
        pipeline=(--pipeline_hydro --hydro_threads "$hydroThreads")
    else
        echo "This container image cannot overlap hydro with transport;" \
             "running the events in sequence" >&2
        nTransport=$((nTransport + hydroThreads))
    fi
fi

args=(-w "$workFolder" -c wsugrid -par "$parafile" -id "$processId"
      -n_hydro "$nHydroEvents" -n_th "$nthreads" "$transport_flag" "$nTransport"
      -seed "$seed" --nocopy --continueFlag "${pipeline[@]}")
if [ -n "$bayesFile" ]; then
    args+=(-b "$bayesFile")
fi
"$generator" "${args[@]}"

cd -- "$workFolder/event_0"
exec bash submit_job.script
