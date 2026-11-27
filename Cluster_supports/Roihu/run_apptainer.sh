#!/usr/bin/env bash
# Runs inside the iEBE-MUSIC container (apptainer exec): generates the
# events of one job in workFolder with the code of the container and runs
# them.

set -e

workFolder=$1
parafile=$2
processId=$3
nHydroEvents=$4
nUrQMD=$5
nthreads=$6
seed=$7
bayesFile=${8:-}

export PYTHONIOENCODING=utf-8

printf "Start time: `/bin/date`\n"
printf "Job is running on node: `/bin/hostname`\n"
printf "system kernel: `uname -r`\n"
printf "Job running as user: `/usr/bin/id`\n"

args=(-w "$workFolder" -c local -par "$parafile" -id "$processId"
      -n_hydro "$nHydroEvents" -n_th "$nthreads" -n_urqmd "$nUrQMD"
      -seed "$seed" --nocopy --continueFlag)
if [ -n "$bayesFile" ]; then
    args+=(-b "$bayesFile")
fi
/opt/iEBE-MUSIC/generate_jobs.py "${args[@]}"

cd -- "$workFolder/event_0"
exec bash submit_job.script
