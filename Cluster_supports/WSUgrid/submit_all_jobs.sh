#!/usr/bin/env bash
# available queues are: primary, requeue, express, debug, secondary, gpu

usage="./submit_all_jobs.sh workFolder [queue_name]"

workFolder=${1%/}
queue=$2

if [ -z "$workFolder" ]
then
    echo $usage
    exit 1
fi

options=()
if [ -n "$queue" ]; then
    options=(-q "$queue")
fi

echo "submit jobs in $workFolder"
echo "$workFolder" >> current_sims_list.txt

Numjobs=0
cd -- "$workFolder" || exit $?
for ijob in event_*/; do
    [ -f "${ijob}submit_job.script" ] || continue
    echo "submit job in $workFolder/$ijob"
    (cd -- "$ijob" && set -o pipefail &&
        sbatch "${options[@]}" submit_job.script | awk '{print $4}' > job_id) || exit $?
    ((Numjobs++))
done

echo "Submitted " ${Numjobs} " jobs in total. Have a nice day!"
