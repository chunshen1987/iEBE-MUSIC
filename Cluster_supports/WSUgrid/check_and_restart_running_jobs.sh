#!/usr/bin/env bash
# Resubmit the jobs of a campaign that left the queue without their results.
# Run it before collecting: collected results are no longer in the job folders.

usage="./check_and_restart_running_jobs.sh FolderName [queue_name]"

jobFolder=${1%/}
queue=${2:-requeue}

if [ -z "$jobFolder" ]
then
    echo $usage
    exit 1
fi

if [ ! -d "$jobFolder" ]
then
    echo "$jobFolder is not a folder"
    exit 1
fi

# queue_status <job id>: 0 in the queue, 1 not in the queue, 2 unknown
queue_status() {
    local output
    if output=$(squeue --noheader --job "$1" 2>&1); then
        [ -n "$output" ] || return 1
        echo "$output"
        return 0
    fi
    # Slurm forgets finished jobs after a while.
    [[ "$output" == *"Invalid job id"* ]] && return 1
    echo "$output"
    return 2
}

# whether a job has the results of all its events
has_results() {
    local eventsPath=$1 jobId=$2 job first count database event folder found=0
    if [ -f "$eventsPath/collect_job_results.py" ]; then
        # container job: one archive, written only when all events finished
        [ -s "$eventsPath/RESULTS_${jobId}.h5" ] || [ -e "$eventsPath/PARTIAL_COLLECTED" ]
        return
    fi
    if [ -f "$jobFolder/event_plan.tsv" ]; then
        while IFS=$'\t' read -r job first count database; do
            [ "$job" = "$jobId" ] || continue
            found=1
            for ((event = first; event < first + count; event++)); do
                [ -s "$eventsPath/EVENT_RESULTS_${event}/spvn_results_${event}.h5" ] || return 1
            done
        done < "$jobFolder/event_plan.tsv"
        [ $found -eq 1 ]
        return
    fi
    # campaigns generated without an event plan
    for folder in "$eventsPath"/EVENT_RESULTS_*/; do
        [ -d "$folder" ] || continue
        found=1
        event=$(basename "$folder")
        event=${event#EVENT_RESULTS_}
        [ -s "${folder}spvn_results_${event}.h5" ] || return 1
    done
    [ $found -eq 1 ]
}

echo "checking jobs in ${jobFolder}"

status=0
for eventsPath in "$jobFolder"/event_*/
do
    eventsPath=${eventsPath%/}
    [ -f "$eventsPath/submit_job.script" ] || continue
    ijob=$(basename "$eventsPath")
    job_idstr=""
    [ -f "$eventsPath/job_id" ] && job_idstr=$(cat "$eventsPath/job_id")
    if [ -n "$job_idstr" ]; then
        output=$(queue_status "$job_idstr")
        case $? in
            0) echo "$ijob: in the queue: $output"
               continue ;;
            2) echo "$ijob: cannot check job $job_idstr, skipped: $output"
               status=1
               continue ;;
        esac
    fi
    if has_results "$eventsPath" "${ijob#event_}"; then
        echo "$ijob: finished"
        continue
    fi
    echo "$ijob: no complete results, restarting ..."
    if output=$(cd "$eventsPath" && sbatch -q "$queue" submit_job.script); then
        echo "$output" | awk '{print $4}' > "$eventsPath/job_id"
    else
        echo "$ijob: submission failed"
        status=1
    fi
done
exit $status
