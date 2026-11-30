#!/usr/bin/env python3
"""This script generates the job submission script on OSG"""


import sys
from os import path, makedirs
from pathlib import Path
import argparse
import random
import shutil

FILENAME = "singularity.submit"

def print_usage():
    """This function prints out help messages"""
    print("Usage: {} ".format(sys.argv[0].split("/")[-1])
          + "Njobs Nevents_per_job N_threads SingularityImage ParameterFile "
          + "jobId [bayes_file]")


def write_submission_script(para_dict_):
    jobName = "iEBEMUSIC_{}".format(para_dict_["job_name"])
    random_seed = random.SystemRandom().randint(0, 10000000)
    imagePathHeader = "osdf://"
    script = open(FILENAME, "w")
    if para_dict_["bayesFlag"]:
        script.write("""universe = vanilla
executable = run_singularity.sh
arguments = {0} $(Process) {1} {2} {3} {4}
""".format(para_dict_["param_file"], para_dict_["n_events_per_job"],
           para_dict_["n_threads"], random_seed, para_dict_["bayes_file"]))
    else:
        script.write("""universe = vanilla
executable = run_singularity.sh
arguments = {0} $(Process) {1} {2} {3}
""".format(para_dict_["param_file"], para_dict_["n_events_per_job"],
           para_dict_["n_threads"], random_seed))
    script.write("""
JobBatchName = {0}

should_transfer_files = YES
WhenToTransferOutput = ON_EXIT

+SingularityImage = "{1}"
Requirements = SINGULARITY_CAN_USE_SIF && StringListIMember("stash", HasFileTransferPluginMethods)
""".format(jobName, imagePathHeader + para_dict_["singularity_image_path"]))

    if para_dict_['bayesFlag']:
        script.write("""
transfer_input_files = {0}, {1}
""".format(para_dict_['param_file'], para_dict_['bayes_file']))
    else:
        script.write("""
transfer_input_files = {0}
""".format(para_dict_['param_file']))

    script.write(
            "transfer_checkpoint_files = playground/event_0/EVENT_RESULTS_$(Process).tar.gz\n")

    script.write("""
transfer_output_files = playground/event_0/EVENT_RESULTS_$(Process)/spvn_results_$(Process).h5

error = log/job.$(Cluster).$(Process).error
output = log/job.$(Cluster).$(Process).output
log = log/job.$(Cluster).$(Process).log

#+JobDurationCategory = "Long"
max_idle = 1000

# remove the failed jobs
periodic_remove = (ExitCode == 73)

# auto release hold jobs if they are caused by data transfer issues on OSG
periodic_release = ((HoldReasonCode == 13 || HoldReasonCode == 26) && (time() - EnteredCurrentStatus) > 1200 )

checkpoint_exit_code = 85

# Send the job to Held state on failure.
on_exit_hold = (ExitBySignal == True) || (ExitCode != 0 && ExitCode != 73)

# The below are good base requirements for first testing jobs on OSG,
# if you don't have a good idea of memory and disk usage.
request_cpus = {0:d}
request_memory = {1:d} GB
request_disk = 2 GB

# Queue one job with the above specifications.
queue {2:d}""".format(para_dict_["n_threads"], para_dict_["memory_per_job"],
                      para_dict_["n_jobs"]))
    script.close()


def write_job_running_script(para_dict_, folder=Path(".")):
    filename = folder / "run_singularity.sh"
    script = filename.open("w")
    script.write("""#!/usr/bin/env bash
set -e

parafile=$1
processId=$2
nHydroEvents=$3
nthreads=$4
seed=$5

# Run the singularity container
export PYTHONIOENCODING=utf-8
export PATH="${PATH}:/usr/lib64/openmpi/bin:/usr/local/gsl/2.5/x86_64/bin"
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH}:/usr/local/lib:/usr/local/gsl/2.5/x86_64/lib64"

printf "Start time: `/bin/date`\\n"
printf "Job is running on node: `/bin/hostname`\\n"
printf "system kernel: `uname -r`\\n"
printf "Job running as user: `/usr/bin/id`\\n"

generator=/opt/iEBE-MUSIC/generate_jobs.py
transport_flag=-n_transport
# Older container images expose only the UrQMD-named flag.
if [[ $("$generator" --help) != *--n_transport_per_hydro* ]]; then
    transport_flag=-n_urqmd
fi

args=(-w playground -c OSG -par "$parafile" -id "$processId"
      -n_th "$nthreads" "$transport_flag" "$nthreads" -n_hydro "$nHydroEvents"
      -seed "$seed" --nocopy --continueFlag)
""")
    if para_dict_["bayesFlag"]:
        script.write('args+=(-b "$6")\n')
    script.write("""
"$generator" "${args[@]}"

""")
    if para_dict_.get("campaign"):
        expected = para_dict_["expected_events"]
        expected_arg = "" if expected is None else f" --expected {expected}"
        script.write("""shopt -s nullglob
for artifact in checkpoint/EVENT_RESULTS_*; do
    mv -- "$artifact" playground/event_0/
done
if (cd playground/event_0 && bash submit_job.script); then
""")
        script.write(f'    exec python3 collect_job_results.py RESULTS.h5 --work playground{expected_arg}\n')
        script.write("""else
    status=$?
    if [ "$status" -eq 85 ]; then
        mkdir -p checkpoint
        for artifact in playground/event_0/EVENT_RESULTS_*; do
            if [ -d "$artifact" ] && [ -f "$artifact.tar.gz" ]; then
                continue
            fi
            mv -- "$artifact" checkpoint/
        done
    fi
    exit "$status"
fi
""")
    else:
        script.write("""
checkpoint="EVENT_RESULTS_${processId}.tar.gz"
if [ -f "$checkpoint" ]; then
    mv -- "$checkpoint" playground/event_0/
fi
cd playground/event_0
exec bash submit_job.script
""")
    script.close()
    filename.chmod(filename.stat().st_mode | 0o100)


def write_gpu_campaign(folder, image, parameter_file, bayes_file, collector,
                       n_jobs, n_hydro, n_threads, seed, first_event,
                       expected_events):
    """Generate a container-universe submit file and its transferred inputs."""
    shutil.copy2(parameter_file, folder / "parameters.py")
    shutil.copy2(collector, folder / "collect_job_results.py")
    inputs = "parameters.py, collect_job_results.py"
    bayes_arg = ""
    if bayes_file is not None:
        shutil.copy2(bayes_file, folder / "bayes.dat")
        inputs += ", bayes.dat"
        bayes_arg = " bayes.dat"

    (folder / "log").mkdir()
    write_job_running_script({
        "bayesFlag": bayes_file is not None,
        "campaign": True,
        "expected_events": expected_events,
    }, folder)
    with (folder / FILENAME).open("w") as submit:
        submit.write(f"""universe = container
container_image = {image}
executable = run_singularity.sh
arguments = parameters.py $(first_event) {n_hydro} {n_threads} {seed}{bayes_arg}

request_cpus = {n_threads}
request_memory = {4*n_threads} GB
request_disk = 8 GB
request_gpus = 1
gpus_minimum_capability = 7.0

should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {inputs}
transfer_output_files = RESULTS.h5
transfer_output_remaps = "RESULTS.h5=RESULTS_$(Process).h5"
checkpoint_exit_code = 85
transfer_checkpoint_files = checkpoint
on_exit_hold = (ExitBySignal == True) || (ExitCode != 0 && ExitCode != 85)

log = log/job.$(Cluster).$(Process).log
output = log/job.$(Cluster).$(Process).out
error = log/job.$(Cluster).$(Process).err

queue first_event from (
""")
        for job in range(n_jobs):
            submit.write(f"{first_event + job*n_hydro}\n")
        submit.write(")\n")


def main(para_dict_):
    write_submission_script(para_dict_)
    write_job_running_script(para_dict_)
    logFolderName = "log"
    if not path.exists(logFolderName):
        makedirs(logFolderName)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description='Welcome to OSG script for the iEBE-MUSIC framework',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument('-n',
                        '--n_jobs',
                        metavar='',
                        type=int,
                        default=1,
                        help='number of jobs')
    parser.add_argument('-nev',
                        '--n_events_per_job',
                        metavar='',
                        type=int,
                        default=1,
                        help='number of events per job')
    parser.add_argument('-nth',
                        '--n_threads',
                        metavar='',
                        type=int,
                        default=1,
                        help='number of threads used for each job')
    parser.add_argument('-singularity',
                        '--singularity_image_path',
                        metavar='',
                        type=str,
                        default="",
                        help='singularity image path')
    parser.add_argument('-param',
                        '--param_file',
                        metavar='',
                        type=str,
                        default="",
                        help='parameter file')
    parser.add_argument('-jobid',
                        '--job_name',
                        metavar='',
                        type=str,
                        default="test",
                        help='job name')
    parser.add_argument('-bayes',
                        '--bayes_file',
                        metavar='',
                        type=str,
                        default="",
                        help='bayes file')
    parser.add_argument('-mem',
                        '--memory_per_job',
                        metavar='',
                        type=int,
                        default="2",
                        help='memory per job (GB)')

    if len(sys.argv) < 2:
        parser.print_help()
        exit(0)

    para_dict = vars(parser.parse_args())

    para_dict["bayesFlag"] = False
    if para_dict["bayes_file"] != "":
        para_dict["bayesFlag"] = True

    main(para_dict)
