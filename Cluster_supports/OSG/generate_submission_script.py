#!/usr/bin/env python3
"""This script generates the job submission script on OSG"""


import sys
from os import path, makedirs
from pathlib import Path
import argparse
import random
from shlex import quote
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


def write_gpu_campaign(folder,
                       image,
                       has_bayes,
                       collector,
                       n_jobs,
                       n_hydro,
                       n_threads,
                       seed,
                       first_event,
                       expected_events,
                       *,
                       job_name=None,
                       memory_per_job=None):
    """Write a container submit file and launcher for the staged parameters."""
    shutil.copy2(collector, folder / "collect_job_results.py")
    inputs = "parameters.py, collect_job_results.py"
    bayes_arg = ""
    if has_bayes:
        inputs += ", bayes.dat"
        bayes_arg = " bayes.dat"

    (folder / "log").mkdir()
    write_job_running_script({
        "bayesFlag": has_bayes,
        "campaign": True,
        "expected_events": expected_events,
    }, folder)
    memory = 4*n_threads if memory_per_job is None else memory_per_job
    with (folder/FILENAME).open("w") as submit:
        submit.write(f"""universe = container
container_image = {image}
executable = run_singularity.sh
arguments = parameters.py $(first_event) {n_hydro} {n_threads} {seed}{bayes_arg}
""")
        if job_name is not None:
            submit.write(f"JobBatchName = iEBEMUSIC_{job_name}\n")
        if image.startswith("/cvmfs/"):
            submit.write("transfer_container = False\n")

        submit.write(f"""
request_cpus = {n_threads}
request_memory = {memory} GB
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


def generate_gpu_jobs(args):
    """Validate and stage the campaign for the standalone OSG CLI."""
    root = Path(__file__).resolve().parents[2]
    # Direct script execution puts Cluster_supports/OSG on the import path.
    sys.path.insert(0, str(root))
    from generate_singularity_jobs import (expected_hydro_events,
                                           stage_container_parameters)
    from utilities.job_generation import staged_job_directory

    if not args.param_file or not args.singularity_image_path:
        raise ValueError(
            "--gpu requires --param_file and --singularity_image_path")
    for option in ("n_jobs", "n_events_per_job", "n_threads", "memory_per_job"):
        value = getattr(args, option)
        if value is not None and value < 1:
            raise ValueError(f"--{option} must be positive")
    first_event = args.job_process_id if args.job_process_id is not None else 0
    if first_event < 0:
        raise ValueError("--job_process_id must be nonnegative")
    if args.random_seed is not None and args.random_seed < 0:
        raise ValueError("--random_seed must be nonnegative")
    if "\n" in args.job_name or "\r" in args.job_name:
        raise ValueError("--job_name must be on one line")

    image = args.singularity_image_path
    if "\n" in image or "\r" in image:
        raise ValueError("--singularity_image_path must be on one line")
    if "://" not in image and not image.startswith("/cvmfs/"):
        image = str(Path(image).absolute())
        if not Path(image).is_file():
            raise FileNotFoundError(f"Container image not found: {image}")

    parameter_file = Path(args.param_file).absolute()
    bayes_file = Path(args.bayes_file).absolute() if args.bayes_file else None
    for filename in (parameter_file, bayes_file):
        if filename is not None and not filename.is_file():
            raise FileNotFoundError(f"Input file not found: {filename}")
    seed = args.random_seed
    if seed is None:
        seed = random.SystemRandom().randint(0, 10000000)
    destination = Path(path.abspath(args.working_folder_name or "osg_gpu"))
    with staged_job_directory(destination) as staging:
        parameters, _, staged_bayes = stage_container_parameters(root,
                                                                 staging,
                                                                 parameter_file,
                                                                 bayes_file,
                                                                 seed,
                                                                 gpu=True,
                                                                 osg_gpu=True)
        write_gpu_campaign(staging,
                           image,
                           staged_bayes is not None,
                           root/"utilities/collect_job_results.py",
                           args.n_jobs,
                           args.n_events_per_job,
                           args.n_threads,
                           seed,
                           first_event,
                           expected_hydro_events(parameters,
                                                 args.n_events_per_job),
                           job_name=args.job_name,
                           memory_per_job=args.memory_per_job)
    print(f"Generated {args.n_jobs} GPU jobs in {destination}")
    print(
        f"Submit with: cd {quote(str(destination))} && condor_submit {FILENAME}"
    )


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

    parser.add_argument(
        '--gpu',
        action='store_true',
        help='request one GPU per job and set MUSIC GPU parameters')
    parser.add_argument('-w',
                        '--working_folder_name',
                        help='GPU campaign directory (defaults to osg_gpu)')
    parser.add_argument(
        '-id',
        '--job_process_id',
        type=int,
        help='first hydro event ID (defaults to 0 for GPU jobs)')
    parser.add_argument(
        '-seed',
        '--random_seed',
        type=int,
        help='base random seed (GPU only, randomly chosen by default)')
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
                        help='CPU OSDF path or GPU container image URL or path')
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
    parser.add_argument(
        '-mem',
        '--memory_per_job',
        metavar='',
        type=int,
        help='memory per job in GB (defaults to 2 for CPU, 4 per thread for GPU)'
    )

    if len(sys.argv) < 2:
        parser.print_help()
        exit(0)

    args = parser.parse_args()
    if args.gpu:
        try:
            generate_gpu_jobs(args)
        except (OSError, ValueError, SyntaxError) as error:
            parser.error(str(error))
        sys.exit(0)
    if (args.working_folder_name is not None or args.job_process_id is not None
            or args.random_seed is not None):
        parser.error("-w, -id and -seed require --gpu")

    para_dict = vars(args)
    if para_dict["memory_per_job"] is None:
        para_dict["memory_per_job"] = 2
    para_dict["bayesFlag"] = False
    if para_dict["bayes_file"] != "":
        para_dict["bayesFlag"] = True

    main(para_dict)
