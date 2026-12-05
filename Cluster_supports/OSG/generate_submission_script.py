#!/usr/bin/env python3
"""This script generates the job submission script on OSG"""


import sys
from os import path
from pathlib import Path
import argparse
from shlex import quote
import shutil

FILENAME = "singularity.submit"
RESOURCE_MONITOR = "measure_job_resources.py"
# MUSIC in the container does not find the GPU on these OSPool devices
EXCLUDED_GPU_DEVICES = ("NVIDIA RTX A5000", )
GPU_REQUESTS = ("request_gpus = 1\ngpus_minimum_capability = 7.0\n"
                "require_gpus = " + " && ".join(
                    f'DeviceName =!= "{name}"'
                    for name in EXCLUDED_GPU_DEVICES) + "\n")


def resolve_osg_image(image):
    """Translate an OSDF storage path into a URL usable by the worker."""
    if image.startswith("/ospool/"):
        image = "osdf://" + image
    elif image.startswith("stash:///"):
        image = "osdf://" + image[len("stash://"):]
    if (not any(char.isspace() for char in image)
            and not any(token in image for token in ('"', "#", "$("))
            and image.startswith(("osdf:///", "/cvmfs/"))
            and not image.startswith("osdf:////") and not image.endswith("/")):
        return image
    raise ValueError(
        "OSG requires an osdf:/// image URL, an /ospool/ storage path, "
        "or a pre-staged /cvmfs/ image. Stage your .sif in your OSDF data "
        "directory before submitting. Convert docker:// images with apptainer pull."
    )


def container_submit_header(image):
    header = f"universe = container\ncontainer_image = {image}\n"
    if image.startswith("/cvmfs/"):
        header += "transfer_container = False\n"
    return header


def submit_file_argument(filename):
    """Quote the worker-side filename using HTCondor's argument syntax."""
    basename = Path(filename).name.replace("'", "''").replace('"', '""')
    return f"'{basename}'"


def validate_campaign_filenames(parameter_file, bayes_file):
    reserved = {
        FILENAME, "run_singularity.sh", "collect_job_results.py", "log",
        RESOURCE_MONITOR, "playground", "checkpoint", "RESULTS.h5"
    }
    for filename in (parameter_file, bayes_file):
        if filename is None:
            continue
        if filename.name in reserved:
            raise ValueError(f"Conflicting OSG job input name: {filename.name}")
        reserved.add(filename.name)


def write_submission_script(folder,
                            image,
                            parameter_file,
                            bayes_file,
                            n_jobs,
                            n_hydro,
                            n_threads,
                            seed,
                            job_name,
                            memory,
                            first_event,
                            bins=None,
                            *,
                            gpu=False,
                            disk=4):
    events = n_hydro if bins is None else "$(n_events)"
    arguments = (f"{submit_file_argument(parameter_file)} $(first_event) "
                 f"{events} {n_threads} {seed}")
    # HTCondor transfers the file of the job's centrality bin by its basename.
    inputs = [parameter_file if bins is None
              else f"centrality_$(centrality)/{parameter_file}"]
    if bayes_file is not None:
        inputs.append(bayes_file)
        arguments += " " + submit_file_argument(bayes_file)
    inputs.extend(("collect_job_results.py", RESOURCE_MONITOR))

    with (folder/FILENAME).open("w") as submit:
        submit.write(container_submit_header(image))
        submit.write(f"""executable = run_singularity.sh
arguments = "{arguments}"
JobBatchName = iEBEMUSIC_{job_name}
+JobDurationCategory = "Medium"

request_cpus = {n_threads}
request_memory = {memory} GB
request_disk = {disk} GB
""")
        if gpu:
            submit.write(GPU_REQUESTS)
        submit.write(f"""
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {", ".join(inputs)}
transfer_output_files = RESULTS.h5
transfer_output_remaps = "RESULTS.h5=RESULTS_$(Process).h5"
checkpoint_exit_code = 85
transfer_checkpoint_files = checkpoint

log = log/job.$(Cluster).$(Process).log
output = log/job.$(Cluster).$(Process).output
stream_output = True
error = log/job.$(Cluster).$(Process).error

max_idle = 1000
periodic_remove = (ExitCode == 73)
periodic_release = ((HoldReasonCode == 13 || HoldReasonCode == 26) && (time() - EnteredCurrentStatus) > 1200 )
on_exit_hold = (ExitBySignal == True) || (ExitCode != 0 && ExitCode != 73)

queue first_event{"" if bins is None else ", n_events, centrality"} from (
""")
        if bins is None:
            for job in range(n_jobs):
                submit.write(f"{first_event + job*n_hydro}\n")
        else:
            for label, _, first, count in bins:
                submit.write(f"{first}, {count}, {label}\n")
        submit.write(")\n")


def write_job_running_script(folder, has_bayes, hydro_threads=0):
    """Write the launcher; hydro_threads > 0 selects the pipelined workflow."""
    filename = folder/"run_singularity.sh"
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

python3 measure_job_resources.py "$$" &
monitor_pid=$!
finish_resource_monitor() {
    kill "$monitor_pid" 2>/dev/null || true
    wait "$monitor_pid" 2>/dev/null || true
    python3 measure_job_resources.py "$$" --final || true
}
trap finish_resource_monitor EXIT

generator=/opt/iEBE-MUSIC/generate_jobs.py
generator_help=$("$generator" --help)
transport_flag=-n_transport
# Older container images expose only the UrQMD-named flag.
if [[ $generator_help != *--n_transport_per_hydro* ]]; then
    transport_flag=-n_urqmd
fi
""")
    script.write(f"""
# Threads for the next event's initial state and hydro, which run while this
# event is in transport (0: run the events in sequence)
hydroThreads={hydro_threads}
""")
    script.write("""nTransport=$nthreads
pipeline=()
if [ "$hydroThreads" -gt 0 ]; then
    if [[ $generator_help == *--pipeline_hydro* ]]; then
        nTransport=$((nthreads - hydroThreads))
        pipeline=(--pipeline_hydro --hydro_threads "$hydroThreads")
    else
        echo "This container image cannot overlap hydro with transport;" \\
             "running the events in sequence" >&2
    fi
fi

args=(-w playground -c OSG -par "$parafile" -id "$processId"
      -n_th "$nthreads" "$transport_flag" "$nTransport" -n_hydro "$nHydroEvents"
      -seed "$seed" --nocopy --continueFlag "${pipeline[@]}")
""")
    if has_bayes:
        script.write('args+=(-b "$6")\n')
    expected_arg = ' --expected "$nHydroEvents"'
    script.write("""
"$generator" "${args[@]}"

shopt -s nullglob
for artifact in checkpoint/EVENT_RESULTS_*; do
    mv -- "$artifact" playground/event_0/
done
if (cd playground/event_0 && bash submit_job.script); then
""")
    script.write(
        f'    python3 collect_job_results.py RESULTS.h5 --work playground{expected_arg}\n'
    )
    script.write(f"""else
    status=$?
    if [ "$status" -eq 71 ] || [ "$status" -eq 73 ]; then
        # Some events failed. Return the finished ones with the failed status.
        python3 collect_job_results.py RESULTS.h5 --work playground{expected_arg} --partial || true
    fi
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
    script.close()
    filename.chmod(filename.stat().st_mode | 0o100)


def write_campaign(folder,
                   image,
                   parameter_file,
                   bayes_file,
                   collector,
                   n_jobs,
                   n_hydro,
                   n_threads,
                   seed,
                   first_event,
                   bins,
                   *,
                   gpu=False,
                   job_name="test",
                   memory_per_job=None,
                   disk_per_job=4,
                   hydro_threads=0):
    """Write a container submit file and launcher for the staged parameters.

    bins holds the centrality bin of every minimum-bias job, or None.
    hydro_threads > 0 overlaps each event's transport with the next hydro.
    disk_per_job is the disk request of every job in GB.
    """
    from utilities.job_generation import write_bin_parameters

    for label, database in {(label, database) for label, database, _, _ in bins or ()}:
        (folder/f"centrality_{label}").mkdir()
        write_bin_parameters(parameter_file,
                             folder/f"centrality_{label}"/parameter_file.name,
                             database)
    shutil.copy2(collector, folder/"collect_job_results.py")
    shutil.copy2(Path(__file__).resolve().with_name(RESOURCE_MONITOR),
                 folder/RESOURCE_MONITOR)
    (folder/"log").mkdir()
    write_job_running_script(folder, bayes_file is not None, hydro_threads)
    memory = 4*n_threads if memory_per_job is None else memory_per_job
    write_submission_script(folder,
                            image,
                            parameter_file.name,
                            bayes_file.name if bayes_file is not None else None,
                            n_jobs,
                            n_hydro,
                            n_threads,
                            seed,
                            job_name,
                            memory,
                            first_event,
                            bins,
                            gpu=gpu,
                            disk=disk_per_job)


def generate_jobs(args):
    """Validate and stage the campaign for the standalone OSG CLI."""
    root = Path(__file__).resolve().parents[2]
    # Direct script execution puts Cluster_supports/OSG on the import path.
    sys.path.insert(0, str(root))
    from generate_singularity_jobs import (plan_centrality_bins,
                                           stage_container_parameters)
    from utilities.job_generation import staged_job_directory

    if not args.param_file:
        raise ValueError("--param_file is required")

    parameter_file = Path(args.param_file).absolute()
    bayes_file = Path(args.bayes_file).absolute() if args.bayes_file else None
    validate_campaign_filenames(parameter_file, bayes_file)
    for filename in (parameter_file, bayes_file):
        if filename is not None and not filename.is_file():
            raise FileNotFoundError(f"Input file not found: {filename}")
    destination = Path(path.abspath(args.working_folder_name))
    if destination.resolve() == Path.cwd():
        raise ValueError(
            "--working_folder_name must point to a separate campaign directory")
    with staged_job_directory(destination) as staging:
        parameters, staged_parameters, staged_bayes = stage_container_parameters(
            root,
            staging,
            parameter_file,
            bayes_file,
            args.random_seed,
            gpu=args.gpu)
        write_campaign(staging,
                       args.singularity_image_path,
                       staged_parameters,
                       staged_bayes,
                       root/"utilities/collect_job_results.py",
                       args.n_jobs,
                       args.n_events_per_job,
                       args.n_threads,
                       args.random_seed,
                       args.job_process_id,
                       plan_centrality_bins(staging, parameters,
                                            args.job_process_id, args.n_jobs,
                                            args.n_events_per_job),
                       gpu=args.gpu,
                       job_name=args.job_name,
                       memory_per_job=args.memory_per_job,
                       disk_per_job=args.disk_per_job,
                       hydro_threads=(args.hydro_threads
                                      if args.pipeline_hydro else 0))
    print(f"Generated {args.n_jobs} jobs in {destination}")
    print(
        f"Submit with: cd {quote(str(destination))} && condor_submit {FILENAME}"
    )


def main():
    parser = argparse.ArgumentParser(
        description='Welcome to OSG script for the iEBE-MUSIC framework',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument(
        '--gpu',
        action='store_true',
        default=False,
        help='request one GPU per job and set MUSIC GPU parameters')
    parser.add_argument(
        '--pipeline_hydro',
        action='store_true',
        help=('run the initial state and hydro of the next event while the '
              'current event is in iSS and transport; meant for --gpu'))
    parser.add_argument(
        '--hydro_threads',
        metavar='',
        type=int,
        default=1,
        help=('threads for the initial state and hydro with --pipeline_hydro; '
              'the transport workers use the other threads'))
    parser.add_argument('-w',
                        '--working_folder_name',
                        default='osg_gpu',
                        help='campaign directory')
    parser.add_argument('-id',
                        '--job_process_id',
                        type=int,
                        default=0,
                        help='first hydro event ID')
    parser.add_argument('-seed',
                        '--random_seed',
                        type=int,
                        default=0,
                        help='base random seed')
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
                        help='OSDF image URL, /ospool/ path, or /cvmfs/ image')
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
        help='memory per job in GB (defaults to 4 per thread)'
    )
    parser.add_argument('-disk',
                        '--disk_per_job',
                        metavar='',
                        type=int,
                        default=4,
                        help='disk request per job in GB')

    if len(sys.argv) < 2:
        parser.print_help()
        exit(0)

    args = parser.parse_args()
    try:
        args.singularity_image_path = resolve_osg_image(
            args.singularity_image_path)
        for option in ("n_jobs", "n_events_per_job", "n_threads",
                       "memory_per_job", "disk_per_job", "hydro_threads"):
            value = getattr(args, option)
            if value is not None and value < 1:
                raise ValueError(f"--{option} must be positive")
        if args.job_process_id < 0:
            raise ValueError("--job_process_id must be nonnegative")
        if args.random_seed < 0:
            raise ValueError("--random_seed must be nonnegative")
        if args.pipeline_hydro and args.n_threads <= args.hydro_threads:
            raise ValueError("--pipeline_hydro needs more --n_threads than "
                             "--hydro_threads to leave threads for transport")
        if "\n" in args.job_name or "\r" in args.job_name:
            raise ValueError("--job_name must be on one line")
        generate_jobs(args)
    except (OSError, ValueError, SyntaxError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
