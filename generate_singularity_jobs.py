#!/usr/bin/env python3
"""
    This script generate all the running jobs to run with the pre-built
    singularity container
"""

import sys
from os import path, mkdir
import shutil
import argparse
from math import isfinite
from pathlib import Path
from secrets import randbelow, token_hex
from shlex import quote

from utilities.job_generation import (load_parameter_master, minimum_bias_plan,
                                      mpi_layout, mpi_run_and_collect,
                                      staged_job_directory,
                                      uses_minimum_bias_database,
                                      validate_run_parameters,
                                      write_bin_parameters)

support_cluster_list = [
    "wsugrid", "osg", "local", "stampede2", "anvil", "csd3", "nersc", "roihu"
]

# Slurm accounts used when --account is not given
default_account_list = {
    "stampede2": "TG-PHY210068",
    "anvil": "phy210068",
    "csd3": "iris-ip012-CPU",
}

PERLMUTTER_GPU_CPUS = 128  # Slurm counts both hardware threads per core.
PERLMUTTER_GPUS = 4
PERLMUTTER_SHARED_CPUS_PER_GPU = 32


def account_line(account):
    """This function returns the #SBATCH line for the account (none if the
    account is empty)"""
    if account == "":
        return ""
    return "#SBATCH -A {}\n".format(account)


def write_script_header(cluster, script, n_threads, event_id, walltime,
                        working_folder, account="", gpu=False):
    """This function write the header of the job submission script"""
    mem = 4*n_threads
    if cluster == "wsugrid":
        if gpu:
            resources = ("#SBATCH -q gpu\n#SBATCH --constraint=v100\n"
                         "#SBATCH --gres=gpu:1\n#SBATCH --ntasks=1\n"
                         f"#SBATCH --cpus-per-task={n_threads}")
        else:
            resources = ("#SBATCH -q primary\n"
                         "#SBATCH --exclude=asx[1-20],wsu[1-67,71-117]\n"
                         f"#SBATCH -n {n_threads}")
        script.write("""#!/usr/bin/env bash
#SBATCH --job-name event_{0}
{1}
{5}#SBATCH -N 1
#SBATCH --mem={2:.0f}G
#SBATCH -t {3:s}
#SBATCH -e job.err
#SBATCH -o job.log

cd -- {4:s} || exit $?
""".format(event_id, resources, mem, walltime, quote(working_folder),
           account_line(account)))
        if gpu:
            script.write("module load apptainer || exit $?\n")
    elif cluster == "roihu":
        # the event script is run by the job array (submit_jobArr.script)
        script.write("""#!/usr/bin/env bash
""")
    elif cluster in ("local", "osg"):
        script.write("#!/bin/bash")
    elif cluster == "stampede2":
        script.write("""#!/usr/bin/env bash

source $WORK/iEBE-MUSIC/Cluster_supports/Stampede2/bashrc
""")
    elif cluster == "anvil":
        script.write("""#!/usr/bin/env bash

module purge
""")
    elif cluster == "csd3":
        script.write("""#!/usr/bin/env bash

""")
    elif cluster == "nersc":
        script.write("""#!/usr/bin/env bash

""")
    else:
        print("\U0001F6AB  unrecoginzed cluster name :", cluster)
        print("Available options: ", support_cluster_list)
        exit(1)


def generate_Stampede2_mpi_job_script(folder_name, nodeType, n_nodes, n_jobs,
                                      n_threads, walltime, account, launch_folder):
    """This function generates job script for Stampede2"""
    working_folder = folder_name

    if nodeType not in ["skx", "icx", "knl"]:
        nodeType = "skx"

    queueName = '{}-normal'.format(nodeType)
    if nodeType == "knl":
        queueName = 'normal'

    script = open(path.join(working_folder, "submit_MPI_jobs.script"), "w")
    script.write("""#!/bin/bash -l
#SBATCH -J iEBEMUSIC
#SBATCH -o job.o%j
#SBATCH -e job.e%j
#SBATCH -p {0:s}
#SBATCH -N {1:d}
#SBATCH -n {2:d}
#SBATCH --cpus-per-task={4:d}
#SBATCH -t {3:s}
{5}##SBATCH -A TG-PHY200093

set -e
cd -- {6:s}
source $WORK/iEBE-MUSIC/Cluster_supports/Stampede2/bashrc

export OMP_PROC_BIND=true
export OMP_PLACES=threads
export OMP_NUM_THREADS={4:d}

module load ooops
set_io_param_batch $SLURM_JOBID 0 low

""".format(queueName, n_nodes, n_jobs, walltime, n_threads,
           account_line(account), quote(launch_folder)))
    script.write(mpi_run_and_collect(
        "ibrun python3 job_MPI_wrapper.py",
        "collect_events_singularity.sh", "$WORK/RESULTS"))
    script.close()


def generate_Anvil_mpi_job_script(folder_name, queueName, n_nodes, n_jobs, nTaskPerNode,
                                  n_threads, walltime, account, launch_folder):
    """This function generates job script for Anvil"""
    working_folder = folder_name

    if queueName not in ["wholenode", "wide", "shared"]:
        queueName = "wholenode"

    script = open(path.join(working_folder, "submit_MPI_jobs.script"), "w")
    script.write("""#!/bin/bash -l
#SBATCH -J iEBEMUSIC
#SBATCH -o job.o%j
#SBATCH -e job.e%j
#SBATCH -p {0:s}
#SBATCH --nodes={1:d}
#SBATCH --ntasks={6:d}
#SBATCH --ntasks-per-node={2:d}
#SBATCH --cpus-per-task={4:d}
#SBATCH --time={3:s}
{5}
set -e
cd -- {7:s}
source "$PROJECT/iEBE-MUSIC/Cluster_supports/Anvil/bashrc"

export OMP_PROC_BIND=true
export OMP_PLACES=threads
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

""".format(queueName, n_nodes, nTaskPerNode, walltime, n_threads,
           account_line(account), n_jobs, quote(launch_folder)))
    script.write(mpi_run_and_collect(
        "mpirun -np $SLURM_NTASKS python3 job_MPI_wrapper.py",
        "collect_events_singularity.sh", "$PROJECT/RESULTS"))
    script.close()


def generate_csd3_job_array_script(folder_name, queueName, n_jobs, n_threads,
                                   walltime, account, launch_folder):
    """This function generates job script for csd3"""
    working_folder = folder_name

    if queueName not in ["icelake", "icelake-himem", "cclake", "cclake-himem"]:
        queueName = "cclake"

    mem = 3420
    if queueName == "icelake":
        mem = 3380
    elif queueName == 'icelake-himem':
        mem = 6760
    elif queueName == 'cclake-himem':
        mem = 6840

    mem *= n_threads

    script = open(path.join(working_folder, "submit_jobArr.script"), "w")
    script.write("""#!/bin/bash -l
#SBATCH --job-name iEBEMUSIC
{5}#SBATCH --output=job_%A_%a.output
#SBATCH --error=job_%A_%a.error
#SBATCH -p {0:s}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time={1:s}
#SBATCH --cpus-per-task={2:d}
#SBATCH --mem={3:d}mb
#SBATCH --array=0-{4:d}

. /etc/profile.d/modules.sh                # Leave this line (enables the module command)
source /home/ir-shen2/rds/rds-iris-ip012-hCZCEbPdvZ8/chun/iEBE-MUSIC/Cluster_supports/CSD3/bashrc
source /home/ir-shen2/rds/rds-iris-ip012-hCZCEbPdvZ8/chun/venv/bin/activate

cd -- {6:s}/"event_$SLURM_ARRAY_TASK_ID" || exit $?
exec bash submit_job.script

""".format(queueName, walltime, n_threads, mem, n_jobs - 1,
           account_line(account), quote(launch_folder)))
    script.close()


def generate_roihu_job_array_script(folder_name, queueName, n_jobs, n_threads,
                                    mem_per_cpu, walltime, account,
                                    launch_folder):
    """This function generates the job array script for Roihu (CSC)"""
    working_folder = folder_name

    # partitions billed per core; longrun has at most 192 cores per job
    if queueName not in ["small", "longrun", "test"]:
        queueName = "small"

    if account == "":
        print("⚠️  No --account given: submit with "
              "'sbatch --account=<project> submit_jobArr.script' or set "
              "SBATCH_ACCOUNT; Roihu does not accept jobs without a project.")

    script = open(path.join(working_folder, "submit_jobArr.script"), "w")
    script.write("""#!/bin/bash
#SBATCH --job-name=iEBEMUSIC
{0}#SBATCH --partition={1:s}
#SBATCH --output=job_%A_%a.out
#SBATCH --error=job_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={2:d}
#SBATCH --mem-per-cpu={3:g}G
#SBATCH --time={4:s}
#SBATCH --array=0-{5:d}

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

cd -- {6:s}/"event_$SLURM_ARRAY_TASK_ID" || exit $?
exec bash submit_job.script

""".format(account_line(account), queueName, n_threads, mem_per_cpu,
           walltime, n_jobs - 1, quote(launch_folder)))
    script.close()


def shifter_image_name(image):
    """Strip an optional Docker transport prefix from a Shifter image."""
    for prefix in ("docker://", "docker:"):
        if image.startswith(prefix):
            return image[len(prefix):]
    return image


def generate_nersc_mpi_job_script(folder_name, queueName, n_nodes, nTasks,
                                  n_threads, walltime, singularityImage,
                                  account, launch_folder, gpu_tasks_per_node=None):
    """This function generates job script for NERSC"""
    working_folder = folder_name

    singularityImage = shifter_image_name(singularityImage)
    resources = "#SBATCH -C cpu"
    run = ('srun -n "$SLURM_NTASKS" --cpus-per-task="$SLURM_CPUS_PER_TASK" ')
    collector_runtime = ""
    if gpu_tasks_per_node is not None:
        shared = n_nodes == 1 and nTasks <= 2 and n_threads <= PERLMUTTER_SHARED_CPUS_PER_GPU
        if queueName == "shared" and not shared:
            raise ValueError(
                "Perlmutter shared GPU jobs require one or two jobs "
                "on one node with at most 32 CPUs per job")
        if queueName not in ("regular", "shared"):
            queueName = "shared" if shared else "regular"
        resources = ("#SBATCH -C gpu\n#SBATCH --gpus-per-task=1\n"
                     f"#SBATCH --ntasks-per-node={gpu_tasks_per_node}\n"
                     "#SBATCH --module=gpu")
        task = """job="event_${SLURM_PROCID:?SLURM_PROCID is required}"
cd -- "$job" || exit $?
status=0
bash submit_job.script || status=$?
if [ "$status" -ne 0 ]; then
    echo "$job failed with status $status"
fi
exit "$status"
"""
        run += ("--mpi=none --gpus-per-task=1 --cpu-bind=threads "
                "--kill-on-bad-exit=0 --wait=0 bash -c " + quote(task))
        collector_runtime = "shifter --module=none"
    else:
        if queueName not in ("regular", "shared"):
            queueName = "regular"
        run += "python3 job_MPI_wrapper.py"

    script = open(path.join(working_folder, "submit_MPI_jobs.script"), "w")
    script.write("""#!/bin/bash -l
#SBATCH --image=docker:{0:s}
#SBATCH -J iEBEMUSIC
#SBATCH -o job.o%j
#SBATCH -e job.e%j
#SBATCH --qos={1:s}
{8}
#SBATCH --nodes={2:d}
#SBATCH --ntasks={3:d}
#SBATCH --cpus-per-task={5:d}
#SBATCH --time={4:s}
{6}
set -e
cd -- {7:s}
export OMP_PROC_BIND=true
export OMP_PLACES=threads
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

""".format(singularityImage, queueName, n_nodes, nTasks, walltime, n_threads,
           account_line(account), quote(launch_folder), resources))
    # srun does not inherit the CPUs per task from sbatch in all Slurm versions
    script.write(
        mpi_run_and_collect(run,
                            "collect_events_singularity.sh",
                            "$SCRATCH/RESULTS",
                            runtime=collector_runtime))
    script.close()


def generate_event_folders(staging, destination, cluster, job,
                           image, launcher, parameter_file, bayes_file,
                           first_event, n_hydro, n_transport, n_threads, seed,
                           walltime, account, collector, use_cuda, gpu,
                           campaign_id, keep_work, database=None,
                           hydro_threads=0):
    """Stage the inputs and generate a launcher that publishes one archive.

    hydro_threads > 0 asks the launcher to overlap each event's transport
    with the initial state and hydro of the next event.
    """
    event_folder = staging / f"event_{job}"
    event_folder.mkdir()
    launch_folder = destination / event_folder.name
    # The campaign ID keeps node-local folders of other campaigns, including
    # earlier ones at the same path, from being resumed by this one.
    scratch_name = f"playground_{destination.name}_{campaign_id}_{job}"
    scratch = {"stampede2": "/tmp", "csd3": "/local", "wsugrid": "/tmp"}
    if cluster == "roihu":
        work_path = ('"${TMPDIR:?TMPDIR is required on Roihu}"/'
                     + quote(scratch_name))
        runtime = 'apptainer exec --bind="/scratch,/projappl,$TMPDIR"'
    elif cluster == "nersc":
        work_path = quote(scratch_name)
        runtime = "shifter"
    else:
        work_path = quote(path.join(scratch.get(cluster, ""), scratch_name))
        runtime = "apptainer exec" if cluster == "wsugrid" and gpu else "singularity exec"

    node_local = cluster == "roihu" or cluster in scratch
    if cluster == "nersc":
        launch = runtime
    else:
        launch = f"{runtime}{' --nv' if use_cuda else ''} {quote(image)}"
        runtime = f"{runtime} {quote(image)}"

    arguments = [
        quote("./" + launcher.name), '"$work"', quote(parameter_file.name),
        str(first_event), str(n_hydro), str(n_transport), str(n_threads), str(seed),
    ]
    if bayes_file is not None:
        arguments.append(quote(bayes_file.name))
    output = f"RESULTS_{job}.h5"
    expected = f" --expected {n_hydro}"
    partial = f"PARTIAL_{output}"
    collect = f"{runtime} python3 ./collect_job_results.py"

    cleanup = ""
    if node_local and not keep_work:
        cleanup = '        rm -rf -- "$work"\n'
    with (event_folder / "submit_job.script").open("w") as script:
        write_script_header(cluster, script, n_threads, job, walltime,
                            str(launch_folder), account, gpu)
        script.write("\nset -e\n")
        if hydro_threads:
            # The container runtimes pass the environment to the launcher.
            script.write(f"export IEBE_HYDRO_THREADS={hydro_threads}\n")
        if cluster != "wsugrid":
            script.write('cd -- "$(dirname -- "$0")"\n')
        script.write(f"""
if [ -e PARTIAL_COLLECTED ]; then
    echo "The finished events of this job were already collected."
    echo "Remove PARTIAL_COLLECTED to run it again."
    exit 0
fi
if [ -s {output} ] && {collect} {output}{expected}; then
    exit 0
fi
work={work_path}
status=0
{launch} {" ".join(arguments)} || status=$?
if [ "$status" -eq 0 ]; then
    if {collect} {output}{expected} --work "$work"; then
        rm -f {partial}
{cleanup}        exit 0
    fi
    status=1
fi
# Some events failed. Save the finished ones outside the work folder, which
# may be on node-local storage; running the job again resumes or replaces it.
{collect} {partial}{expected} --work "$work" --partial || true
exit "$status"
""")

    for filename in (launcher, parameter_file, collector):
        shutil.copy2(filename, event_folder)
    if database is not None:
        write_bin_parameters(parameter_file, event_folder / parameter_file.name,
                             database)
    launcher_copy = event_folder / launcher.name
    launcher_copy.chmod(launcher_copy.stat().st_mode | 0o100)
    if bayes_file is not None:
        shutil.copy2(bayes_file, event_folder)


def stage_container_parameters(code_package_path,
                               staging,
                               parameter_file,
                               bayes_file,
                               seed,
                               *,
                               gpu=False):
    """Validate model inputs and stage the settings used inside the container."""
    master = load_parameter_master(code_package_path)
    master.update_parameters_dict(str(parameter_file), seed)
    staged_parameters = staging/parameter_file.name
    if gpu:
        gpu_settings = {"gpu_float": 1}
        if ("gpu_backend" not in master.user_parameter_keys
                or master.music_dict.get("gpu_backend") != 2):
            gpu_settings["gpu_backend"] = 3
        master.music_dict.update(gpu_settings)
        override = (
            "\n\n# MUSIC settings selected by --gpu\n"
            f"music_dict = {{**globals().get('music_dict', {{}}), **{gpu_settings!r}}}\n"
        )
        staged_parameters.write_bytes(parameter_file.read_bytes()
                                      + override.encode("ascii"))
    else:
        shutil.copy2(parameter_file, staged_parameters)

    staged_bayes = None
    if bayes_file is not None:
        staged_bayes = staging/bayes_file.name
        if gpu:
            # The launcher reads Bayesian overrides after the Python dictionary.
            with bayes_file.open("rb") as source, staged_bayes.open(
                    "wb") as output:
                for line in source:
                    fields = line.split(None, 1)
                    if not fields or fields[0] not in (b"gpu_backend",
                                                       b"gpu_float"):
                        output.write(line)
        else:
            shutil.copy2(bayes_file, staged_bayes)
        master.update_parameters_bayesian(
            str(staged_bayes if gpu else bayes_file))
    validate_run_parameters(master)
    master.set_derived_settings()
    master.configure_afterburner()
    return master, staged_parameters, staged_bayes


def plan_centrality_bins(staging, parameters, first_event, n_jobs, n_hydro):
    """Assign minimum-bias jobs to centrality bins for the whole campaign.

    Every container generates a single job and cannot do this by itself.
    """
    if not uses_minimum_bias_database(parameters):
        return None
    bins = minimum_bias_plan(parameters.ipglasma_dict["database_name_pattern"],
                             first_event, n_jobs, n_hydro)
    # Do not name this event_*, which marks the job folders.
    with (staging / "centrality_plan.tsv").open("w") as plan_file:
        for job, (label, database, first, count) in enumerate(bins):
            plan_file.write(f"{job}\t{label}\t{first}\t{count}\t{database}\n")
    return bins


def main():
    """This is the main funciton"""
    parser = argparse.ArgumentParser(
        description='\U0000269B Welcome to iEBE-MUSIC package',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('-w',
                        '--working_folder_name',
                        metavar='',
                        type=str,
                        default='playground',
                        help='working folder path')
    parser.add_argument('-c',
                        '--cluster_name',
                        metavar='',
                        type=str,
                        default='local',
                        help='name of the cluster')
    parser.add_argument(
        '--node_type',
        metavar='',
        type=str,
        default='SKX',
        help=('node type or partition (work on stampede2, '
              'Anvil, CSD3, and Roihu; regular/shared QoS on NERSC)'))
    parser.add_argument('--gpu', action='store_true',
                        help=('request one GPU per simulation on Wayne State Grid, '
                              'NERSC or OSG and set MUSIC GPU parameters'))
    parser.add_argument('--pipeline_hydro',
                        action='store_true',
                        help=('run the initial state and hydro of the next '
                              'event while the current event is in iSS and '
                              'transport; meant for --gpu'))
    parser.add_argument('--hydro_threads',
                        metavar='',
                        type=int,
                        default=1,
                        help=('threads for the initial state and hydro with '
                              '--pipeline_hydro; the transport workers use '
                              'the other threads'))
    parser.add_argument('-n',
                        '--n_jobs',
                        metavar='',
                        type=int,
                        default=1,
                        help='number of jobs')
    parser.add_argument('-n_hydro',
                        '--n_hydro_per_job',
                        metavar='',
                        type=int,
                        default=1,
                        help='number of hydro events per job to run')
    parser.add_argument('-n_th',
                        '--n_threads',
                        metavar='',
                        type=int,
                        default=1,
                        help='number of threads used for each job')
    parser.add_argument('-par',
                        '--par_dict',
                        metavar='',
                        type=str,
                        default='parameters_dict_user.py',
                        help='user-defined parameter dictionary file')
    parser.add_argument('-singularity',
                        '--singularity',
                        metavar='',
                        type=str,
                        default='iebe-music_latest.sif',
                        help='path of the singularity image')
    parser.add_argument('-exe',
                        '--executeScript',
                        metavar='',
                        type=str,
                        default='',
                        help=('job running script (default: '
                              'Cluster_supports/Roihu/run_apptainer.sh on '
                              'Roihu, Cluster_supports/WSUgrid/'
                              'run_singularity.sh elsewhere)'))
    parser.add_argument('--account',
                        metavar='',
                        type=str,
                        default='',
                        help=('Slurm account (project); default: {}, none '
                              'on the other clusters'.format(', '.join(
                                  "{} on {}".format(acc, cl) for cl, acc in
                                  default_account_list.items()))))
    parser.add_argument('--mem_per_cpu',
                        metavar='',
                        type=float,
                        default=2.,
                        help=('memory per core in GiB (Roihu; up to 2 GiB '
                              'per core costs no extra billing units)'))
    parser.add_argument('-b',
                        '--bayes_file',
                        metavar='',
                        type=str,
                        default='',
                        help='parameters from bayesian analysis')
    parser.add_argument('-seed',
                        '--random_seed',
                        metavar='',
                        type=int,
                        default='-1',
                        help='Random Seed (-1: according to system time)')
    parser.add_argument('-id',
                        '--job_process_id',
                        metavar='',
                        type=int,
                        default='0',
                        help='Job process id number')
    args = parser.parse_args()

    if len(sys.argv) < 2:
        parser.print_help()
        exit(0)

    cluster = args.cluster_name.lower()
    if cluster not in support_cluster_list:
        parser.error(f"Unknown cluster {args.cluster_name}; choose from "
                     + ", ".join(support_cluster_list))
    if args.gpu and cluster not in ("wsugrid", "nersc", "osg"):
        parser.error("--gpu is supported on wsugrid, nersc, and osg")
    osg_gpu = args.gpu and cluster == "osg"
    if osg_gpu and args.executeScript:
        parser.error("OSG GPU jobs use the built-in launcher for checkpoint and result transfer")
    for option in ("n_jobs", "n_hydro_per_job", "n_threads", "hydro_threads"):
        if getattr(args, option) < 1:
            parser.error(f"--{option} must be positive")
    hydro_threads = args.hydro_threads if args.pipeline_hydro else 0
    if hydro_threads and args.n_threads <= hydro_threads:
        parser.error("--pipeline_hydro needs more --n_threads than "
                     "--hydro_threads to leave threads for transport")
    if args.job_process_id < 0:
        parser.error("--job_process_id must be nonnegative")
    if args.random_seed < -1:
        parser.error("--random_seed must be -1 or nonnegative")
    if not isfinite(args.mem_per_cpu) or args.mem_per_cpu <= 0:
        parser.error("--mem_per_cpu must be finite and positive")

    package_root = Path(__file__).resolve().parent
    destination = Path(path.abspath(args.working_folder_name))
    parameter_file = Path(path.abspath(args.par_dict))
    bayes_file = Path(path.abspath(args.bayes_file)) if args.bayes_file else None
    if args.executeScript:
        launcher = Path(path.abspath(args.executeScript))
    elif cluster == "roihu":
        launcher = package_root / "Cluster_supports/Roihu/run_apptainer.sh"
    else:
        launcher = package_root / "Cluster_supports/WSUgrid/run_singularity.sh"
    collector = package_root / "utilities/collect_job_results.py"

    image = args.singularity
    if osg_gpu:
        from Cluster_supports.OSG.generate_submission_script import (
            resolve_osg_image, validate_campaign_filenames, write_campaign)
        try:
            image = resolve_osg_image(image)
            validate_campaign_filenames(parameter_file, bayes_file)
        except ValueError as error:
            parser.error(str(error))
    elif cluster == "nersc" and args.gpu:
        registry_image = shifter_image_name(image)
        if (not registry_image or registry_image.startswith(("/", "."))
                or registry_image.endswith(".sif") or "://" in registry_image
                or any(char.isspace() for char in registry_image)):
            parser.error("Perlmutter GPU jobs need a Shifter image reference "
                         "such as docker:owner/image:tag")
    elif cluster != "nersc" and "://" not in image:
        image = path.abspath(image)
        if not path.isfile(image):
            parser.error(f"Container image not found: {image}")
    inputs = [parameter_file, launcher, collector]
    if bayes_file is not None:
        inputs.append(bayes_file)
    for filename in inputs:
        if not filename.is_file():
            parser.error(f"Input file not found: {filename}")
    reserved = {"submit_job.script", "PARTIAL_COLLECTED"}
    for filename in inputs:
        if (filename.name in reserved
                or (filename.name.startswith(("RESULTS_", "PARTIAL_RESULTS_"))
                    and filename.suffix == ".h5")):
            parser.error(f"Conflicting job input name: {filename.name}")
        reserved.add(filename.name)

    seed = args.random_seed
    if osg_gpu and seed < 0:
        # OSG jobs need a fixed seed to resume from a checkpoint.
        seed = randbelow(1 << 30)
        print(f"Using random seed {seed} for the OSG campaign")
    account = args.account or default_account_list.get(cluster, "")
    try:
        with staged_job_directory(destination) as staging:
            parameters, staged_parameters, staged_bayes = stage_container_parameters(
                package_root,
                staging,
                parameter_file,
                bayes_file,
                seed,
                gpu=args.gpu)
            bins = plan_centrality_bins(staging, parameters, args.job_process_id,
                                        args.n_jobs, args.n_hydro_per_job)
            if osg_gpu:
                write_campaign(staging,
                               image,
                               staged_parameters,
                               staged_bayes,
                               collector,
                               args.n_jobs,
                               args.n_hydro_per_job,
                               args.n_threads,
                               seed,
                               args.job_process_id,
                               bins,
                               gpu=True,
                               job_name=destination.name,
                               hydro_threads=hydro_threads)
            else:
                walltime = parameters.control_dict["walltime"]
                bind_gpu = args.gpu or parameters.music_dict.get(
                    "gpu_backend", 0) == 3
                n_transport = args.n_threads - hydro_threads
                if args.node_type.lower() == "knl" and not hydro_threads:
                    n_transport = max(1, args.n_threads // 4)
                campaign_id = token_hex(6)
                # the collector does not copy saved initial-state folders
                keep_work = (parameters.control_dict["save_ipglasma_results"]
                             or parameters.control_dict["save_kompost_results"])
                for job in range(args.n_jobs):
                    database = None
                    first_event = args.job_process_id + job*args.n_hydro_per_job
                    n_hydro = args.n_hydro_per_job
                    if bins is not None:
                        _, database, first_event, n_hydro = bins[job]
                    generate_event_folders(staging, destination, cluster, job,
                                           image, launcher, staged_parameters,
                                           staged_bayes, first_event,
                                           n_hydro, n_transport,
                                           args.n_threads, seed,
                                           walltime, account, collector,
                                           bind_gpu, args.gpu, campaign_id,
                                           keep_work, database, hydro_threads)
                generate_batch_scripts(staging, destination, cluster, args,
                                       package_root, walltime, account)
        if osg_gpu:
            print(f"Generated {args.n_jobs} container jobs in {destination}")
            print("Submit with: cd " + quote(str(destination))
                  + " && condor_submit singularity.submit")
            return
        helpers = ["utilities/collect_events_singularity.sh",
                   "utilities/combine_multiple_hdf5.py"]
        if cluster == "wsugrid":
            helpers.append("Cluster_supports/WSUgrid/submit_all_jobs.sh")
        if cluster == "roihu":
            helpers.append("Cluster_supports/Roihu/collect_results.sh")
        for filename in helpers:
            shutil.copy2(package_root / filename, ".")
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(f"Generated {args.n_jobs} container jobs in {destination}")
    if cluster == "roihu":
        submission = destination / "submit_jobArr.script"
        print("Submit with: sbatch " + quote(str(submission)))
    elif cluster == "nersc" and args.gpu:
        print("Submit with: sbatch "
              + quote(str(destination/"submit_MPI_jobs.script")))


def generate_batch_scripts(staging, destination, cluster_name, args,
                           code_package_path, wallTime, account):
    working_folder_name = str(staging)
    n_jobs, n_threads = args.n_jobs, args.n_threads
    node_type = args.node_type.lower()
    launch_folder = str(destination)
    root = Path(code_package_path)
    if cluster_name in ("nersc", "stampede2", "anvil"):
        cluster_folder = {"nersc": "NERSC", "stampede2": "Stampede2",
                          "anvil": "Anvil"}[cluster_name]
        if cluster_name != "nersc" or not args.gpu:
            shutil.copy2(
                root/"Cluster_supports"/cluster_folder/"job_MPI_wrapper.py",
                staging)
        for tool in ("collect_events_singularity.sh", "combine_multiple_hdf5.py",
                     "snapshot_results.py"):
            shutil.copy2(root / "utilities" / tool, staging)

    if cluster_name == "stampede2":
        capacities = {"skx": 96, "knl": 272, "icx": 160}
        n_nodes, _ = mpi_layout(n_jobs, n_threads,
                                capacities.get(node_type, capacities["skx"]))
        generate_Stampede2_mpi_job_script(
            working_folder_name, node_type, n_nodes, n_jobs, n_threads,
            wallTime, account, launch_folder)
    elif cluster_name == "anvil":
        n_nodes, tasks_per_node = mpi_layout(n_jobs, n_threads, 128)
        generate_Anvil_mpi_job_script(
            working_folder_name, node_type, n_nodes, n_jobs, tasks_per_node,
            n_threads, wallTime, account, launch_folder)
    elif cluster_name == "nersc":
        n_nodes, tasks_per_node = mpi_layout(
            n_jobs, n_threads, PERLMUTTER_GPU_CPUS if args.gpu else 256)
        if args.gpu:
            tasks_per_node = min(tasks_per_node, PERLMUTTER_GPUS)
            n_nodes = (n_jobs + tasks_per_node - 1) // tasks_per_node
        generate_nersc_mpi_job_script(working_folder_name, node_type, n_nodes,
                                      n_jobs, n_threads, wallTime,
                                      args.singularity, account, launch_folder,
                                      tasks_per_node if args.gpu else None)
    elif cluster_name == "csd3":
        generate_csd3_job_array_script(
            working_folder_name, node_type, n_jobs, n_threads, wallTime,
            account, launch_folder)
    elif cluster_name == "roihu":
        generate_roihu_job_array_script(
            working_folder_name, node_type, n_jobs, n_threads, args.mem_per_cpu,
            wallTime, account, launch_folder)


if __name__ == "__main__":
    main()
