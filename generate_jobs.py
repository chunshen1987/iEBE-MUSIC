#!/usr/bin/env python3
"""This script generate all the running jobs."""

import sys
from os import path, mkdir, listdir, makedirs, symlink
import shutil
import subprocess
import argparse
from shlex import quote
from hashlib import sha256
import json
from pathlib import Path
import random
from glob import glob
from utilities.job_generation import (load_parameter_master, minimum_bias_plan,
                                      mpi_layout, mpi_run_and_collect,
                                      staged_job_directory,
                                      validate_run_parameters)
from utilities.Pick_EOS_From_File import fetch_an_EOS
from utilities.Pick_QGPviscosity_From_File import fetchShearViscosity1D, fetchBulkViscosity1D

support_cluster_list = [
    'nersc', 'wsugrid', "osg", "local", "guillimin", "mcgill", 'stampede2',
    "anvil"
]


def write_script_header(cluster, script, n_threads, event_id, walltime,
                        working_folder):
    """This function write the header of the job submission script"""
    mem = 4*n_threads
    if cluster == "nersc":
        script.write("""#!/bin/bash -l
#SBATCH -p shared
#SBATCH -n 1
#SBATCH -J {0:s}
#SBATCH -t {1:s}
#SBATCH -L SCRATCH
""".format(event_id, walltime))
    elif cluster == "guillimin":
        script.write("""#!/usr/bin/env bash
#PBS -N {0:s}
#PBS -l nodes=1:ppn={1:d}
#PBS -l walltime={2:s}
#PBS -S /bin/bash
#PBS -e test.err
#PBS -o test.log
#PBS -A cqn-654-ad
#PBS -q sw
#PBS -d {3:s}
""".format(event_id, n_threads, walltime, working_folder))
    elif cluster == "mcgill":
        script.write("""#!/usr/bin/env bash
#PBS -N {0:s}
#PBS -l nodes=1:ppn={1:d}:irulan
#PBS -l walltime={2:s}
#PBS -S /bin/bash
#PBS -e test.err
#PBS -o test.log
#PBS -d {3:s}
""".format(event_id, n_threads, walltime, working_folder))
    elif cluster == "wsugrid":
        script.write("""#!/usr/bin/env bash
#SBATCH --job-name {0:s}
#SBATCH -q primary
#SBATCH -N 1
#SBATCH -n {1:d}
#SBATCH --mem={2:.0f}G
#SBATCH -t {3:s}
#SBATCH -e job.err
#SBATCH -o job.log

cd -- {4:s} || exit $?
""".format(event_id, n_threads, mem, walltime, quote(working_folder)))
    elif cluster == "stampede2":
        script.write("""#!/usr/bin/env bash

source $WORK/iEBE-MUSIC/Cluster_supports/Stampede2/bashrc
""")
    elif cluster == "anvil":
        script.write("""#!/usr/bin/env bash

source $PROJECT/iEBE-MUSIC/Cluster_supports/Anvil/bashrc
""")
    elif cluster in ("local", "osg"):
        script.write("#!/bin/bash")
    else:
        print("\U0001F6AB  unrecoginzed cluster name :", cluster)
        print("Available options: ", support_cluster_list)
        exit(1)


def generate_Stampede2_mpi_job_script(folder_name, nodeType, n_nodes, n_jobs,
                                      n_threads, walltime, launch_folder):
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
#SBATCH -A TG-PHY210068
##SBATCH -A TG-PHY200093

set -e
cd -- {5:s}
source $WORK/iEBE-MUSIC/Cluster_supports/Stampede2/bashrc

export OMP_PROC_BIND=true
export OMP_PLACES=threads
export OMP_NUM_THREADS={4:d}

module load ooops
set_io_param_batch $SLURM_JOBID 0 low

""".format(queueName, n_nodes, n_jobs, walltime, n_threads,
           quote(launch_folder)))
    script.write(mpi_run_and_collect(
        "ibrun python3 job_MPI_wrapper.py",
        "collect_events.sh", "$WORK/RESULTS"))
    script.close()


def generate_Anvil_mpi_job_script(folder_name, queueName, n_nodes, n_jobs, nTaskPerNode,
                                  n_threads, walltime, launch_folder):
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
#SBATCH --ntasks={5:d}
#SBATCH --ntasks-per-node={2:d}
#SBATCH --cpus-per-task={4:d}
#SBATCH --time={3:s}
#SBATCH -A phy210068

set -e
cd -- {6:s}
source "$PROJECT/iEBE-MUSIC/Cluster_supports/Anvil/bashrc"

export OMP_PROC_BIND=true
export OMP_PLACES=threads
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

""".format(queueName, n_nodes, nTaskPerNode, walltime, n_threads,
           n_jobs, quote(launch_folder)))
    script.write(mpi_run_and_collect(
        "mpirun -np $SLURM_NTASKS python3 job_MPI_wrapper.py",
        "collect_events.sh", "$PROJECT/RESULTS"))
    script.close()


def generate_nersc_mpi_job_script(folder_name, n_nodes, n_jobs, n_threads,
                                  tasks_per_node, walltime, launch_folder):
    """Generate a single Slurm step so MPI ranks index distinct jobs."""
    with open(path.join(folder_name, "submit_MPI_jobs.script"), "w") as script:
        script.write(f"""#!/bin/bash -l
#SBATCH --qos=regular
#SBATCH -N {n_nodes}
#SBATCH --ntasks={n_jobs}
#SBATCH --ntasks-per-node={tasks_per_node}
#SBATCH --cpus-per-task={n_threads}
#SBATCH -A m1820
#SBATCH -J music
#SBATCH -t {walltime}
#SBATCH -L SCRATCH
#SBATCH -C cpu
#SBATCH --mail-type=ALL
#SBATCH --mail-user=chunshen1987@gmail.com

set -e
cd -- {quote(launch_folder)}
export OMP_PROC_BIND=true
export OMP_PLACES=threads
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
# srun does not inherit the CPUs per task from sbatch in all Slurm versions
exec srun --cpus-per-task="$SLURM_CPUS_PER_TASK" python3 job_MPI_wrapper.py
""")


def generate_full_job_script(cluster_name, folder_name, database, initial_type,
                             n_hydro, ev0_id, n_transport, n_threads, para_dict,
                             afterburner_type, launch_folder=None,
                             pipeline_hydro=False):
    """Generate the driver invocation for a job.

    With pipeline_hydro, the driver runs the initial state and hydro of the
    next event while the current one is sampled and analyzed.
    """
    launch_folder = launch_folder or folder_name
    control = para_dict.control_dict
    walltime = control.get("walltime", "100:00:00")
    kompost_tag = getattr(para_dict, "kompost_dict", {}).get(
        "KoMPoSTInputs", {}).get("OutputFileTag", "ekt")
    arguments = (
        quote(initial_type), quote(database), str(n_hydro), str(ev0_id),
        str(n_transport), str(n_threads), str(control["save_ipglasma_results"]),
        str(control["save_kompost_results"]), str(control["save_hydro_surfaces"]),
        str(control["save_UrQMD_files"]), '"$seed_add"',
        str(control["compute_polarization"]),
        str(control["compute_photon_emission"]), str(cluster_name == "osg"),
        quote(afterburner_type), quote(kompost_tag),
    ) + (("--pipeline_hydro",) if pipeline_hydro else ())
    centrality_bins = control.get("averaged_source_centrality_bins")
    if centrality_bins is not None:
        arguments += ("--centrality_bins="
                      + ",".join(f"{cen_min:g}:{cen_max:g}"
                                 for cen_min, cen_max in centrality_bins),)
    with open(path.join(folder_name, "submit_job.script"), "w") as script:
        write_script_header(cluster_name, script, n_threads,
                            path.basename(folder_name), walltime, launch_folder)
        if cluster_name in ("local", "osg"):
            script.write('\ncd -- "$(dirname -- "$0")" || exit $?\n')
        script.write('\nseed_add=${1:-0}\n')
        script.write("exec python3 hydro_plus_transport_driver.py "
                     + " ".join(arguments) + "\n")


def generate_script_ipglasma(folder_name, nthreads, event_id, logfile):
    """This function generates script for IPGlasma simulation"""
    working_folder = folder_name

    script = open(path.join(working_folder, "run_ipglasma.sh"), "w")

    results_folder = 'ipglasma_results'
    script.write("""#!/bin/bash

results_folder={0:s}
evid=$1

(
set -e -o pipefail
cd ipglasma

mkdir -p $results_folder
rm -fr $results_folder/*
rm -f *.dat

""".format(results_folder))

    if nthreads > 0:
        script.write("""
export OMP_NUM_THREADS={0:d}
""".format(nthreads))

    script.write("""
# with a fixed seed N, each event gets its own seed N*1000000 + event id
# (all events of a job use the same input file); -1 draws a random seed
seed=$(awk '$1 == "seed" {print $2}' input)
if [ "$seed" -ge 0 ]; then
    sed "s/^seed .*/seed  $((seed*1000000 + evid))/" input > input_event
else
    cp input input_event
fi
""")

    script.write("""
# IPGlasma evolution (run 1 event)
./ipglasma input_event 2>&1 {0}
""".format(logfile))

    script.write("""
shopt -s nullglob
for ifile in *.dat
do
    filename=$(echo ${ifile} | sed "s/0.dat/${evid}.dat/")
    cat ${ifile} | sed 's$N/A$0.0$g' | sed 's/Q_s/#Q_s/' > $results_folder/${filename}
    rm -fr ${ifile}
done
for logfile in run.log run.err
do
    if [ -f "$logfile" ]; then
        mv "$logfile" "$results_folder/"
    fi
done
)
""")
    script.close()


def generate_script_kompost(folder_name, nthreads, logfile):
    """This function generates script for KoMPoST simulation"""

    working_folder = folder_name

    script = open(path.join(working_folder, "run_kompost.sh"), "w")

    hydro_results_folder = 'kompost_results'
    script.write("""#!/bin/bash

results_folder={0:s}

(
set -e -o pipefail
cd kompost

mkdir -p $results_folder
rm -fr $results_folder/*

""".format(hydro_results_folder))

    if nthreads > 0:
        script.write("""
export OMP_NUM_THREADS={0:d}
""".format(nthreads))

    script.write("""
# KoMPoST EKT evolution
./KoMPoST.exe setup.ini 2>&1 {0}
mv *.txt $results_folder
)
""".format(logfile))

    script.close()


def generate_script_hydro(folder_name, nthreads, debugFlag):
    """This function generates script for hydro simulation"""
    working_folder = folder_name

    script = open(path.join(working_folder, "run_hydro.sh"), "w")

    hydro_results_folder = 'hydro_results'
    script.write("""#!/bin/bash

results_folder={0:s}

(
set -e -o pipefail
cd MUSIC

rm -fr *.dat
rm -fr $results_folder results

""".format(hydro_results_folder))

    if nthreads > 0:
        script.write("""
export OMP_NUM_THREADS={0:d}
""".format(nthreads))

    script.write("""
# MUSIC writes the thermal photon and dilepton spectra to results/
collect_emission() {
    if [ -d results ]; then
        shopt -s nullglob dotglob
        local outputs=(results/*)
        if [ ${#outputs[@]} -gt 0 ]; then
            mv "${outputs[@]}" "$results_folder"/
        fi
        rmdir results
    fi
}
""")

    if debugFlag:
        script.write("""
# hydro evolution
hydro_status=0
./MUSIChydro music_input_mode_2 2>&1 | tee run.log || hydro_status=$?
./sweeper.sh "$results_folder"
collect_emission
exit "$hydro_status"
)
""")
    else:
        script.write("""
# hydro evolution
hydro_status=0
./MUSIChydro music_input_mode_2 > run.log 2>run.err || hydro_status=$?
./sweeper.sh "$results_folder"
collect_emission
exit "$hydro_status"
)
""")

    script.close()


def generate_script_spinPol(folder_name, nthreads, logfile):
    """This function generates script for spin polarization"""
    working_folder = folder_name

    script = open(path.join(working_folder, "run_spinPol.sh"), "w")
    script.write("""#!/bin/bash

unalias ls 2>/dev/null

SubEventId=$1

(
set -e -o pipefail
cd Trasport_ev_$SubEventId

mkdir -p transport_results
rm -fr transport_results/*

export OMP_NUM_THREADS={0:d}

cd iSS
mkdir -p results
rm -fr results/*
mv ../hydro_event/surface.dat results/surface.dat
mv ../hydro_event/music_input results/music_input
if [ -f ../hydro_event/spectators.dat ]; then
    mv ../hydro_event/spectators.dat results/spectators.dat
fi

""".format(nthreads))
    script.write("./iSS.e 2>&1 {0}\n".format(logfile))
    script.write("""

rm -fr ../hydro_event
)
""")
    script.close()


def generate_script_afterburner(folder_name, HBT_flag, nIter: int,
                                logfile: str, *, gzip_output=False):
    """Run iSS sampling and its configured afterburner in each worker.

    The driver passes the event seed as the second argument. Without it, the
    script starts from randomSeed in the iSS parameter file.
    """
    working_folder = folder_name

    script = open(path.join(working_folder, "run_afterburner.sh"), "w")
    script.write("""#!/bin/bash

unalias ls 2>/dev/null

SubEventId=$1
eventSeed=$2

(
set -e -o pipefail
cd Trasport_ev_$SubEventId

mkdir -p transport_results
rm -fr transport_results/*

surfaceFile=`ls hydro_event | grep "surface"`
""")
    samples = "particle_samples.gz" if gzip_output else "particle_samples.bin"
    particles = "particle_samples.gz" if gzip_output else "particle_list.bin"
    script.write(f"samples={samples}\nparticles={particles}\nnIter={nIter}\n")
    script.write("for ((iev = 0; iev < nIter; ++iev)); do\n")
    script.write("""
    export OMP_NUM_THREADS=1
    cd iSS
    RANDOMSEED=${eventSeed:-$(awk '$1 == "randomSeed" {print int($3)}' iSS_parameters.dat)}
    if [ "$RANDOMSEED" -ge 0 ]; then
        # a distinct seed in [1, 2^30] for every worker and iteration
        RANDOMSEED=$((1 + (RANDOMSEED + (1 << 30) - 1 + (SubEventId*nIter + iev)*0x9E3779B1) % (1 << 30)))
    else
        RANDOMSEED=-1
    fi
    mkdir -p results
    rm -fr results/*
    ln -s ../../hydro_event/${surfaceFile} results/surface.dat
    cp ../hydro_event/music_input results/music_input
    if [ -f ../hydro_event/spectators.dat ]; then
        cp ../hydro_event/spectators.dat results/spectators.dat
    fi
    rm -f "$samples"
    if [ $SubEventId = "0" ] && [ $iev -eq "0" ]; then
    """)
    script.write("    ./iSS.e randomSeed=$RANDOMSEED 2>&1 {0}".format(logfile))
    script.write("""
    else
        ./iSS.e randomSeed=$RANDOMSEED > run.log 2>&1
    fi
    """)
    script.write(f"echo nIter: $iev 2>&1 {logfile}")

    script.write("""
    test -s "$samples"
    if [ "$iev" -eq 0 ]; then
        mv "$samples" "../transport_results/$particles"
    else
        cat "$samples" >> "../transport_results/$particles"
        rm -f "$samples"
    fi
    cd ..
done
""")
    if HBT_flag:
        script.write("""
    cd hadronic_afterburner_toolkit
    if [ -f ../../hadronic_afterburner_toolkit/rapidity_shift.dat ]; then
        ln -sf ../../hadronic_afterburner_toolkit/rapidity_shift.dat rapidity_shift.dat
    fi
    mkdir -p results
    cd results; rm -fr *
    ln -s "../../transport_results/$particles" "$particles"
    cd ..
""")
        script.write('    if [ $SubEventId = "0" ]; then\n')
        script.write(
            "        ./hadronic_afterburner_tools.e analyze_flow=0 analyze_HBT=1 particle_monval=211 distinguish_isospin=1 event_buffer_size=500000 2>&1 {0}\n"
            .format(logfile))
        script.write("    else\n")
        script.write(
            "        ./hadronic_afterburner_tools.e analyze_flow=0 analyze_HBT=1 particle_monval=211 distinguish_isospin=1 event_buffer_size=500000 >> run.log\n"
        )
        script.write("    fi\n")
        script.write("    mv results/HBT* ../transport_results/ \n")
    script.write("""
    rm -fr hydro_event
)
""")
    script.close()


def generate_script_analyze_spvn(folder_name, logfile):
    """This function generates script for analysis"""
    working_folder = folder_name

    script = open(path.join(working_folder, "run_analysis_spvn.sh"), "w")
    script.write("""#!/bin/bash

(
set -e -o pipefail
    cd hadronic_afterburner_toolkit
""")
    script.write(
        "   ./hadronic_afterburner_tools.e analyze_HBT=0 2>&1 {0}\n".format(
            logfile))
    script.write(")\n")
    script.close()


def link_package_files(source, destination, filenames, relative):
    """Link installed runtime files and fail during generation if they are missing."""
    for filename in filenames:
        target = path.join(source, filename)
        if not path.exists(target):
            raise FileNotFoundError(f"Missing runtime file {target}. "
                                    "Build the code packages in codes/ first.")
        symlink(path.relpath(target, destination) if relative else target,
                path.join(destination, filename))


def link_analysis_files(code_path, destination, afterburner_type, relative):
    toolkit = Path(code_path, "hadronic_afterburner_toolkit_code")
    if afterburner_type != "jam":
        link_package_files(toolkit, destination,
                           ("hadronic_afterburner_tools.e", "EOS"), relative)
        return

    link_package_files(toolkit, destination, ("hadronic_afterburner_tools.e",),
                       relative)
    eos = Path(destination, "EOS")
    eos.mkdir()
    link_package_files(toolkit / "EOS", eos, ("selected_resonances_list.dat",),
                       relative)
    link_package_files(Path(code_path, "iSS_code", "iSS_tables"), eos,
                       ("pdg-JAM.dat",), relative)
    (eos / "pdg-JAM.dat").rename(eos / "pdg.dat")


def generate_event_folders(initial_condition_database, initial_condition_type,
                           package_root_path, code_path, working_folder,
                           cluster_name, event_id, event_id_offset,
                           n_hydro_per_job, n_transport_per_hydro, n_threads,
                           para_dict, afterburner_type: str,
                           EOSType: int, EOSId: int, EOSFileName: str,
                           debugFlag: bool, launch_folder, hydro_threads=None):
    """Create an event folder in the staging tree.

    hydro_threads selects the pipelined workflow. The initial state, KoMPoST
    and MUSIC (with its in-memory photon emission) then use hydro_threads
    OpenMP threads, and the spin stage that runs alongside them uses the
    remaining n_threads.
    """
    producer_threads = n_threads if hydro_threads is None else hydro_threads
    consumer_threads = (n_threads if hydro_threads is None else n_threads
                        - hydro_threads)
    relative_links = code_path == path.join(working_folder, "codes")
    event_folder = path.join(working_folder, 'event_%d' % event_id)
    param_folder = path.join(working_folder, 'model_parameters')
    mkdir(event_folder)
    shutil.copy(path.join(code_path, 'hydro_plus_transport_driver.py'),
                event_folder)
    shutil.copy(
        path.join(package_root_path, 'utilities', 'IPGlasma_database',
                  'fetch_IPGlasma_event_from_hdf5_database.py'), event_folder)
    shutil.copy(
        path.join(package_root_path, 'utilities', '3DMCGlauber_database',
                  'fetch_3DMCGlauber_event_from_hdf5_database.py'),
        event_folder)

    logfile = ""
    if not debugFlag:
        logfile = " >> run.log"

    if (initial_condition_database == "self"
            or initial_condition_database == "fixCentrality"):
        if "3DMCGlauber" in initial_condition_type:
            mkdir(path.join(event_folder, '3dMCGlauber'))
            shutil.copyfile(path.join(param_folder, '3dMCGlauber/input'),
                            path.join(event_folder, '3dMCGlauber/input'))
            link_package_files(path.join(code_path, "3dMCGlauber_code"),
                               path.join(event_folder, "3dMCGlauber"),
                               ("3dMCGlb.e", "eps09", "tables"), relative_links)
        elif initial_condition_type in ("IPGlasma", "IPGlasma+KoMPoST"):
            generate_script_ipglasma(event_folder, producer_threads, event_id,
                                     logfile)
            mkdir(path.join(event_folder, 'ipglasma'))
            shutil.copyfile(path.join(param_folder, 'IPGlasma/input'),
                            path.join(event_folder, 'ipglasma/input'))
            link_list = [
                'qs2Adj_vs_Tp_vs_Y_240.in',
                'utilities',
                'ipglasma',
                'nucleusConfigurations',
                'tables',
            ]
            link_package_files(path.join(code_path, "ipglasma_code"),
                               path.join(event_folder, "ipglasma"),
                               link_list, relative_links)

    generate_full_job_script(cluster_name, event_folder,
                             initial_condition_database, initial_condition_type,
                             n_hydro_per_job, event_id_offset,
                             n_transport_per_hydro, n_threads, para_dict,
                             afterburner_type,
                             path.join(launch_folder,
                                       path.basename(event_folder)),
                             pipeline_hydro=hydro_threads is not None)

    if initial_condition_type == "IPGlasma+KoMPoST":
        generate_script_kompost(event_folder, producer_threads, logfile)
        mkdir(path.join(event_folder, 'kompost'))
        shutil.copyfile(path.join(param_folder, 'KoMPoST/setup.ini'),
                        path.join(event_folder, 'kompost/setup.ini'))
        link_package_files(path.join(code_path, "kompost_code"),
                           path.join(event_folder, "kompost"),
                           ("EKT", "KoMPoST.exe"), relative_links)

    # MUSIC
    generate_script_hydro(event_folder, producer_threads, debugFlag)

    shutil.copytree(path.join(code_path, 'MUSIC'),
                    path.join(event_folder, 'MUSIC'))
    shutil.copyfile(path.join(param_folder, 'MUSIC/music_input_mode_2'),
                    path.join(event_folder, 'MUSIC/music_input_mode_2'))
    link_package_files(path.join(code_path, "MUSIC_code"),
                       path.join(event_folder, "MUSIC"), ("MUSIChydro",),
                       relative_links)
    targetFile = path.join(code_path, 'MUSIC_code/EOS')
    desLoc = path.join(event_folder, "MUSIC/EOS")
    makedirs(desLoc, exist_ok=True)
    for item in listdir(targetFile):
        src = path.join(targetFile, item)
        dst = path.join(desLoc, item)
        if path.lexists(dst):
            continue
        try:
            link_package_files(targetFile, desLoc, (item,), relative_links)
        except OSError:
            if path.isdir(src):
                shutil.copytree(src, dst, dirs_exist_ok=True)
            else:
                shutil.copy2(src, dst)
    if EOSType == 42:
        eosDatabase = path.join(package_root_path, 'EOS_database', EOSFileName)
        # Write into the job folder, not into the shared current folder.
        eosFileName = fetch_an_EOS(eosDatabase, EOSId, event_folder)
        shutil.move(eosFileName,
                    path.join(event_folder, "MUSIC/EOS/EoS_1DGen.bin"))
        shearFileName = fetchShearViscosity1D(
            path.join(package_root_path, 'EOS_database', 'eta_s.pkl'), EOSId,
            event_folder)
        bulkFileName = fetchBulkViscosity1D(
            path.join(package_root_path, 'EOS_database', 'zeta_s.pkl'), EOSId,
            event_folder)
        shutil.move(shearFileName,
                    path.join(event_folder, "MUSIC/EOS/shear_1DGen.bin"))
        shutil.move(bulkFileName,
                    path.join(event_folder, "MUSIC/EOS/bulk_1DGen.bin"))

    if para_dict.control_dict['compute_photon_emission']:
        # MUSIC computes the photons in memory. It reads the photon parameter
        # file and the rate tables in ph_rates/ from its run folder, and
        # only without them falls back to the copies in its build folder,
        # which the container images remove. Link the staged tables.
        if not path.isdir(path.join(code_path, "MUSIC_code", "ph_rates")):
            raise ValueError(
                "compute_photon_emission needs MUSIC built with photon "
                "emission (codes/MUSIC_code/ph_rates is missing)")
        # Not a *.dat file in the MUSIC folder, which sweeper.sh moves
        # into the results after each event (default photonParameters.input).
        emission_file = path.join(
            event_folder, "MUSIC",
            str(para_dict.music_dict['emission_parameter_file']))
        makedirs(path.dirname(emission_file), exist_ok=True)
        shutil.copyfile(
            path.join(param_folder, 'photonEmission_hydroInterface',
                      'photonParameters.input'), emission_file)
        link_package_files(path.join(code_path, "MUSIC_code"),
                           path.join(event_folder, "MUSIC"), ("ph_rates",),
                           relative_links)

    HBT_flag = para_dict.hadronic_afterburner_toolkit_dict["analyze_HBT"] == 1
    afterburner_nIter = para_dict.control_dict["afterburner_nIter"]

    if para_dict.control_dict['compute_polarization']:
        generate_script_spinPol(event_folder, consumer_threads, logfile)

    generate_script_afterburner(
        event_folder, HBT_flag, afterburner_nIter, logfile,
        gzip_output=para_dict.iss_dict["use_gzip_format"] != 0)

    generate_script_analyze_spvn(event_folder, logfile)

    n_transport_folders = n_transport_per_hydro
    if para_dict.control_dict['compute_polarization']:
        n_transport_folders += 1
    for iev in range(n_transport_folders):
        sub_event_folder = path.join(working_folder,
                                     'event_{}'.format(event_id),
                                     'Trasport_ev_{}'.format(iev))
        mkdir(sub_event_folder)
        mkdir(path.join(sub_event_folder, 'iSS'))
        iSSParamFile = 'iSS/iSS_parameters.dat'
        shutil.copyfile(path.join(param_folder, iSSParamFile),
                        path.join(sub_event_folder, iSSParamFile))
        if para_dict.control_dict['compute_polarization']:
            sampler = Path(sub_event_folder, iSSParamFile)
            disabled = (
                {"MC_sampling", "run_urqmd_in_memory", "run_smash_in_memory",
                 "run_jam_in_memory"}
                if iev == n_transport_per_hydro else {"calculate_polarization"})
            lines = sampler.read_text().splitlines(keepends=True)
            worker_settings = []
            for line in lines:
                setting = line.partition("=")[0].strip()
                worker_settings.append(f"{setting} = 0\n" if setting in disabled
                                       else line)
            sampler.write_text("".join(worker_settings))

        link_package_files(path.join(code_path, "iSS_code"),
                           path.join(sub_event_folder, "iSS"),
                           ("iSS_tables", "iSS.e"), relative_links)
        if HBT_flag:
            shutil.copytree(
                path.join(code_path, 'hadronic_afterburner_toolkit'),
                path.join(sub_event_folder, 'hadronic_afterburner_toolkit'))
            shutil.copyfile(
                path.join(param_folder,
                          'hadronic_afterburner_toolkit/parameters.dat'),
                path.join(sub_event_folder,
                          'hadronic_afterburner_toolkit/parameters.dat'))
            link_analysis_files(
                code_path, path.join(sub_event_folder, "hadronic_afterburner_toolkit"),
                afterburner_type, relative_links)
    shutil.copytree(path.join(code_path, 'hadronic_afterburner_toolkit'),
                    path.join(event_folder, 'hadronic_afterburner_toolkit'))
    shutil.copyfile(
        path.join(param_folder, 'hadronic_afterburner_toolkit/parameters.dat'),
        path.join(event_folder, 'hadronic_afterburner_toolkit/parameters.dat'))
    link_analysis_files(
        code_path, path.join(event_folder, "hadronic_afterburner_toolkit"),
        afterburner_type, relative_links)


def initial_condition_jobs(parameters, first_event, n_jobs, n_hydro):
    """Resolve database paths and event ranges before generating a job tree."""
    initial_type = parameters.control_dict["initial_state_type"]
    ipglasma = initial_type in ("IPGlasma", "IPGlasma+KoMPoST")
    if ipglasma:
        mode = parameters.ipglasma_dict["type"]
        database = ("self" if mode == "self"
                    else parameters.ipglasma_dict["database_name_pattern"])
    else:
        mode = ""
        database = parameters.mcglauber_dict["database_name"]
    if database in ("self", "fixCentrality"):
        if initial_type == "3DMCGlauber_consttau":
            raise ValueError("3DMCGlauber_consttau requires a thickness directory")
        return [(database, first_event + job*n_hydro, n_hydro)
                for job in range(n_jobs)]

    database = path.abspath(database)
    if initial_type == "3DMCGlauber_consttau":
        thickness = sorted(glob(path.join(database, "nuclear_thickness_TA_*.dat")))
        stop = first_event + n_jobs*n_hydro
        if stop > len(thickness):
            raise ValueError(f"Requested thickness events through {stop - 1}, "
                             f"but found {len(thickness)} TA files in {database}")
        for filename in thickness[first_event:stop]:
            counterpart = path.join(database, path.basename(filename).replace(
                "nuclear_thickness_TA_", "nuclear_thickness_TB_", 1))
            if not path.isfile(counterpart):
                raise FileNotFoundError(f"Missing thickness input {counterpart}")
        return [(database, first_event + job*n_hydro, n_hydro)
                for job in range(n_jobs)]
    if initial_type == "3DMCGlauber_participants":
        raise ValueError("3DMCGlauber_participants requires self or fixCentrality")

    if mode == "minimumbias":
        jobs = [(job_database, first, count) for _, job_database, first, count
                in minimum_bias_plan(database, first_event, n_jobs, n_hydro)]
    else:
        # With type fixed, a placeholder in the pattern is filled with XXX.
        job_database = database.format("XXX") if ipglasma else database
        jobs = [(job_database, first_event + job*n_hydro, n_hydro)
                for job in range(n_jobs)]
    for job_database, _, _ in jobs:
        if not path.isfile(job_database):
            raise FileNotFoundError(f"Initial condition database not found: {job_database}")
    return jobs


def campaign_inputs(args, parameter_file, bayes_file):
    """Record the inputs that must agree when reusing a generated campaign."""
    options = ("cluster_name", "node_type", "n_jobs", "n_hydro_per_job",
               "n_transport_per_hydro", "n_threads", "job_process_id",
               "random_seed", "nocopy")
    recorded = {name: getattr(args, name) for name in options}
    if args.pipeline_hydro:
        # Recorded only when used, so earlier campaigns can still be reused.
        recorded.update(pipeline_hydro=True, hydro_threads=args.hydro_threads)
    return {
        "options": recorded,
        "parameters": sha256(parameter_file.read_bytes()).hexdigest(),
        "bayesian_parameters": (sha256(bayes_file.read_bytes()).hexdigest()
                                if bayes_file is not None else None),
    }


def campaign_is_complete(destination, n_jobs, n_transport):
    required = ("submit_job.script", "run_hydro.sh", "run_afterburner.sh",
                "run_analysis_spvn.sh", "MUSIC/MUSIChydro",
                "MUSIC/music_input_mode_2",
                "hadronic_afterburner_toolkit/hadronic_afterburner_tools.e")
    # The driver was named hydro_plus_UrQMD_driver.py before 2026-12-04.
    drivers = ("hydro_plus_transport_driver.py", "hydro_plus_UrQMD_driver.py")
    if not (destination / "model_parameters").is_dir():
        return False
    for job in range(n_jobs):
        folder = destination / f"event_{job}"
        if not all((folder / filename).is_file() for filename in required):
            return False
        if not any((folder / driver).is_file() for driver in drivers):
            return False
        worker_prefix = ("Trasport_ev_" if (folder / "Trasport_ev_0").is_dir()
                         else "UrQMDev_")
        for worker in range(n_transport):
            sampler = folder / f"{worker_prefix}{worker}" / "iSS"
            if not (sampler / "iSS.e").is_file():
                return False
            if not (sampler / "iSS_parameters.dat").is_file():
                return False
    return True


def main():
    """This is the main funciton"""
    package_root = Path(__file__).resolve().parent
    commit = "unavailable"
    if (package_root / ".git").exists():
        try:
            commit = subprocess.check_output(
                ["git", "-C", str(package_root), "rev-parse", "--short", "HEAD"],
                stderr=subprocess.DEVNULL, text=True).strip()
        except (OSError, subprocess.CalledProcessError):
            pass
    print(fr"""            \   |   /
              \ | /
    ----------> * <----------   ⚛️  iEBE-MUSIC 🎵
              / | \             Git commit {commit}
            /   |   \
""",
          flush=True)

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
    parser.add_argument('--node_type',
                        metavar='',
                        type=str,
                        default='CPU',
                        help='Node type (work on stampede2 & Anvil)')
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
    parser.add_argument('-n_transport',
                        '--n_transport_per_hydro',
                        '-n_urqmd',
                        '--n_urqmd_per_hydro',
                        metavar='',
                        type=int,
                        default=1,
                        help=('number of parallel transport workers '
                              + 'per hydrodynamic event'))
    parser.add_argument('-n_th',
                        '--n_threads',
                        metavar='',
                        type=int,
                        default=1,
                        help='number of threads used for each job')
    parser.add_argument('--pipeline_hydro',
                        action='store_true',
                        help=('run the initial state and hydro of the next '
                              'event while the current event is in iSS and '
                              'transport; meant for MUSIC on a GPU'))
    parser.add_argument('--hydro_threads',
                        metavar='',
                        type=int,
                        default=1,
                        help=('OpenMP threads for the initial state, KoMPoST '
                              'and MUSIC with --pipeline_hydro; the transport '
                              'workers use the other threads'))
    parser.add_argument('-par',
                        '--par_dict',
                        metavar='',
                        type=str,
                        default='parameters_dict_user.py',
                        help='user-defined parameter dictionary file')
    parser.add_argument('-b',
                        '--bayes_file',
                        metavar='',
                        type=str,
                        default='',
                        help='parameters from bayesian analysis')
    parser.add_argument('-id',
                        '--job_process_id',
                        metavar='',
                        type=int,
                        default='0',
                        help='Job process id number')
    parser.add_argument('-seed',
                        '--random_seed',
                        metavar='',
                        type=int,
                        default='-1',
                        help='Random Seed (-1: according to system time; OSG jobs '
                        'require a nonnegative seed)')
    parser.add_argument('--nocopy', action='store_true')
    parser.add_argument("--continueFlag", action="store_true",
                        help="reuse a complete existing job directory")
    args = parser.parse_args()

    if len(sys.argv) < 2:
        parser.print_help()
        exit(0)

    cluster_name = args.cluster_name.lower()
    if cluster_name not in support_cluster_list:
        parser.error(f"Unknown cluster {args.cluster_name}; choose from "
                     + ", ".join(support_cluster_list))
    if cluster_name == "nersc" and args.node_type.lower() not in ("cpu", ""):
        parser.error(f"Node type {args.node_type} is not available on NERSC; "
                     "native jobs use the CPU nodes of Perlmutter")
    for option in ("n_jobs", "n_hydro_per_job", "n_transport_per_hydro",
                   "n_threads", "hydro_threads"):
        if getattr(args, option) < 1:
            parser.error(f"--{option} must be positive")
    if args.job_process_id < 0:
        parser.error("--job_process_id must be nonnegative")
    if args.random_seed < -1:
        parser.error("--random_seed must be -1 or nonnegative")

    destination = Path(path.abspath(args.working_folder_name))
    hydro_threads = args.hydro_threads if args.pipeline_hydro else 0
    n_threads = max(args.n_threads, args.n_transport_per_hydro + hydro_threads)
    if n_threads != args.n_threads:
        print(
            f"Increasing thread count to {n_threads} to match transport workers"
            + (" and hydro threads" if hydro_threads else ""))
    args.cluster_name = cluster_name
    code_package_path = str(package_root)
    seed = args.random_seed
    if cluster_name == "osg":
        if seed < 0:
            # Checkpointed jobs regenerate their inputs and need a fixed seed.
            parser.error("OSG jobs require a nonnegative --random_seed")
        seed += args.job_process_id
        args.nocopy = True

    try:
        parameter_file = Path(path.abspath(args.par_dict))
        if not parameter_file.is_file():
            raise FileNotFoundError(f"Parameter file not found: {parameter_file}")
        bayes_file = Path(path.abspath(args.bayes_file)) if args.bayes_file else None
        if bayes_file is not None and not bayes_file.is_file():
            raise FileNotFoundError(f"Bayesian parameter file not found: {bayes_file}")
        requested = campaign_inputs(args, parameter_file, bayes_file)
        metadata_name = ".job_inputs.json"
        if args.continueFlag and (destination.exists() or destination.is_symlink()):
            if not campaign_is_complete(
                    destination, args.n_jobs, args.n_transport_per_hydro):
                parser.error(f"Incomplete job directory {destination}; "
                             "move it aside before regenerating")
            recorded = destination / metadata_name
            if recorded.is_file():
                recorded_inputs = json.loads(recorded.read_text())
                legacy_options = requested["options"].copy()
                legacy_options["n_urqmd_per_hydro"] = legacy_options.pop(
                    "n_transport_per_hydro")
                legacy_inputs = {**requested, "options": legacy_options}
                if recorded_inputs not in (requested, legacy_inputs):
                    parser.error(f"Job inputs differ from {destination}; "
                                 "choose a new working folder")
            print(f"Reusing generated jobs in {destination}")
            return
        code_directory = Path(code_package_path, "codes")
        if (not args.nocopy
                and path.commonpath((code_directory, destination)) == str(code_directory)):
            parser.error("Use --nocopy for a working folder under codes/")
        parameter_dict = load_parameter_master(code_package_path)
        parameter_dict.update_parameters_dict(str(parameter_file), seed)
        validate_run_parameters(parameter_dict)
        with staged_job_directory(destination) as staging:
            generate_campaign(args, code_package_path, parameter_dict, seed,
                              n_threads, parameter_file, bayes_file, staging,
                              destination)
            (staging / metadata_name).write_text(
                json.dumps(requested, indent=2) + "\n")
        for name in ("collect_events.sh", "combine_multiple_hdf5.py"):
            shutil.copy2(path.join(code_package_path, "utilities", name), ".")
        averaging_script = code_directory / "hadronic_afterburner_toolkit_code" / (
            "ebe_scripts/average_event_spvn_h5.py")
        if averaging_script.is_file():
            shutil.copy2(averaging_script, ".")
        if cluster_name == "wsugrid":
            shutil.copy2(path.join(code_package_path, "Cluster_supports",
                                   "WSUgrid", "submit_all_jobs.sh"), ".")
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.error(str(error))
    print(f"Generated {args.n_jobs} jobs in {destination}")


def generate_campaign(args, code_package_path, parameter_dict, seed, n_threads,
                      parameter_file, bayes_file, staging, destination):
    """Create the complete native campaign before publishing it."""
    working_folder_name = str(staging)
    control = parameter_dict.control_dict
    initial_type = control["initial_state_type"]
    afterburner_type = control["afterburner_type"].lower()
    shutil.copy2(parameter_file, staging)

    if bayes_file is not None:
        saved_parameters = staging / "iEBE_parameters.txt"
        shutil.copy2(bayes_file, saved_parameters)
        bayes_file = saved_parameters
    elif control["usePosteriorParameters"]:
        posterior = Path(code_package_path, control["PosteriorChainFilePath"])
        set_id = control["PosteriorParamSet"]
        if set_id == -1:
            generator = random.Random(None if seed == -1 else seed)
            set_id = generator.randint(0, 1000000)
        bayes_file = staging / "iEBE_parameters.txt"
        subprocess.run([sys.executable, "parameterGenerator.py", str(set_id),
                        str(control["PosteriorParamSetFlag"]), str(bayes_file),
                        str(parameter_dict.mcglauber_dict['roots'])],
                       cwd=posterior, check=True)

    if bayes_file is not None:
        parameter_dict.update_parameters_bayesian(str(bayes_file))
    parameter_dict.set_derived_settings()
    parameter_dict.configure_afterburner()
    parameter_dict.configure_polarization()
    parameter_dict.configure_photon_emission()
    plan = initial_condition_jobs(parameter_dict, args.job_process_id,
                                  args.n_jobs, args.n_hydro_per_job)
    if (initial_type not in ("IPGlasma", "IPGlasma+KoMPoST")
            or plan[0][0] != "self"):
        control["save_ipglasma_results"] = False
    if initial_type != "IPGlasma+KoMPoST":
        control["save_kompost_results"] = False
    print(f"\U0001F375  Staging input parameter files for {destination}...")
    parameter_dict.output_parameters_to_files(working_folder_name, quiet=True)

    code_path = path.join(code_package_path, "codes")
    if not args.nocopy:
        code_path = shutil.copytree(code_path, staging / "codes")
    code_path = str(code_path)
    cluster_name = args.cluster_name
    n_jobs = args.n_jobs
    for job, (database, first_event, hydro_events) in enumerate(plan):
        generate_event_folders(
            database, initial_type, code_package_path, code_path,
            working_folder_name, cluster_name, job, first_event,
            hydro_events, args.n_transport_per_hydro, n_threads, parameter_dict,
            afterburner_type, control["EOSType"], control["EOSId"],
            control["EOSFileName"], control["debugFlag"], str(destination),
            args.hydro_threads if args.pipeline_hydro else None)

    # Keep the event plan for collection and later provenance checks.
    with (staging / "event_plan.tsv").open("w") as plan_file:
        for job, (database, first_event, hydro_events) in enumerate(plan):
            plan_file.write(f"{job}\t{first_event}\t{hydro_events}\t{database}\n")

    walltime = control["walltime"]
    node_type = args.node_type.lower()
    launch_folder = str(destination)
    root = Path(code_package_path)
    if cluster_name in ("nersc", "stampede2", "anvil"):
        cluster_folder = {"nersc": "NERSC", "stampede2": "Stampede2",
                          "anvil": "Anvil"}[cluster_name]
        shutil.copy2(root / "Cluster_supports" / cluster_folder /
                     "job_MPI_wrapper.py", staging)
        for tool in ("collect_events.sh", "combine_multiple_hdf5.py",
                     "snapshot_results.py"):
            shutil.copy2(root / "utilities" / tool, staging)

    if cluster_name == "stampede2":
        capacities = {"skx": 96, "knl": 272, "icx": 160}
        n_nodes, _ = mpi_layout(n_jobs, n_threads,
                                capacities.get(node_type, capacities["skx"]))
        generate_Stampede2_mpi_job_script(
            working_folder_name, node_type, n_nodes, n_jobs, n_threads,
            walltime, launch_folder)
    elif cluster_name == "anvil":
        n_nodes, tasks_per_node = mpi_layout(n_jobs, n_threads, 128)
        generate_Anvil_mpi_job_script(
            working_folder_name, node_type, n_nodes, n_jobs, tasks_per_node,
            n_threads, walltime, launch_folder)
    elif cluster_name == "nersc":
        # Perlmutter CPU nodes have 128 cores with two hardware threads each.
        n_nodes, tasks_per_node = mpi_layout(n_jobs, n_threads, 256)
        generate_nersc_mpi_job_script(
            working_folder_name, n_nodes, n_jobs, n_threads, tasks_per_node,
            walltime, launch_folder)


if __name__ == "__main__":
    main()
