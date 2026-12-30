#!/usr/bin/env python3
"""This is a drive script to run hydro + hadronic cascade simulation"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import subprocess
import os
import signal
import threading
from os import path, remove, makedirs, replace
import tarfile
from tempfile import TemporaryDirectory
import zlib
from glob import glob
import gzip
from filecmp import cmp
from hashlib import sha256
import sys
import time
from pathlib import Path
import shutil
import re
import configparser
import h5py
import numpy as np
from fetch_IPGlasma_event_from_hdf5_database import fecth_an_IPGlasma_event, fecth_an_IPGlasma_event_Tmunu
from fetch_3DMCGlauber_event_from_hdf5_database import fecth_an_3DMCGlauber_event


REQUIRED_ANALYSIS_FILES = (
    'particle_9999_vndata_eta_-0.5_0.5.dat',
    'particle_211_vndata_diff_y_-0.5_0.5.dat',
    'particle_321_vndata_diff_y_-0.5_0.5.dat',
    'particle_2212_vndata_diff_y_-0.5_0.5.dat',
)
# MUSIC computes the thermal photon and dilepton spectra during the hydro
# evolution, and run_hydro.sh collects them with the other MUSIC outputs.
PHOTON_OUTPUT_PATTERN = '*_Spvn*.dat'
SPIN_OUTPUT_PATTERNS = (
    "Smu_dpTdphi_*.dat", "Smu_phi_*.dat", "Smu_pT_*.dat", "Smu_y_*.dat",
    "Smu_Thermal_*.dat", "Rspin_*.dat",
)
HBT_OUTPUT_PATTERN = "HBT*"
STAGE_COMPLETE = ".complete"
# Seeds are in [1, 2^30], the range iSS uses for its own clock seeds. The odd
# stride keeps consecutive indices distinct and far apart modulo 2^30. The
# same stride is written into run_afterburner.sh by generate_jobs.py.
SEED_RANGE = 1 << 30
SEED_STRIDE = 0x9E3779B1
# Default centrality classes (cenMin, cenMax) (%) of the event-averaged
# sources (3D-Glauber event_averaged_source = 1, MUSIC Initial_profile 132)
# with database self; --centrality_bins replaces them. Job k, that is the job
# whose first event is k*n_hydro, uses the class k mod (number of classes) for
# all of its events.
CENTRALITY_BINS = ((0, 5), (5, 10), (10, 20), (20, 30), (30, 40), (40, 50),
                   (50, 60), (60, 70), (70, 80), (80, 90))
# MUSIC reads the averaged source from here (Initial_profile 132; see
# AVERAGED_SOURCE_MUSIC_FILE in config/parameters_dict_master.py)
AVERAGED_SOURCE_MUSIC_INPUT = Path("MUSIC", "initial",
                                   "event_averaged_source.dat")


# With --pipeline_hydro, a producer thread runs the initial state, KoMPoST and
# MUSIC of the next event while the main thread samples and analyzes the
# current one. The producer starts its commands in their own process groups so
# that a checkpoint, an error or SIGTERM can stop them with their children
# (bash -> MUSIChydro) instead of waiting for them.
_producer = threading.local()
_producer_processes = set()
# Reentrant: the SIGTERM handler can interrupt the main thread holding it.
_producer_lock = threading.RLock()
_stop_producer = threading.Event()


def call(command, cwd=None):
    """Run a command and return its exit status."""
    if not getattr(_producer, "active", False):
        return subprocess.call(command, cwd=cwd)
    with _producer_lock:
        if _stop_producer.is_set():
            return 1
        process = subprocess.Popen(command, cwd=cwd, start_new_session=True)
        _producer_processes.add(process)
    try:
        return process.wait()
    finally:
        with _producer_lock:
            _producer_processes.discard(process)


def terminate_producer_commands():
    """Stop the running look-ahead commands and refuse new ones.

    The stages publish their results by renaming them into the event folder,
    so a stopped stage leaves no partial result behind.
    """
    with _producer_lock:
        _stop_producer.set()
        for process in _producer_processes:
            try:
                os.killpg(process.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass


def stop_producer(pool):
    """Stop the look-ahead stages and wait for the producer thread."""
    terminate_producer_commands()
    pool.shutdown(wait=True, cancel_futures=True)


def exit_on_signal(signum, frame):
    """Stop the look-ahead commands, then exit through the usual cleanup.

    The main thread may be waiting for the transport workers, and unwinding
    waits for them; the look-ahead hydro is stopped before that.
    """
    terminate_producer_commands()
    sys.exit(128 + signum)


def nonempty_file(filename):
    return path.isfile(filename) and path.getsize(filename) > 0


def has_stage_output(folder, patterns):
    return any(nonempty_file(filename) for pattern in patterns
               for filename in folder.glob(pattern))


def print_usage():
    """This function prints out help messages"""
    print("\U0001F3B6  " + "Usage: {} ".format(sys.argv[0])
          + "initial_condition_type initial_condition_database "
          + "n_hydro_events hydro_event_id n_transport n_threads "
          + "save_ipglasma_flag save_kompost_flag save_hydro_flag "
          + "save_transport_flag seed_add compute_polarization_flag "
          + "compute_photons_flag enableCheckPoint afterburner_type "
          + "[kompost_output_tag] [--pipeline_hydro] "
          + "[--centrality_bins=0:5,5:10,...]")


def fecth_an_3DMCGlauber_smooth_event(database_path, iev):
    """This function returns the filename of an initial condition in the
       database_path folder
    """
    filelist = glob(path.join(database_path, 'nuclear_thickness_TA_*.dat'))
    filelist = sorted(filelist)
    if iev < len(filelist):
        return True, filelist[iev]
    else:
        return False, ""


def mapEventIdToCentrality(event_id, pack_neighbors=False):
    """Return the lower edge (%) of the 1% centrality bin of a 3D-Glauber event.

    Every block of 100 consecutive event IDs covers each 1% bin once. One
    decimal digit of the ID selects the decile in the order 0, 90, 10, 80,
    ..., 40, 50 %, and the other selects the 1% bin inside it.

    By default the last digit selects the decile, so consecutive events
    alternate between central and peripheral collisions. This balances the
    work of MPI jobs that each run a few consecutive events.

    With pack_neighbors (used with --pipeline_hydro) the tens digit selects
    the decile. Ten consecutive events then share a decile and step through
    adjacent 1% bins, so the hydro of the next event takes about as long as
    the transport of the current one. Successive blocks of ten still
    alternate between central and peripheral deciles.
    """
    event_id = event_id % 100
    b = event_id % 10
    a = int((event_id - b)/10)
    if pack_neighbors:
        a, b = b, a
    centrality = 0
    if (b % 2) == 0:
        centrality = b/2*10 + a
    else:
        centrality = (9 - (b - 1)/2)*10 + a
    return (centrality)


def hbt_results_folder(final_results_folder, event_id):
    return Path(final_results_folder, f"HBT_results_{event_id}")


def remove_particle_samples(final_results_folder, event_id):
    """Remove the samples and the HBT results computed from them."""
    shutil.rmtree(hbt_results_folder(final_results_folder, event_id),
                  ignore_errors=True)
    for suffix in (".bin", ".gz"):
        samples = Path(final_results_folder, f"particle_list_{event_id}{suffix}")
        samples.with_suffix(f"{suffix}.complete").unlink(missing_ok=True)
        samples.unlink(missing_ok=True)


def discard_hydro_dependents(final_results_folder, event_id):
    """Remove results tied to hydro before replacing that event's hydro."""
    # photon_results_<id> only exists in checkpoints of the separate photon
    # stage that MUSIC's in-memory emission replaced.
    for stage in ("photon", "spin", "spvn"):
        shutil.rmtree(path.join(final_results_folder,
                                f"{stage}_results_{event_id}"),
                      ignore_errors=True)
    remove_particle_samples(final_results_folder, event_id)


def stage_seed(base_seed, stage, index=0):
    """Derive a reproducible seed for a stage, or -1 for a random seed.

    Different indices of the same stage and base seed give different seeds.
    """
    if base_seed < 0:
        return -1
    digest = sha256(f"iEBE-MUSIC:{stage}:{base_seed}".encode()).digest()
    start = int.from_bytes(digest[:8], "big")
    return 1 + (start + index*SEED_STRIDE) % SEED_RANGE


def input_value(filename, parameter, default=None):
    """Read a value from a "name value" or "name = value" input file."""
    if Path(filename).is_file():
        for line in Path(filename).read_text().splitlines():
            fields = line.split("#", 1)[0].replace("=", " ").split()
            if len(fields) > 1 and fields[0] == parameter:
                return fields[1]
    return default


def input_seed(filename, parameter):
    """Read the base seed from a "name value" or "name = value" input file."""
    return int(float(input_value(filename, parameter, -1)))


def glauber_averaged_source():
    """Return (number of events, file name) of the event-averaged source
    that 3D-Glauber writes, or None if it generates single events."""
    settings = Path("3dMCGlauber", "input")
    if int(float(input_value(settings, "event_averaged_source", 0))) != 1:
        return None
    nev = int(float(input_value(settings, "averaged_source_nev", 1000)))
    return nev, input_value(settings, "averaged_source_file",
                            "event_averaged_source.dat")


def parse_centrality_bins(text):
    """Read the centrality bins (%) cenMin:cenMax,..., e.g. 0:20,20:40,0:5."""
    bins = []
    for item in text.split(","):
        try:
            low, high = (float(value) for value in item.split(":"))
        except ValueError:
            low = high = -1
        if not 0 <= low < high <= 100:
            raise argparse.ArgumentTypeError(
                "needs comma-separated bins cenMin:cenMax with "
                f"0 <= cenMin < cenMax <= 100 (a bin is {item!r})")
        bins.append(
            tuple(int(value) if value.is_integer() else value
                  for value in (low, high)))
    return tuple(bins)


def averaged_source_centrality(hydro_id0, n_hydro, bins=CENTRALITY_BINS):
    """The centrality class (%) of the averaged sources of a job.

    Every job runs n_hydro events from hydro_id0 = first_event + k*n_hydro,
    so with first_event = 0 its index is k: consecutive jobs (OSG processes)
    loop through the bins.
    """
    return bins[int(hydro_id0) // max(int(n_hydro), 1) % len(bins)]


def glauber_centrality(database, event_id, para_dict):
    """Return the 3D-Glauber centrality cut (cenMin, cenMax) of an event.

    With database self, an averaged source uses the class of its job and a
    single event a 1% bin from its ID (mapEventIdToCentrality). With
    fixCentrality, the cut is cenMin and cenMax of 3dMCGlauber/input.
    """
    if database == "self":
        if glauber_averaged_source() is not None:
            return averaged_source_centrality(para_dict['hydro_id0'],
                                              para_dict['n_hydro'],
                                              para_dict['centrality_bins'])
        cen_min = mapEventIdToCentrality(int(event_id),
                                         para_dict.get('pipeline_hydro', False))
        return cen_min, cen_min + 1
    settings = Path("3dMCGlauber", "input")
    return (float(input_value(settings, "cenMin",
                              0)), float(input_value(settings, "cenMax", 100)))


def centrality_file(final_results_folder, event_id):
    """The centrality cut of a 3D-Glauber event, for the HDF5 attributes."""
    return Path(final_results_folder, f"centrality_{event_id}.dat")


def glauber_seed(event_id, seed_add):
    """Return the 3D-Glauber seed of an event, offset by the job argument."""
    base = input_seed(Path("3dMCGlauber", "input"), "seed")
    if seed_add > 0:
        base = max(base, 0) + seed_add
    return stage_seed(base, "3dMCGlauber", int(event_id))


def toolkit_parameter(parameter):
    settings = Path("hadronic_afterburner_toolkit", "parameters.dat")
    if settings.is_file():
        with settings.open() as parameters:
            for line in parameters:
                name, _, value = line.split("#", 1)[0].partition("=")
                if name.strip().lower() == parameter.lower():
                    return float(value)
    return None


def stage_local_glauber_event(database, initial_type, event_id, seed_add,
                              final_results_folder, centrality):
    """Use the event archive as the source of truth for the Glauber inputs.

    centrality is the (cenMin, cenMax) cut of the event (glauber_centrality).
    With event_averaged_source = 1 in 3dMCGlauber/input, 3D-Glauber averages
    the string sources of averaged_source_nev events of that class into one
    source for MUSIC (Initial_profile 132).
    """
    dynamical = initial_type == "3DMCGlauber_dynamical"
    averaged = glauber_averaged_source() if dynamical else None
    results = Path(final_results_folder)
    if averaged is not None:
        nev, generated_initial = averaged
        initial_file = results/f"event_averaged_source_{event_id}.dat"
        archived = {
            "events_summary.dat":
                (results/f"averaged_events_summary_{event_id}.dat"),
        }
        music_input = AVERAGED_SOURCE_MUSIC_INPUT
    else:
        nev = 1
        model_output = "strings" if dynamical else "participants"
        initial_name = (f"strings_{event_id}.dat"
                        if dynamical else f"participants_event_{event_id}.dat")
        initial_file = results/initial_name
        generated_initial = f"{model_output}_event_0.dat"
        archived = {
            "spectators_event_0.dat":
                results/f"spectators_{event_id}.dat",
            "binaryCollisions_event_0.dat":
                (results/f"binaryCollisions_event_{event_id}.dat"),
        }
        music_input = Path(
            "MUSIC", "initial",
            "strings.dat" if dynamical else "participants_event.dat")
    archived[generated_initial] = initial_file
    cut_file = centrality_file(results, event_id)
    shift_file = results / "rapidity_shift.dat"
    shift_required = (dynamical
                      and toolkit_parameter("readRapidityShiftFromFile") == 1)
    diagnostics = ("ed_etas_*.dat", "nB_etas_*.dat", "nQ_etas_*.dat",
                   "ecc_ed*.dat")
    if (not nonempty_file(initial_file)
            or not all(filename.is_file() for filename in archived.values())
            or (shift_required and not nonempty_file(shift_file))):
        # If the initial state needs replacement, none of its dependents
        # can be used with the new collision.
        discard_hydro_dependents(results, event_id)
        shutil.rmtree(results / f"hydro_results_{event_id}", ignore_errors=True)
        glauber_folder = Path("3dMCGlauber")
        for filename in (*archived.values(), shift_file, cut_file):
            filename.unlink(missing_ok=True)
        for output in (*archived, "rapidity_shift.dat"):
            (glauber_folder / output).unlink(missing_ok=True)
        if dynamical:
            for pattern in diagnostics:
                for folder in (glauber_folder, results):
                    for filename in folder.glob(pattern):
                        filename.unlink()

        command = [
            "./3dMCGlb.e",
            str(nev), "input",
            str(glauber_seed(event_id, seed_add))
        ]
        cen_min, cen_max = centrality
        if database == "self":
            command.extend([f"cenMin={cen_min}", f"cenMax={cen_max}"])
        print(f"Event {event_id}: 3D-Glauber centrality "
              f"{cen_min:g}-{cen_max:g}%" +
              (f", source averaged over {nev} events"
               if averaged is not None else ""),
              flush=True)
        if call(command, cwd=glauber_folder) != 0:
            return False, str(initial_file)
        if (not nonempty_file(glauber_folder / generated_initial)
                or not all((glauber_folder / filename).is_file()
                           for filename in archived)
                or (shift_required
                    and not nonempty_file(glauber_folder / shift_file.name))):
            return False, str(initial_file)

        if dynamical:
            for pattern in (*diagnostics, "rapidity_shift.dat"):
                for filename in glauber_folder.glob(pattern):
                    shutil.move(filename, results / filename.name)
        for output, filename in archived.items():
            shutil.move(glauber_folder / output, filename)
        cut_file.write_text(
            "# cenMin(%)  cenMax(%)  number_of_averaged_events\n"
            f"{cen_min:g}  {cen_max:g}  {nev if averaged is not None else 0}\n")

    shutil.copyfile(initial_file, music_input)
    return True, str(initial_file)


def stage_toolkit_rapidity_shift(para_dict, final_results_folder):
    """Stage the event's rapidity shift for the transport and analysis stages.

    This used to happen with the initial state. With a look-ahead hydro the
    next event's initial state is generated while this event is analyzed.
    """
    initial_type = para_dict["initial_type"]
    if not (initial_type == "3DMCGlauber_participants" or
            (initial_type == "3DMCGlauber_dynamical"
             and para_dict["initial_condition"] in ("self", "fixCentrality"))):
        return
    toolkit_shift = Path("hadronic_afterburner_toolkit", "rapidity_shift.dat")
    toolkit_shift.unlink(missing_ok=True)
    shift_file = Path(final_results_folder, "rapidity_shift.dat")
    if initial_type == "3DMCGlauber_dynamical" and nonempty_file(shift_file):
        shutil.copyfile(shift_file, toolkit_shift)


def get_initial_condition(database,
                          initial_type,
                          event_id,
                          seed_add,
                          final_results_folder,
                          centrality=None):
    """Fetch or generate the initial state and stage it for the next code.

    centrality is the 3D-Glauber cut of an event generated in the job.
    """
    if "IPGlasma" in initial_type:
        local_folder = Path("ipglasma", "ipglasma_results")
        results = Path(final_results_folder, f"ipglasma_results_{event_id}")
        use_kompost = initial_type == "IPGlasma+KoMPoST"
        prefix = "Tmunu" if use_kompost else "epsilon-u-Hydro"
        filename = f"{prefix}-TauHydro-{event_id}.dat"
        if not nonempty_file(results / filename):
            if database == "self":
                if not run_ipglasma(event_id):
                    return False, filename
                if use_kompost:
                    rename_final_Tmunu_file(local_folder, event_id, filename)
                if not nonempty_file(local_folder / filename):
                    return False, filename
            else:
                if use_kompost:
                    fetched = fecth_an_IPGlasma_event_Tmunu(
                        database, event_id, get_kompost_start_time())
                else:
                    fetched = fecth_an_IPGlasma_event(database, event_id)
                if not nonempty_file(fetched):
                    return False, filename
                local_folder.mkdir(parents=True, exist_ok=True)
                shutil.move(fetched, local_folder / filename)
            discard_hydro_dependents(final_results_folder, event_id)
            shutil.rmtree(path.join(final_results_folder,
                                    f"hydro_results_{event_id}"),
                          ignore_errors=True)
            shutil.rmtree(path.join(final_results_folder,
                                    f"kompost_results_{event_id}"),
                          ignore_errors=True)
            shutil.rmtree(results, ignore_errors=True)
            shutil.move(local_folder, results)
        destination = ("kompost/Tmunu.dat" if use_kompost
                       else "MUSIC/initial/epsilon-u-Hydro.dat")
        stage_input_link(results / filename, destination)
        return True, filename
    elif initial_type in ("3DMCGlauber_dynamical", "3DMCGlauber_participants"):
        if (initial_type == "3DMCGlauber_participants"
                or database in ("self", "fixCentrality")):
            return stage_local_glauber_event(database, initial_type, event_id,
                                             seed_add, final_results_folder,
                                             centrality)
        filename = fecth_an_3DMCGlauber_event(database, event_id)
        shutil.copyfile(filename, "MUSIC/initial/strings.dat")
        return True, filename
    elif initial_type == "3DMCGlauber_consttau":
        status, file_name = fecth_an_3DMCGlauber_smooth_event(
            database, event_id)
        if status:
            print(f"Using initial file: {file_name}")
        else:
            print(f"initial file not found: {file_name}")
        return status, file_name
    else:
        print("\U0001F6AB  "
              + "Do not recognize the initial condition type: {}".format(
                  initial_type))
        sys.exit(1)


def get_kompost_start_time():
    """This function returns the time KoMPoST starts from (tIn in
    kompost/setup.ini), written as in the names of the IPGlasma Tmunu files"""
    setup = configparser.ConfigParser()
    setup.read("kompost/setup.ini")
    return "{:g}".format(setup.getfloat("KoMPoSTInputs", "tIn"))


def run_ipglasma(event_id):
    """Run IPGlasma and report the shell status."""
    print(f"\U0001F3B6  Event {event_id}: run IPGlasma ... ", flush=True)
    return call(["bash", "./run_ipglasma.sh", str(event_id)]) == 0


def rename_final_Tmunu_file(res_path, event_id, file_name):
    """IPGlasma names the Tmunu file after its time (Tmunu-t<tau>-<id>.dat).
    This function renames the one at the final time to file_name."""
    suffix = f"-{event_id}.dat"
    file_list = glob(path.join(res_path, f"Tmunu-t*{suffix}"))
    if file_list:
        tau_list = [
            float(path.basename(file_i)[len("Tmunu-t"):-len(suffix)])
            for file_i in file_list
        ]
        shutil.move(file_list[np.argmax(tau_list)],
                    path.join(res_path, file_name))


def stage_input_link(source, destination):
    destination = Path(destination)
    destination.unlink(missing_ok=True)
    destination.symlink_to(Path(source).resolve())


def hydro_finished(folder, exit_status=None, compute_photons=False):
    """Validate a fresh exit status or the completion record from a prior run.

    With compute_photons, MUSIC must also have written the photon spectra.
    """
    completed = (path.isfile(path.join(folder, STAGE_COMPLETE))
                 if exit_status is None else exit_status == 0)
    return (completed and hydro_surface_file(folder) is not None
            and nonempty_file(path.join(folder, "music_input")) and
            (not compute_photons or has_stage_output(Path(folder),
                                                     (PHOTON_OUTPUT_PATTERN,))))


def run_hydro_event(final_results_folder, event_id, compute_photons=False):
    """Run MUSIC unless a complete result is already available.

    A hydro result without photon spectra, e.g. from a checkpoint written
    before the photons were computed in MUSIC, is run again when the photons
    are needed.
    """
    hydro_folder_name = f"hydro_results_{event_id}"
    results_folder = path.join(final_results_folder, hydro_folder_name)
    if hydro_finished(results_folder, compute_photons=compute_photons):
        print(f"Reusing MUSIC results in {results_folder}", flush=True)
        return True, hydro_folder_name

    discard_hydro_dependents(final_results_folder, event_id)
    shutil.rmtree(results_folder, ignore_errors=True)
    local_results = "MUSIC/hydro_results"
    shutil.rmtree(local_results, ignore_errors=True)
    print(f"[{time.asctime()}] Event {event_id}: playing MUSIC ...", flush=True)
    status = call(["bash", "./run_hydro.sh"])
    success = hydro_finished(local_results, status, compute_photons)
    if not success and status == 0 and compute_photons:
        print(
            f"MUSIC wrote no photon spectra ({PHOTON_OUTPUT_PATTERN}) "
            f"in {local_results}",
            flush=True)
    if success:
        Path(local_results, STAGE_COMPLETE).touch()
        shutil.move(local_results, results_folder)
    return success, hydro_folder_name


def kompost_output_name(tag):
    return f"{tag}.music_init_flowNonLinear_pimunuTransverse.txt"


def run_kompost(final_results_folder, event_id, output_tag):
    """Return the validated KoMPoST output path, or None on failure."""
    results = Path(final_results_folder, f"kompost_results_{event_id}")
    filename = kompost_output_name(output_tag)
    output_file = results / filename
    if (results / STAGE_COMPLETE).is_file() and nonempty_file(output_file):
        return output_file

    local_results = Path("kompost", "kompost_results")
    shutil.rmtree(local_results, ignore_errors=True)
    Path("kompost", filename).unlink(missing_ok=True)
    print(f"[{time.asctime()}] Event {event_id}: run KoMPoST ...", flush=True)
    if (call(["bash", "./run_kompost.sh"]) != 0
            or not nonempty_file(local_results / filename)):
        return None
    # A legacy cache's payload can still be used to verify that its hydro
    # was started from the same KoMPoST result.
    if not nonempty_file(output_file) or not cmp(output_file,
                                                local_results / filename,
                                                shallow=False):
        discard_hydro_dependents(final_results_folder, event_id)
        shutil.rmtree(Path(final_results_folder, f"hydro_results_{event_id}"),
                      ignore_errors=True)
    (local_results / STAGE_COMPLETE).touch()
    shutil.rmtree(results, ignore_errors=True)
    shutil.move(local_results, results)
    return output_file


def hydro_surface_file(folder):
    # MUSIC's sweeper produces a single combined surface. Keep the same file
    # selection as the afterburner input handoff.
    surfaces = glob(path.join(folder, "surface*.dat"))
    if surfaces and nonempty_file(surfaces[0]):
        return surfaces[0]
    return None


def prepare_surface_files_for_transport(final_results_folder,
                                        hydro_folder_name, n_transport):
    """Stage the hydro surface and inputs for each worker."""
    surface_file = hydro_surface_file(
        path.join(final_results_folder, hydro_folder_name))
    if surface_file is None:
        print(f"No nonempty hydro surface in {hydro_folder_name}", flush=True)
        return False
    spectatorFileList = glob(path.join(final_results_folder, "spectator*.dat"))
    spectatorFile = ""
    if spectatorFileList != []:
        spectatorFile = spectatorFileList[0]
    for iev in range(n_transport):
        hydro_surface_folder = "Trasport_ev_{0:d}/hydro_event".format(iev)
        if path.exists(hydro_surface_folder):
            shutil.rmtree(hydro_surface_folder)
        Path(hydro_surface_folder).mkdir()
        stage_input_link(surface_file,
                         path.join(hydro_surface_folder, "surface.dat"))
        shutil.copy(
            path.join(final_results_folder, hydro_folder_name, "music_input"),
            hydro_surface_folder)
        if spectatorFile != "":
            shutil.copy(spectatorFile,
                        path.join(hydro_surface_folder, "spectators.dat"))
    return True


def run_transport_event(worker_id, seed):
    """Return the exit status of a single afterburner worker."""
    return call(["bash", "./run_afterburner.sh", str(worker_id), str(seed)])


def hbt_is_ready(folder):
    return ((folder / STAGE_COMPLETE).is_file()
            and has_stage_output(folder, (HBT_OUTPUT_PATTERN,)))


def average_hbt_results(worker_folders, results):
    """Average the HBT output over the workers and store it with the event.

    Every column is averaged with equal weight per worker.
    """
    names = [sorted(filename.name for filename in folder.glob(HBT_OUTPUT_PATTERN))
             for folder in worker_folders]
    if not names[0] or any(other != names[0] for other in names):
        raise ValueError(f"HBT files are missing or differ between workers: {names}")
    temporary = results.with_name(f"{results.name}.tmp")
    shutil.rmtree(temporary, ignore_errors=True)
    temporary.mkdir()
    for name in names[0]:
        tables = [np.loadtxt(folder / name, ndmin=2) for folder in worker_folders]
        if not tables[0].size or any(table.shape != tables[0].shape
                                     for table in tables):
            raise ValueError(f"{name} is empty or its shape differs between workers")
        with (worker_folders[0] / name).open() as raw_file:
            header = raw_file.readline()
        with (temporary / name).open("w") as output:
            if header.startswith("#"):
                output.write(header)
            np.savetxt(output, sum(tables)/len(tables), fmt="%.10e",
                       delimiter="  ")
    (temporary / STAGE_COMPLETE).touch()
    shutil.rmtree(results, ignore_errors=True)
    shutil.move(temporary, results)


def run_transport_shell(n_transport, final_results_folder, event_id, para_dict,
                        startTime, checkPointFileName, particle_input):
    """Publish the combined iSS samples after all workers succeed."""
    suffix = Path(particle_input).suffix
    results = Path(final_results_folder, f"particle_list_{event_id}{suffix}")
    if para_dict["compute_polarization"]:
        spin_results = Path(final_results_folder, f"spin_results_{event_id}")
        if not ((spin_results / STAGE_COMPLETE).is_file()
                and has_stage_output(spin_results, SPIN_OUTPUT_PATTERNS)):
            shutil.rmtree(spin_results, ignore_errors=True)
            local_spin = Path(f"Trasport_ev_{n_transport}", "iSS", "results")
            shutil.rmtree(local_spin, ignore_errors=True)
            print(f"[{time.asctime()}] Event {event_id}: running spin "
                  "calculations ...", flush=True)
            if (call(["bash", "./run_spinPol.sh", str(n_transport)]) != 0
                    or not has_stage_output(local_spin, SPIN_OUTPUT_PATTERNS)):
                return False, str(results)
            # The surface symlink is only needed while iSS runs.
            (local_spin / "surface.dat").unlink(missing_ok=True)
            (local_spin / STAGE_COMPLETE).touch()
            shutil.move(local_spin, spin_results)
            if para_dict["check_point_flag"]:
                checkPoint(startTime, checkPointFileName, final_results_folder)

    complete = results.with_suffix(f"{suffix}.complete")
    # Older campaigns used an empty marker for the legacy UrQMD binary.
    sample_format = "gzip mode 10" if suffix == ".gz" else "binary mode 9"
    marker = f"iSS {sample_format} ({para_dict['afterburner_type']})\n"
    hbt_results = hbt_results_folder(final_results_folder, event_id)
    if (complete.is_file() and nonempty_file(results)
            and complete.read_text() == marker
            and (not para_dict["analyze_HBT"] or hbt_is_ready(hbt_results))):
        print(f"Reusing afterburner results in {results}", flush=True)
        return True, str(results)
    remove_particle_samples(final_results_folder, event_id)

    print(
        f"[{time.asctime()}] Event {event_id}: running iSS with "
        f"{para_dict['afterburner_type']} ...",
        flush=True)
    worker_files = [
        Path(f"Trasport_ev_{iev}", "transport_results", particle_input)
        for iev in range(n_transport)
    ]
    for filename in worker_files:
        filename.unlink(missing_ok=True)
    # Each worker offsets the event seed by its own index and iteration.
    seed = stage_seed(
        input_seed(Path("Trasport_ev_0", "iSS", "iSS_parameters.dat"),
                   "randomSeed"), f"iSS:{event_id}")
    # The workers spend their time in separate simulator processes.
    with ThreadPoolExecutor(max_workers=n_transport) as pool:
        statuses = list(pool.map(run_transport_event, range(n_transport),
                                 [seed]*n_transport))

    for iev, (status, filename) in enumerate(zip(statuses, worker_files)):
        if status != 0 or not nonempty_file(filename):
            print(f"Afterburner worker {iev} failed (exit {status}): {filename}",
                  flush=True)
            return False, str(results)

    temporary = results.with_suffix(f"{suffix}.tmp")
    try:
        if para_dict["analyze_HBT"]:
            average_hbt_results([filename.parent for filename in worker_files],
                                hbt_results)
        with temporary.open("wb") as combined:
            for filename in worker_files:
                with filename.open("rb") as sample:
                    shutil.copyfileobj(sample, combined)
        replace(temporary, results)
        complete.write_text(marker)
    except (OSError, ValueError) as error:
        print(f"Could not combine afterburner results: {error}", flush=True)
        return False, str(results)
    finally:
        temporary.unlink(missing_ok=True)
    for filename in worker_files:
        filename.unlink()
    return True, str(results)


def run_spvn_analysis(particle_file_path, n_threads, final_results_folder,
                      event_id, particle_input, analyze_HBT):
    """Run the analysis and publish its directory only on success."""
    results = Path(final_results_folder, f"spvn_results_{event_id}")
    spvn_folder = Path("hadronic_afterburner_toolkit", "results")
    shutil.rmtree(spvn_folder, ignore_errors=True)
    spvn_folder.mkdir()
    particle_link = spvn_folder / particle_input
    stage_input_link(particle_file_path, particle_link)

    print(
        f"\U0001F3CD  [{time.asctime()}] Event {event_id}: running spvn "
        "analysis ...",
        flush=True)
    if call(["bash", "./run_analysis_spvn.sh"]) != 0:
        return False
    particle_link.unlink(missing_ok=True)
    if analyze_HBT:
        for filename in hbt_results_folder(final_results_folder,
                                           event_id).glob(HBT_OUTPUT_PATTERN):
            shutil.copyfile(filename, spvn_folder / filename.name)
    if not check_an_event_is_good(spvn_folder):
        return False
    shutil.rmtree(results, ignore_errors=True)
    shutil.move(spvn_folder, results)
    return True


def check_an_event_is_good(event_folder):
    """Check that each required analysis file exists and contains data."""
    for filename in REQUIRED_ANALYSIS_FILES:
        output = path.join(event_folder, filename)
        if not nonempty_file(output):
            print(f"Event {event_folder} is missing nonempty {filename}",
                  flush=True)
            return False
    return True


def analysis_is_ready(final_results_folder, event_id, para_dict):
    event = Path(final_results_folder)
    raw_analysis = event / f"spvn_results_{event_id}"
    if not raw_analysis.is_dir() or not check_an_event_is_good(raw_analysis):
        return False
    if (para_dict["analyze_HBT"]
            and not has_stage_output(raw_analysis, (HBT_OUTPUT_PATTERN,))):
        return False
    # Older packaging moved the photon and spin files into the raw
    # analysis directory before writing the HDF5 file. The photons are with
    # the hydro results, or in photon_results_<id> from the earlier separate
    # photon stage.
    for enabled, folders, patterns in ((para_dict["compute_photons"],
                                        (f"hydro_results_{event_id}",
                                         f"photon_results_{event_id}"),
                                        (PHOTON_OUTPUT_PATTERN,)),
                                       (para_dict["compute_polarization"],
                                        (f"spin_results_{event_id}",),
                                        SPIN_OUTPUT_PATTERNS)):
        if enabled and not (has_stage_output(raw_analysis, patterns) or any(
                has_stage_output(event/folder, patterns)
                for folder in folders)):
            return False
    return True


def packaged_event_is_good(filename, results_name):
    if not nonempty_file(filename):
        return False
    try:
        with h5py.File(filename, "r") as archive:
            group = archive.get(results_name)
            return isinstance(group, h5py.Group) and all(
                isinstance(group.get(name), h5py.Dataset) and group[name].size > 0
                for name in REQUIRED_ANALYSIS_FILES)
    except (OSError, ValueError):
        return False


def zip_results_into_hdf5(final_results_folder, event_id, para_dict):
    """This function combines all the results into hdf5"""
    results_name = f"spvn_results_{event_id}"
    initial_state_filelist1 = [
        f'NcollList{event_id}.dat',
        f'NpartList{event_id}.dat',
        f'NpartdNdy-t*-{event_id}.dat',
        f'NgluonEstimators{event_id}.dat',
        f'usedParameters{event_id}.dat',
    ]
    initial_state_filelist2 = [
        f'epsilon-u-Hydro-TauHydro-{event_id}.dat',
    ]
    glauber_filelist = [
        f"strings_{event_id}.dat",
        f"spectators_{event_id}.dat",
        f"participants_event_{event_id}.dat",
        f"binaryCollisions_event_{event_id}.dat",
        "ed_etas_distribution_*.dat",
        "nB_etas_distribution_*.dat",
        "nQ_etas_distribution_*.dat",
        "ecc_ed_*.dat",
        f"averaged_events_summary_{event_id}.dat",
    ]

    hydro_info_filepattern = [
        "eccentricities_evo_*.dat",
        "momentum_anisotropy_*.dat",
        "meanpT_estimators_*.dat",
        "inverse_Reynolds_number_eta_*.dat",
        "averaged_phase_diagram_trajectory_eta_*.dat",
        "global_conservation_laws.dat",
        "global_angular_momentum_*.dat",
        "vorticity_evo_*.dat",
        "FO_nBvseta.dat",
    ]
    event = Path(final_results_folder)
    spvnfolder = event / results_name
    if not check_an_event_is_good(spvnfolder):
        return False

    # Read all sources in place so an interrupted or failed package can be
    # retried without losing any stage inputs or diagnostics.
    files = {filename.name: filename for filename in spvnfolder.iterdir()}
    archived_sources = set()
    sources = [
        (event / f"hydro_results_{event_id}", hydro_info_filepattern),
    ]
    if para_dict['initial_condition'] in ("self", "fixCentrality"):
        if "IPGlasma" in para_dict['initial_type']:
            initial_patterns = initial_state_filelist1
            if para_dict['save_ipglasma']:
                initial_patterns += initial_state_filelist2
            sources.append((event / f"ipglasma_results_{event_id}",
                            initial_patterns))
        if "3DMCGlauber" in para_dict['initial_type']:
            sources.append((event, glauber_filelist))
    if (para_dict['initial_type'] == "IPGlasma+KoMPoST"
            and para_dict['save_kompost']):
        name = kompost_output_name(para_dict['kompost_filename'])
        sources.append((event / f"kompost_results_{event_id}", [name]))
    if para_dict['compute_photons']:
        # MUSIC writes the photon spectra with its other results. Events
        # resumed from a checkpoint of the earlier separate photon stage have
        # them in photon_results_<id>.
        for folder in (f"hydro_results_{event_id}",
                       f"photon_results_{event_id}"):
            sources.append((event/folder, [PHOTON_OUTPUT_PATTERN]))
    if para_dict['compute_polarization']:
        sources.append((event / f"spin_results_{event_id}",
                        SPIN_OUTPUT_PATTERNS))

    for folder, patterns in sources:
        for pattern in patterns:
            for filename in folder.glob(pattern):
                if filename.is_file() and filename.name not in files:
                    files[filename.name] = filename
                    archived_sources.add(filename)

    target = event / f"{results_name}.h5"
    temporary = target.with_suffix(".h5.tmp")
    cut_file = centrality_file(event, event_id)
    print(f"[{time.asctime()}] Packaging {spvnfolder} in HDF5", flush=True)
    try:
        with h5py.File(temporary, "w") as archive:
            group = archive.create_group(results_name)
            if cut_file.is_file():
                # The 3D-Glauber centrality cut of the event (%), and for an
                # event-averaged source the number of events averaged
                cut = np.atleast_1d(np.loadtxt(cut_file))
                group.attrs["centrality_min"] = cut[0]
                group.attrs["centrality_max"] = cut[1]
                group.attrs["centrality"] = np.bytes_(f"{cut[0]:g}-{cut[1]:g}")
                if len(cut) > 2 and cut[2] > 0:
                    group.attrs["n_averaged_events"] = int(cut[2])
            for name, filename in files.items():
                if "usedParameters" in name:
                    with filename.open() as params:
                        for index, line in enumerate(params):
                            group.attrs.create(str(index),
                                               np.bytes_(line.rstrip('\n')))
                    continue
                data = np.loadtxt(filename, dtype="float32")
                if name in REQUIRED_ANALYSIS_FILES and not data.size:
                    raise ValueError(f"{filename} contains no numeric data")
                compression = ({"compression": "gzip", "compression_opts": 9}
                               if data.ndim else {})
                dataset = group.create_dataset(name, data=data, **compression)
                with filename.open() as raw_file:
                    header = raw_file.readline()
                if header.startswith("#"):
                    dataset.attrs.create("header", np.bytes_(header))
        replace(temporary, target)
    except (OSError, ValueError, TypeError) as error:
        print(f"Could not package event {event_id}: {error}", flush=True)
        return False
    finally:
        temporary.unlink(missing_ok=True)

    for filename in archived_sources:
        filename.unlink(missing_ok=True)
    cut_file.unlink(missing_ok=True)
    # The averaged source is too large for the event archive; a copy stays
    # with the hydro results when they are saved.
    (event/f"event_averaged_source_{event_id}.dat").unlink(missing_ok=True)
    shutil.rmtree(spvnfolder, ignore_errors=True)
    return True


def remove_unwanted_outputs(final_results_folder, event_id, para_dict):
    """
        This function removes all hydro surfaces and transport results
        if they are unwanted to save space

    """
    if not para_dict["save_ipglasma"]:
        ipglasmafolder = path.join(final_results_folder,
                                   "ipglasma_results_{}".format(event_id))
        shutil.rmtree(ipglasmafolder, ignore_errors=True)

    if not para_dict["save_kompost"]:
        kompostfolder = path.join(final_results_folder,
                                  "kompost_results_{}".format(event_id))
        shutil.rmtree(kompostfolder, ignore_errors=True)

    if not para_dict["save_hydro"]:
        hydrofolder = path.join(final_results_folder,
                                "hydro_results_{}".format(event_id))
        shutil.rmtree(hydrofolder, ignore_errors=True)

    if para_dict["compute_polarization"]:
        spinfolder = path.join(final_results_folder,
                               "spin_results_{}".format(event_id))
        shutil.rmtree(spinfolder, ignore_errors=True)

    if para_dict["analyze_HBT"]:
        shutil.rmtree(hbt_results_folder(final_results_folder, event_id),
                      ignore_errors=True)

    if not para_dict["save_transport"]:
        remove_particle_samples(final_results_folder, event_id)

    if para_dict["compute_photons"]:
        # only from checkpoints of the earlier separate photon stage
        photonfolder = path.join(final_results_folder,
                                 "photon_results_{}".format(event_id))
        shutil.rmtree(photonfolder, ignore_errors=True)


def checkPoint(startTime, checkPointFileName, finalResultsFolder):
    if time.time() - startTime > 43200:
        # Publish the archive only after all event files have been written.
        temporary = f"{checkPointFileName}.tmp"
        with tarfile.open(temporary, "w:gz") as archive:
            archive.add(finalResultsFolder)
        replace(temporary, checkPointFileName)
        sys.exit(85)


def restore_checkpoint(filename, final_results_folder, event_id):
    if not path.isfile(filename):
        return
    obsolete_links = {
        f"{final_results_folder}/photon_results_{event_id}/evolution_all_xyeta.dat",
        f"{final_results_folder}/spin_results_{event_id}/surface.dat",
    }
    with TemporaryDirectory(prefix=".restore-", dir=".") as work:
        try:
            # tarfile stops at the end of the tar data and does not reach the
            # gzip checksum, so damaged contents would be restored silently.
            with gzip.open(filename, "rb") as stream:
                while stream.read(1 << 20):
                    pass
            with tarfile.open(filename, "r:gz") as archive:
                # Legacy archives included absolute links to the old worker's
                # inputs.
                members = (member for member in archive
                           if not (member.issym()
                                   and member.name in obsolete_links))
                archive.extractall(work, members=members)
            restored = Path(work, final_results_folder)
            if not restored.is_dir():
                raise tarfile.ReadError(f"no {final_results_folder} in the archive")
        except (tarfile.ReadError, EOFError, zlib.error,
                gzip.BadGzipFile) as error:
            # Other errors, such as a full disk, must not discard the archive.
            print(f"Checkpoint {filename} is damaged and is not used: {error}",
                  flush=True)
            replace(filename, Path(filename).with_name(
                f"damaged_{Path(filename).name}"))
            return
        shutil.rmtree(final_results_folder, ignore_errors=True)
        shutil.move(restored, final_results_folder)
    remove(filename)


def prepare_event(para_dict_, event_id):
    """Run the stages that share MUSIC and the initial-state folders.

    These are the checkpoint restore, the initial state, KoMPoST and MUSIC.
    Everything they publish goes to EVENT_RESULTS_<event_id> by rename.
    Return the state that finish_event needs.
    """
    initial_condition = para_dict_['initial_condition']
    initial_type = para_dict_['initial_type']
    final_results_folder = f"EVENT_RESULTS_{event_id}"
    state = {"event_id": event_id, "folder": final_results_folder}

    # Restore the OSG checkpoint before checking the event outputs.
    restore_checkpoint(f"{final_results_folder}.tar.gz", final_results_folder,
                       event_id)
    makedirs(final_results_folder, exist_ok=True)
    results_name = f"spvn_results_{event_id}"
    results_file = path.join(final_results_folder, f"{results_name}.h5")
    if packaged_event_is_good(results_file, results_name):
        return {**state, "status": "packaged"}
    Path(results_file).unlink(missing_ok=True)
    if analysis_is_ready(final_results_folder, event_id, para_dict_):
        return {**state, "status": "analysis_ready"}

    print(
        f"[{time.asctime()}] Event {event_id}: getting initial conditions ...",
        flush=True)
    try:
        centrality = None
        if (initial_type.startswith("3DMCGlauber")
                and initial_condition in ("self", "fixCentrality")):
            centrality = glauber_centrality(initial_condition, event_id,
                                            para_dict_)
        init_status, ifile = get_initial_condition(initial_condition,
                                                   initial_type, int(event_id),
                                                   para_dict_['seed_add'],
                                                   final_results_folder,
                                                   centrality)
        if init_status and initial_type == "3DMCGlauber_consttau":
            filename = path.basename(ifile)
            shutil.copyfile(ifile, "MUSIC/initial/initial_TA.dat")
            shutil.copyfile(
                path.join(initial_condition, re.sub("TA", "TB", filename)),
                "MUSIC/initial/initial_TB.dat")
    except (OSError, ValueError, KeyError, AttributeError) as error:
        print(f"Initial condition for event {event_id} failed: {error}",
              flush=True)
        init_status = False
    if not init_status:
        print(f"Initial condition for event {event_id} unavailable", flush=True)
        return {**state, "status": "initial_failed"}

    if initial_type == "IPGlasma+KoMPoST":
        kompost_output = run_kompost(final_results_folder, event_id,
                                     para_dict_['kompost_filename'])
        if kompost_output is None:
            print(f"KoMPoST failed for event {event_id}", flush=True)
            return {**state, "status": "failed"}
        stage_input_link(kompost_output, "MUSIC/initial/epsilon-u-Hydro.dat")

    hydro_success, hydro_folder_name = run_hydro_event(
        final_results_folder, event_id, para_dict_['compute_photons'])
    if not hydro_success:
        print("\U000026D4  {} did not finish properly, skipped.".format(
            hydro_folder_name),
              flush=True)
        return {**state, "status": "failed"}

    if (initial_type == "3DMCGlauber_dynamical"
            and initial_condition in ("self", "fixCentrality")):
        # Retain the initial strings alongside saved hydrodynamic results.
        # The averaged source (132 MB by default) is kept there only if the
        # hydro results are saved.
        if glauber_averaged_source() is None:
            shutil.copyfile(
                ifile,
                path.join(final_results_folder, hydro_folder_name,
                          f"strings_{event_id}.dat"))
        elif para_dict_['save_hydro']:
            shutil.copyfile(
                ifile,
                path.join(final_results_folder, hydro_folder_name,
                          path.basename(ifile)))
    return {**state, "status": "hydro_ready", "hydro": hydro_folder_name}


def finish_event(para_dict_, state, startTime):
    """Run iSS with the afterburner, the analysis and packaging.

    Return "ok", "initial_failed" or "failed".
    """
    status = state["status"]
    event_id = state["event_id"]
    final_results_folder = state["folder"]
    CHECKPOINT_FILENAME = f"{final_results_folder}.tar.gz"
    if status in ("initial_failed", "failed"):
        return status
    if status == "packaged":
        print(f"Event {event_id} already packaged", flush=True)
        spvnfolder = path.join(final_results_folder, f"spvn_results_{event_id}")
        if path.isdir(spvnfolder):
            remove_unwanted_outputs(final_results_folder, event_id, para_dict_)
            shutil.rmtree(spvnfolder)
        return "ok"
    if status == "analysis_ready":
        if zip_results_into_hdf5(final_results_folder, event_id, para_dict_):
            remove_unwanted_outputs(final_results_folder, event_id, para_dict_)
            return "ok"
        return "failed"

    hydro_folder_name = state["hydro"]
    if para_dict_["check_point_flag"]:
        checkPoint(startTime, CHECKPOINT_FILENAME, final_results_folder)

    stage_toolkit_rapidity_shift(para_dict_, final_results_folder)
    n_transport = para_dict_['n_transport']
    n_transport_folders = n_transport
    if para_dict_["compute_polarization"]:
        n_transport_folders += 1
    if not prepare_surface_files_for_transport(
            final_results_folder, hydro_folder_name, n_transport_folders):
        return "failed"

    transport_success, particle_file_path = run_transport_shell(
        n_transport, final_results_folder, event_id, para_dict_, startTime,
        CHECKPOINT_FILENAME, para_dict_['particle_input'])
    if not transport_success:
        print("\U000026D4  {} did not finish properly, skipped.".format(
            particle_file_path),
              flush=True)
        return "failed"

    if not run_spvn_analysis(
            particle_file_path, para_dict_['num_threads'], final_results_folder,
            event_id, para_dict_['particle_input'], para_dict_['analyze_HBT']):
        print(f"Analysis failed for event {event_id}", flush=True)
        return "failed"

    if not zip_results_into_hdf5(final_results_folder, event_id, para_dict_):
        return "failed"
    remove_unwanted_outputs(final_results_folder, event_id, para_dict_)
    return "ok"


def run_prepare_in_producer(para_dict_, event_id):
    """Run prepare_event with its commands registered as look-ahead commands."""
    _producer.active = True
    try:
        return prepare_event(para_dict_, event_id)
    finally:
        _producer.active = False


def main(para_dict_):
    """Run the events of the job.

    With pipelining, the initial state and MUSIC of event k+1 run in a
    producer thread while event k is sampled, transported and analyzed.
    At most one event runs ahead.
    """
    startTime = time.time()
    read_mode = toolkit_parameter("read_in_mode")
    para_dict_['analyze_HBT'] = toolkit_parameter("analyze_HBT") == 1
    para_dict_['particle_input'] = ("particle_samples.gz"
                                    if read_mode == 10 else "particle_list.bin")
    print("\U0001F3CE  [{}] Number of threads: {}".format(
        time.asctime(), para_dict_['num_threads']),
          flush=True)

    event_ids = [
        str(iev + para_dict_['hydro_id0'])
        for iev in range(para_dict_['n_hydro'])
    ]
    outcomes = []
    if not para_dict_.get('pipeline_hydro', False):
        for event_id in event_ids:
            state = prepare_event(para_dict_, event_id)
            outcomes.append(finish_event(para_dict_, state, startTime))
    else:
        pool = ThreadPoolExecutor(max_workers=1)
        previous_handler = signal.signal(signal.SIGTERM, exit_on_signal)
        try:
            future = pool.submit(run_prepare_in_producer, para_dict_,
                                 event_ids[0])
            for index, event_id in enumerate(event_ids):
                state = future.result()
                if index + 1 < len(event_ids):
                    future = pool.submit(run_prepare_in_producer, para_dict_,
                                         event_ids[index + 1])
                outcomes.append(finish_event(para_dict_, state, startTime))
        except BaseException:
            # A checkpoint (exit 85) or any error: stop the look-ahead hydro.
            # Its event folder only holds stages that finished.
            stop_producer(pool)
            raise
        finally:
            signal.signal(signal.SIGTERM, previous_handler)
        pool.shutdown(wait=True)

    if "initial_failed" in outcomes:
        sys.exit(71)
    if "failed" in outcomes:
        sys.exit(73)


if __name__ == "__main__":
    # The only named options; the others are positional.
    option_parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    option_parser.add_argument("--pipeline_hydro", action="store_true")
    option_parser.add_argument("--centrality_bins",
                               type=parse_centrality_bins)
    options, positional = option_parser.parse_known_args()
    PIPELINE_HYDRO = options.pipeline_hydro
    sys.argv[1:] = positional
    try:
        INITIAL_CONDITION_TYPE = str(sys.argv[1])
        INITIAL_CONDITION_DATABASE = str(sys.argv[2])
        N_HYDRO_EVENTS = int(sys.argv[3])
        HYDRO_EVENT_ID0 = int(sys.argv[4])
        N_TRANSPORT = int(sys.argv[5])
        N_THREADS = int(sys.argv[6])
        SAVE_IPGLASMA = (sys.argv[7].lower() == "true")
        SAVE_KOMPOST = (sys.argv[8].lower() == "true")
        SAVE_HYDRO = (sys.argv[9].lower() == "true")
        SAVE_TRANSPORT = (sys.argv[10].lower() == "true")
        SEED_ADD = int(sys.argv[11])
        COMP_POLARIZATION = (sys.argv[12].lower() == "true")
        COMP_PHOTONS = (sys.argv[13].lower() == "true")
        CHECK_POINT = (sys.argv[14].lower() == "true")
        AFTERBURNER_TYPE = str(sys.argv[15]).lower()
    except (IndexError, ValueError):
        print_usage()
        sys.exit(2)

    if N_TRANSPORT < 1:
        print("n_transport must be at least 1", flush=True)
        sys.exit(2)

    try:
        KOMPOST_FILENAME = str(sys.argv[16])
    except IndexError:
        KOMPOST_FILENAME = "ekt_tIn01_tOut08"

    known_initial_types = [
        "IPGlasma",
        "IPGlasma+KoMPoST",
        "3DMCGlauber_dynamical",
        "3DMCGlauber_participants",
        "3DMCGlauber_consttau",
    ]
    if INITIAL_CONDITION_TYPE not in known_initial_types:
        print("\U0001F6AB  "
              + "Do not recognize the initial condition type: {}".format(
                  INITIAL_CONDITION_TYPE),
              flush=True)
        sys.exit(1)

    if (options.centrality_bins is not None
            and (INITIAL_CONDITION_TYPE != "3DMCGlauber_dynamical"
                 or INITIAL_CONDITION_DATABASE != "self"
                 or glauber_averaged_source() is None)):
        print("--centrality_bins needs event-averaged 3D-Glauber sources "
              "(MUSIC Initial_profile 132) with database self",
              flush=True)
        sys.exit(2)

    para_dict = {
        'initial_condition': INITIAL_CONDITION_DATABASE,
        'initial_type': INITIAL_CONDITION_TYPE,
        'n_hydro': N_HYDRO_EVENTS,
        'hydro_id0': HYDRO_EVENT_ID0,
        'n_transport': N_TRANSPORT,
        'num_threads': N_THREADS,
        'save_ipglasma': SAVE_IPGLASMA,
        'save_kompost': SAVE_KOMPOST,
        'save_hydro': SAVE_HYDRO,
        'save_transport': SAVE_TRANSPORT,
        'compute_polarization': COMP_POLARIZATION,
        'compute_photons': COMP_PHOTONS,
        'seed_add': SEED_ADD,
        'check_point_flag': CHECK_POINT,
        'afterburner_type': AFTERBURNER_TYPE,
        'kompost_filename': KOMPOST_FILENAME,
        'pipeline_hydro': PIPELINE_HYDRO,
        'centrality_bins': options.centrality_bins or CENTRALITY_BINS,
    }

    main(para_dict)
