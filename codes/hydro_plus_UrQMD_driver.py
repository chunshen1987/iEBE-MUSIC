#!/usr/bin/env python3
"""This is a drive script to run hydro + hadronic cascade simulation"""

from concurrent.futures import ThreadPoolExecutor
from subprocess import call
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
          + "[kompost_output_tag]")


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


def mapEventIdToCentrality(event_id):
    """This function maps the event_id to centrality bin for 3D-Glauber model
       It makes sure the centrality are evenly distributed over different
       simulation jobs when nev > 1
    """
    event_id = event_id % 100
    b = event_id % 10
    a = int((event_id - b)/10)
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


def input_seed(filename, parameter):
    """Read the base seed from a "name value" or "name = value" input file."""
    if Path(filename).is_file():
        for line in Path(filename).read_text().splitlines():
            fields = line.split("#", 1)[0].replace("=", " ").split()
            if len(fields) > 1 and fields[0] == parameter:
                return int(float(fields[1]))
    return -1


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
                             final_results_folder):
    """Use the event archive as the source of truth for the Glauber inputs."""
    dynamical = initial_type == "3DMCGlauber_dynamical"
    model_output = "strings" if dynamical else "participants"
    initial_name = (f"strings_{event_id}.dat" if dynamical
                    else f"participants_event_{event_id}.dat")
    results = Path(final_results_folder)
    initial_file = results / initial_name
    generated_initial = f"{model_output}_event_0.dat"
    archived = {
        generated_initial: initial_file,
        "spectators_event_0.dat": results / f"spectators_{event_id}.dat",
        "binaryCollisions_event_0.dat": (
            results / f"binaryCollisions_event_{event_id}.dat"),
    }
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
        for filename in (*archived.values(), shift_file):
            filename.unlink(missing_ok=True)
        for output in (*archived, "rapidity_shift.dat"):
            (glauber_folder / output).unlink(missing_ok=True)
        if dynamical:
            for pattern in diagnostics:
                for folder in (glauber_folder, results):
                    for filename in folder.glob(pattern):
                        filename.unlink()

        command = ["./3dMCGlb.e", "1", "input",
                   str(glauber_seed(event_id, seed_add))]
        if database == "self":
            cen_min = mapEventIdToCentrality(event_id)
            command.extend([f"cenMin={cen_min}", f"cenMax={cen_min + 1}"])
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

    music_input = "strings.dat" if dynamical else "participants_event.dat"
    shutil.copyfile(initial_file, Path("MUSIC", "initial", music_input))
    toolkit_shift = Path("hadronic_afterburner_toolkit", "rapidity_shift.dat")
    toolkit_shift.unlink(missing_ok=True)
    if dynamical and nonempty_file(shift_file):
        shutil.copyfile(shift_file, toolkit_shift)
    return True, str(initial_file)


def get_initial_condition(database, initial_type, event_id, seed_add,
                          final_results_folder):
    """Fetch or generate the initial state and stage it for the next code."""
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
                                             seed_add, final_results_folder)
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
    print("\U0001F3B6  Run IPGlasma ... ", flush=True)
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


def hydro_finished(folder, exit_status=None):
    """Validate a fresh exit status or the completion record from a prior run."""
    completed = (path.isfile(path.join(folder, STAGE_COMPLETE))
                 if exit_status is None else exit_status == 0)
    return (completed and hydro_surface_file(folder) is not None
            and nonempty_file(path.join(folder, "music_input")))


def run_hydro_event(final_results_folder, event_id):
    """Run MUSIC unless a complete result is already available."""
    hydro_folder_name = f"hydro_results_{event_id}"
    results_folder = path.join(final_results_folder, hydro_folder_name)
    if hydro_finished(results_folder):
        print(f"Reusing MUSIC results in {results_folder}", flush=True)
        return True, hydro_folder_name

    discard_hydro_dependents(final_results_folder, event_id)
    shutil.rmtree(results_folder, ignore_errors=True)
    local_results = "MUSIC/hydro_results"
    shutil.rmtree(local_results, ignore_errors=True)
    print(f"[{time.asctime()}] Playing MUSIC ...", flush=True)
    status = call(["bash", "./run_hydro.sh"])
    success = hydro_finished(local_results, status)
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
    print(f"[{time.asctime()}] Run KoMPoST ...", flush=True)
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


def run_photon(final_results_folder, event_id, hydro_folder_name):
    """Reuse photon spectra or run radiation with staged MUSIC inputs."""
    results = Path(final_results_folder, f"photon_results_{event_id}")
    if ((results / STAGE_COMPLETE).is_file()
            and has_stage_output(results, (PHOTON_OUTPUT_PATTERN,))):
        return True

    shutil.rmtree(results, ignore_errors=True)
    hydro = Path(final_results_folder, hydro_folder_name)
    evolution = hydro / "evolution_all_xyeta.dat"
    if not nonempty_file(evolution):
        print(f"Photon input missing or empty: {evolution}", flush=True)
        return False

    local_results = Path("photonEmission_hydroInterface", "results")
    shutil.rmtree(local_results, ignore_errors=True)
    local_results.mkdir()
    stage_input_link(evolution, local_results / evolution.name)
    shutil.copyfile(hydro / "music_input", local_results / "music_input")
    print(f"[{time.asctime()}] Run photon ...", flush=True)
    if (call(["bash", "./run_photon.sh"]) != 0
            or not has_stage_output(local_results, (PHOTON_OUTPUT_PATTERN,))):
        return False
    (local_results / evolution.name).unlink(missing_ok=True)
    (local_results / STAGE_COMPLETE).touch()
    shutil.move(local_results, results)
    return True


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
            print(f"[{time.asctime()}] Running spin calculations ...", flush=True)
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

    print(f"[{time.asctime()}] Running iSS with {para_dict['afterburner_type']} ...",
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

    print(f"\U0001F3CD  [{time.asctime()}] Running spvn analysis ...", flush=True)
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
    # analysis directory before writing the HDF5 file.
    for enabled, stage, patterns in (
            (para_dict["compute_photons"], "photon", (PHOTON_OUTPUT_PATTERN,)),
            (para_dict["compute_polarization"], "spin", SPIN_OUTPUT_PATTERNS)):
        if enabled and not (has_stage_output(raw_analysis, patterns)
                            or has_stage_output(
                                event / f"{stage}_results_{event_id}", patterns)):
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
        sources.append((event / f"photon_results_{event_id}",
                        [PHOTON_OUTPUT_PATTERN]))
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
    print(f"[{time.asctime()}] Packaging {spvnfolder} in HDF5", flush=True)
    try:
        with h5py.File(temporary, "w") as archive:
            group = archive.create_group(results_name)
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


def main(para_dict_):
    """This is the main function"""
    startTime = time.time()
    initial_condition = para_dict_['initial_condition']
    initial_type = para_dict_['initial_type']
    num_threads = para_dict_['num_threads']
    n_transport = para_dict_['n_transport']
    read_mode = toolkit_parameter("read_in_mode")
    para_dict_['analyze_HBT'] = toolkit_parameter("analyze_HBT") == 1
    particle_input = "particle_samples.gz" if read_mode == 10 else "particle_list.bin"
    curr_time = time.asctime()
    print("\U0001F3CE  [{}] Number of threads: {}".format(
        curr_time, num_threads),
          flush=True)

    idx0 = para_dict_['hydro_id0']
    nev = para_dict_['n_hydro']
    exitErrorTrigger = False
    exitErrorTriggerInitial = False
    for iev in range(nev):
        curr_time = time.asctime()

        event_id = str(iev + idx0)
        final_results_folder = "EVENT_RESULTS_{}".format(event_id)

        # Restore the OSG checkpoint before checking the event outputs.
        CHECKPOINT_FILENAME = f"{final_results_folder}.tar.gz"
        restore_checkpoint(CHECKPOINT_FILENAME, final_results_folder, event_id)

        makedirs(final_results_folder, exist_ok=True)
        results_name = f"spvn_results_{event_id}"
        results_file = path.join(final_results_folder, f"{results_name}.h5")
        spvnfolder = path.join(final_results_folder, results_name)
        if packaged_event_is_good(results_file, results_name):
            print(f"Event {event_id} already packaged", flush=True)
            if path.isdir(spvnfolder):
                remove_unwanted_outputs(final_results_folder, event_id,
                                        para_dict_)
                shutil.rmtree(spvnfolder)
            continue
        Path(results_file).unlink(missing_ok=True)
        if analysis_is_ready(final_results_folder, event_id, para_dict_):
            if zip_results_into_hdf5(final_results_folder, event_id, para_dict_):
                remove_unwanted_outputs(final_results_folder, event_id, para_dict_)
            else:
                exitErrorTrigger = True
            continue

        print(f"[{curr_time}] Getting initial conditions ...", flush=True)
        try:
            init_status, ifile = get_initial_condition(
                initial_condition, initial_type, idx0 + iev,
                para_dict_['seed_add'], final_results_folder)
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
            print(f"Initial condition for event {event_id} unavailable",
                  flush=True)
            exitErrorTriggerInitial = True
            continue

        if initial_type == "IPGlasma+KoMPoST":
            kompost_output = run_kompost(final_results_folder, event_id,
                                         para_dict_['kompost_filename'])
            if kompost_output is None:
                print(f"KoMPoST failed for event {event_id}", flush=True)
                exitErrorTrigger = True
                continue
            stage_input_link(kompost_output, "MUSIC/initial/epsilon-u-Hydro.dat")

        # first run hydro
        hydro_success, hydro_folder_name = run_hydro_event(
            final_results_folder, event_id)

        if not hydro_success:
            # if hydro didn't finish properly, just skip this event
            print("\U000026D4  {} did not finish properly, skipped.".format(
                hydro_folder_name),
                  flush=True)
            exitErrorTrigger = True
            continue

        if (initial_type == "3DMCGlauber_dynamical"
                and initial_condition in ("self", "fixCentrality")):
            # Retain the initial strings alongside saved hydrodynamic results.
            shutil.copyfile(
                ifile, path.join(final_results_folder, hydro_folder_name,
                                 f"strings_{event_id}.dat"))

        if para_dict_["check_point_flag"]:
            checkPoint(startTime, CHECKPOINT_FILENAME, final_results_folder)

        if para_dict_['compute_photons']:
            if not run_photon(final_results_folder, event_id, hydro_folder_name):
                print(f"Photon calculation failed for event {event_id}",
                      flush=True)
                exitErrorTrigger = True
                continue
            if para_dict_["check_point_flag"]:
                checkPoint(startTime, CHECKPOINT_FILENAME, final_results_folder)

        n_transport_folders = n_transport
        if para_dict_["compute_polarization"]:
            n_transport_folders += 1
        # if hydro finishes properly, we continue to do hadronic transport
        status_success = prepare_surface_files_for_transport(
            final_results_folder, hydro_folder_name, n_transport_folders)
        if not status_success:
            exitErrorTrigger = True
            continue

        # Each worker runs iSS sampling and the configured afterburner.
        transport_success, particle_file_path = run_transport_shell(
            n_transport, final_results_folder, event_id, para_dict_, startTime,
            CHECKPOINT_FILENAME, particle_input)
        if not transport_success:
            print("\U000026D4  {} did not finish properly, skipped.".format(
                particle_file_path),
                  flush=True)
            exitErrorTrigger = True
            continue

        if not run_spvn_analysis(particle_file_path, num_threads,
                                 final_results_folder, event_id, particle_input,
                                 para_dict_['analyze_HBT']):
            print(f"Analysis failed for event {event_id}", flush=True)
            exitErrorTrigger = True
            continue

        # zip results into a hdf5 database
        status = zip_results_into_hdf5(final_results_folder, event_id,
                                       para_dict_)

        # remove the unwanted outputs if event is finished properly
        if status:
            remove_unwanted_outputs(final_results_folder, event_id, para_dict_)
        else:
            exitErrorTrigger = True

    if exitErrorTriggerInitial:
        sys.exit(71)

    if exitErrorTrigger:
        sys.exit(73)


if __name__ == "__main__":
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
    }

    main(para_dict)
