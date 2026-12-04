"""Helpers shared by the native and container job generators."""

from contextlib import contextmanager
import importlib.util
from os.path import samestat
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory, mkdtemp


# fraction of the jobs (low, high), centrality bin, fraction of the events
centrality_list = [(0.00, 0.15, '0-5', 0.05), (0.15, 0.30, '5-10', 0.05),
                   (0.30, 0.45, '10-20', 0.10), (0.45, 0.55, '20-30', 0.10),
                   (0.55, 0.65, '30-40', 0.10), (0.65, 0.75, '40-50', 0.10),
                   (0.75, 0.80, '50-60', 0.10), (0.80, 0.85, '60-70', 0.10),
                   (0.85, 0.90, '70-80', 0.10), (0.90, 0.95, '80-90', 0.10),
                   (0.95, 1.00, '90-100', 0.10)]


def uses_minimum_bias_database(parameters):
    return (parameters.control_dict["initial_state_type"]
            in ("IPGlasma", "IPGlasma+KoMPoST")
            and parameters.ipglasma_dict["type"] == "minimumbias")


def minimum_bias_plan(pattern, first_event, n_jobs, n_hydro):
    """Distribute the jobs of a campaign over the centrality databases.

    Returns (centrality bin, database, first event, number of events) of every
    job. Each bin starts at first_event in its own database.
    """
    try:
        databases = [pattern.format(label) for _, _, label, _ in centrality_list]
    except (IndexError, KeyError, ValueError) as error:
        raise ValueError(f"Invalid database_name_pattern {pattern}") from error
    if len(set(databases)) < len(databases):
        raise ValueError("database_name_pattern needs a centrality placeholder "
                         f"such as {{0:s}} with type minimumbias: {pattern}")
    plan = []
    for job in range(n_jobs):
        fraction = job/n_jobs
        for (low, high, label, weight), database in zip(centrality_list, databases):
            if low <= fraction < high:
                break
        if not plan or plan[-1][0] != label:
            next_event = first_event
        count = max(1, int(n_hydro*weight/(high - low) + 0.1))
        plan.append((label, database, next_event, count))
        next_event += count

    total = sum(count for _, _, _, count in plan)
    shares = {label: sum(row[3] for row in plan if row[0] == label)/total
              for _, _, label, _ in centrality_list}
    uneven = [f"{label}%: {shares[label]:.1%}"
              for _, _, label, weight in centrality_list
              if abs(shares[label] - weight) > 0.1*weight]
    if uneven:
        print("Warning: the events are not distributed as minimum bias ("
              + ", ".join(uneven) + "). Use a multiple of 20 jobs and of 3 "
              "events per job.", file=sys.stderr)
    return plan


def write_bin_parameters(source, destination, database):
    """Write a parameter file that reads one centrality database."""
    # The native generator formats the pattern again.
    settings = {"type": "fixed", "database_name_pattern":
                database.replace("{", "{{").replace("}", "}}")}
    destination.write_bytes(
        source.read_bytes() +
        ("\n\n# Centrality bin of this job\n"
         "ipglasma_dict = {**globals().get('ipglasma_dict', {}), "
         f"**{settings!r}}}\n").encode())


def validate_run_parameters(parameters):
    control = parameters.control_dict
    initial_type = control["initial_state_type"]
    ipglasma_types = ("IPGlasma", "IPGlasma+KoMPoST")
    if initial_type not in (*ipglasma_types, "3DMCGlauber_dynamical",
                            "3DMCGlauber_participants", "3DMCGlauber_consttau"):
        raise ValueError(f"Unknown initial condition type: {initial_type}")
    if initial_type in ipglasma_types:
        mode = parameters.ipglasma_dict["type"]
        if mode not in ("self", "fixed", "minimumbias"):
            raise ValueError(f"Unknown IPGlasma initial condition mode: {mode}")
    afterburner = control["afterburner_type"]
    if (not isinstance(afterburner, str)
            or afterburner.lower() not in ("urqmd", "smash", "jam", "decay")):
        raise ValueError(f"Unknown afterburner type: {afterburner}")
    iterations = control["afterburner_nIter"]
    if type(iterations) is not int or iterations < 1:
        raise ValueError("afterburner_nIter must be a positive integer")


def load_parameter_master(package_root):
    filename = Path(package_root, "config", "parameters_dict_master.py")
    spec = importlib.util.spec_from_file_location("parameters_dict_master",
                                                  filename)
    master = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(master)
    return master


def mpi_layout(n_jobs, n_threads, threads_per_node):
    tasks_per_node = min(n_jobs, threads_per_node//n_threads)
    if tasks_per_node == 0:
        raise ValueError(f"{n_threads} threads exceed the configured "
                         f"{threads_per_node} threads per node")
    return (n_jobs + tasks_per_node - 1)//tasks_per_node, tasks_per_node


def mpi_run_and_collect(run_command, collector, results, *, runtime=""):
    """Batch commands that run the MPI step and gather its results.

    If a job fails, the finished events are copied and the campaign is left
    in place, so that submitting it again runs only what is missing.
    """
    prefix = f"{runtime} " if runtime else ""
    return f"""status=0
{run_command} || status=$?
if [ "$status" -ne 0 ]; then
    echo "Some jobs failed (status $status). Copying the finished events."
    echo "Submit this script again to run the rest."
    {prefix}python3 ./snapshot_results.py "$PWD" "{results}/$(basename "$PWD")_partial_$SLURM_JOB_ID" || true
    exit "$status"
fi

# after all runs finish, collect results into one hdf5 file
# and transfer it to {results}
mkdir -p temp
{prefix}./{collector} "$PWD" temp
mkdir -p "{results}"
cp -r temp/* "{results}/"
"""


@contextmanager
def staged_job_directory(destination):
    """Publish a job tree only after generation succeeds."""
    existing = destination.exists() or destination.is_symlink()
    if existing:
        if not destination.is_dir() or destination.is_symlink():
            raise FileExistsError(f"Not a regular directory: {destination}")
        try:
            answer = input(f"Replace existing job directory {destination}? [y/N] ")
        except EOFError:
            answer = ""
        if answer.strip().lower() not in ("y", "yes"):
            raise FileExistsError(f"Kept existing directory {destination}")
        original = destination.stat()

    with TemporaryDirectory(prefix=f".{destination.name}-",
                            dir=destination.parent) as work:
        staged = Path(work, destination.name)
        staged.mkdir()
        yield staged

        if not existing:
            if destination.exists() or destination.is_symlink():
                raise FileExistsError(f"Job directory appeared: {destination}")
            staged.rename(destination)
            return

        if destination.is_symlink() or not samestat(destination.stat(),
                                                    original):
            raise FileExistsError(f"Job directory changed: {destination}")
        # A sibling directory keeps both renames on the same filesystem.
        saved = Path(mkdtemp(prefix=f".{destination.name}-previous-",
                             dir=destination.parent))
        previous = saved / destination.name
        destination.rename(previous)
        try:
            staged.rename(destination)
        except BaseException:
            previous.rename(destination)
            saved.rmdir()
            raise
        shutil.rmtree(saved)
