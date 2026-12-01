"""Helpers shared by the native and container job generators."""

from contextlib import contextmanager
import importlib.util
from os.path import samestat
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory, mkdtemp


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


def mpi_run_and_collect(run_command, collector, results):
    """Batch commands that run the MPI step and gather its results.

    If a job fails, the finished events are copied and the campaign is left
    in place, so that submitting it again runs only what is missing.
    """
    return f"""status=0
{run_command} || status=$?
if [ "$status" -ne 0 ]; then
    echo "Some jobs failed (status $status). Copying the finished events."
    echo "Submit this script again to run the rest."
    python3 ./snapshot_results.py "$PWD" "{results}/$(basename "$PWD")_partial_$SLURM_JOB_ID" || true
    exit "$status"
fi

# after all runs finish, collect results into one hdf5 file
# and transfer it to {results}
mkdir -p temp
./{collector} "$PWD" temp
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
