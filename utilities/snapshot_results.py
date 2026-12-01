#!/usr/bin/env python3
"""Copy the finished events of a campaign into one HDF5 file.

The campaign folder is left unchanged, so its failed jobs can be rerun and
the regular collection stays possible.
"""

import argparse
from itertools import product
from pathlib import Path
import shutil
from string import ascii_lowercase
import sys

import h5py


TOOLS = ("collect_events.sh", "collect_events_singularity.sh",
         "combine_multiple_hdf5.py", "job_MPI_wrapper.py", "snapshot_results.py")


def result_files(campaign):
    """Results of every job: native events, or the archive of a container job."""
    jobs = [folder for folder in campaign.glob("event_*") if folder.is_dir()
            and folder.name.removeprefix("event_").isdigit()]
    for job in sorted(jobs, key=lambda folder: int(folder.name[6:])):
        events = sorted(job.glob("EVENT_RESULTS_*/spvn_results_*.h5"))
        yield from events
        if not events:
            for prefix in ("", "PARTIAL_"):
                archive = job / f"{prefix}RESULTS_{job.name[6:]}.h5"
                if archive.is_file():
                    yield archive
                    break


def unused_name(name, archive):
    """Label a repeated event ID with letters, as combine_multiple_hdf5.py."""
    length = 0
    while True:
        for letters in product(ascii_lowercase, repeat=length):
            candidate = name + "".join(letters)
            if candidate not in archive:
                return candidate
        length += 1


def snapshot(campaign, output):
    files = list(result_files(campaign))
    if not files:
        raise ValueError(f"No finished events in {campaign}")
    output.mkdir(parents=True)
    count = 0
    with h5py.File(output / f"{output.name}.h5", "w") as destination:
        for filename in files:
            try:
                with h5py.File(filename, "r") as source:
                    for name in source:
                        source.copy(name, destination,
                                    unused_name(name, destination))
                        count += 1
            except (OSError, ValueError) as error:
                print(f"Skipped {filename}: {error}", file=sys.stderr)
    # Keep the inputs with the results. Parameter files can have any name.
    if (campaign / "model_parameters").is_dir():
        shutil.copytree(campaign / "model_parameters", output / "model_parameters")
    for filename in campaign.iterdir():
        if (filename.is_file() and filename.name not in TOOLS
                and filename.suffix != ".script"
                and not filename.name.startswith(("job.o", "job.e"))):
            shutil.copy2(filename, output)
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("output", type=Path, help="new folder for the snapshot")
    args = parser.parse_args()
    try:
        count = snapshot(args.campaign, args.output)
    except (OSError, ValueError) as error:
        parser.exit(1, f"Could not save the finished events: {error}\n")
    print(f"Copied {count} finished events to {args.output}")


if __name__ == "__main__":
    main()
