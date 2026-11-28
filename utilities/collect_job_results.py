#!/usr/bin/env python3
"""Publish the HDF5 result of a single generated container job."""

import argparse
import os
from pathlib import Path
import re
import shutil
from tempfile import TemporaryDirectory

import h5py


EVENT_GROUP = re.compile(r"spvn_results_[0-9]+\Z")
EVENT_PREFIX = "EVENT_RESULTS_"


def valid_result(filename, expected):
    try:
        with h5py.File(filename, "r") as archive:
            return (len(archive) > 0
                    and (expected is None or len(archive) == expected)
                    and all(EVENT_GROUP.fullmatch(name)
                            and isinstance(archive[name], h5py.Group)
                            and len(archive[name]) > 0 for name in archive))
    except (OSError, ValueError):
        return False


def event_results(work, expected):
    plan = work / "event_plan.tsv"
    if plan.is_file():
        for row in plan.read_text().splitlines():
            job, first, count, _ = row.split("\t", 3)
            for event in range(int(first), int(first) + int(count)):
                yield work / f"event_{job}" / f"{EVENT_PREFIX}{event}"
        return

    # Existing images may generate jobs without an event plan.
    events = [folder for folder in work.glob("event_*/EVENT_RESULTS_*")
              if folder.is_dir()
              and folder.name[len(EVENT_PREFIX):].isdigit()]
    if expected is not None and len(events) != expected:
        raise ValueError(f"Found {len(events)} events in {work}; expected {expected}")
    yield from sorted(events)


def collect(work, output, expected):
    events = list(event_results(work, expected))
    if not events:
        raise ValueError(f"No completed events found in {work}")
    if expected is not None and len(events) != expected:
        raise ValueError(f"Found {len(events)} planned events in {work}; expected {expected}")
    with TemporaryDirectory(prefix=".collect-", dir=output.parent) as temporary:
        temporary = Path(temporary)
        combined = temporary / output.name
        with h5py.File(combined, "w") as destination:
            for event in events:
                event_id = event.name[len(EVENT_PREFIX):]
                group = f"spvn_results_{event_id}"
                with h5py.File(event / f"{group}.h5", "r") as source:
                    if not isinstance(source.get(group), h5py.Group) or not len(source[group]):
                        raise ValueError(f"Incomplete event result: {source.filename}")
                    if group in destination:
                        raise ValueError(f"Duplicate event group {group} in {work}")
                    source.copy(group, destination)

        # Preserve the layout used by the campaign collector for optional
        # hydro and particle outputs, including when work is on node-local disk.
        diagnostics = output.parent / "temp" / work.name
        for event in events:
            event_id = event.name[len(EVENT_PREFIX):]
            hydro = event / f"hydro_results_{event_id}"
            if hydro.is_dir():
                target = diagnostics / "HYDRO_RESULTS" / hydro.name
                shutil.copytree(hydro, target, dirs_exist_ok=True)
            for suffix in ("bin", "gz"):
                particles = event / f"particle_list_{event_id}.{suffix}"
                if particles.is_file():
                    target = diagnostics / "URQMD_RESULTS"
                    target.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(particles, target)
        os.replace(combined, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--work", type=Path)
    parser.add_argument("--expected", type=int)
    args = parser.parse_args()
    if args.work is None:
        if not valid_result(args.output, args.expected):
            parser.exit(1)
        return
    try:
        collect(args.work, args.output, args.expected)
    except (OSError, ValueError) as error:
        parser.exit(1, f"Could not collect job results: {error}\n")


if __name__ == "__main__":
    main()
