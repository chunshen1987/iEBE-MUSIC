"""Write host memory and scratch disk samples from inside an OSG job."""

import argparse
from collections import defaultdict
from datetime import datetime, timezone
import os
from pathlib import Path
import signal
import subprocess
import sys
from time import sleep


def job_rss_kib(root_pid, monitor_pid, proc=Path("/proc")):
    """Sum resident memory for the launcher's process tree."""
    children = defaultdict(list)
    resident_pages = {}
    for process in proc.iterdir():
        if not process.name.isdecimal():
            continue
        try:
            # The parent PID and RSS follow the parenthesized process name,
            # which can itself contain spaces and parentheses.
            stat = (process/"stat").read_bytes().rsplit(b")", 1)[1].split()
            pid = int(process.name)
            parent_pid = int(stat[1])
            pages = int(stat[21])
        except (OSError, ValueError, IndexError):
            # Processes may exit while /proc is being read.
            continue
        children[parent_pid].append(pid)
        resident_pages[pid] = pages
    if root_pid not in resident_pages:
        return None

    total = 0
    pending = [root_pid]
    while pending:
        pid = pending.pop()
        if pid != monitor_pid and pid in resident_pages:
            total += resident_pages.pop(pid)
            pending.extend(children[pid])
    return total*os.sysconf("SC_PAGE_SIZE") // 1024


def scratch_disk_kib():
    """Measure allocated disk blocks under the job's working directory."""
    try:
        result = subprocess.run(["du", "-skx", "."],
                                capture_output=True,
                                check=True,
                                timeout=5)
        return int(result.stdout.split()[0])
    except (OSError, subprocess.SubprocessError, IndexError, ValueError):
        return None


def write_sample(root_pid, kind):
    timestamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
    try:
        rss = job_rss_kib(root_pid, os.getpid())
    except OSError:
        rss = None
    disk = scratch_disk_kib()
    rss = "unavailable" if rss is None else rss
    disk = "unavailable" if disk is None else disk
    print(
        f"RESOURCE_USAGE {timestamp} {kind} host_rss_kib={rss} "
        f"scratch_disk_kib={disk}",
        flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("launcher_pid", type=int)
    parser.add_argument("--final", action="store_true")
    args = parser.parse_args()
    if args.final:
        write_sample(args.launcher_pid, "final")
        return

    signal.signal(signal.SIGTERM, lambda *_: sys.exit(0))
    while os.getppid() == args.launcher_pid:
        write_sample(args.launcher_pid, "periodic")
        sleep(30)


if __name__ == "__main__":
    main()
