#!/usr/bin/env python3
"""Run one generated job per MPI rank."""

from mpi4py import MPI
from subprocess import call
import sys

comm = MPI.COMM_WORLD
event_id = comm.Get_rank()
try:
    status = call(["bash", "submit_job.script"], cwd=f"event_{event_id}")
except OSError as error:
    print(f"event_{event_id}: {error}", flush=True)
    status = 1
if status < 0:
    status = 128 - status
if status != 0:
    print(f"event_{event_id} failed with status {status}", flush=True)
# MPI launchers may kill the other ranks when one exits with an error, so all
# ranks report the failure together once every job has ended.
sys.exit(comm.allreduce(status, op=MPI.MAX))
