#!/usr/bin/env python3
"""Run one generated job per MPI rank."""

from mpi4py import MPI
from subprocess import call
import sys

event_id = MPI.COMM_WORLD.Get_rank()
sys.exit(call(["bash", "submit_job.script"], cwd=f"event_{event_id}"))
