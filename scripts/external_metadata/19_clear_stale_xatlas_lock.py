#!/usr/bin/env python3
"""Archive a verified terminal job's writer record and release its stale lock."""
import argparse
from datetime import datetime, timezone
import getpass
import os
from pathlib import Path
import re
import subprocess
import sys


def query(command):
    return subprocess.check_output(command, universal_newlines=True,
                                   stderr=subprocess.STDOUT, timeout=30)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cell_line", choices=("HCT116", "HEK293T"))
    parser.add_argument("expected_job_id", help="Job recorded in the stale lock")
    args = parser.parse_args()
    job = args.expected_job_id
    if not re.fullmatch(r"[0-9]+", job):
        parser.error("expected_job_id must contain digits only")

    default = Path.home() / "VC_reliability/raw/xatlas_v3"
    root = Path(os.environ.get("VC_XATLAS_RAW", str(default)))
    lock = root / (args.cell_line + "_filtered_dual_guide_cells.h5ad.writer-lock")
    if lock.is_symlink():
        raise RuntimeError("Refusing a symbolic-link lock directory")
    if not lock.exists():
        print("NO_STALE_LOCK " + args.cell_line)
        return
    if not lock.is_dir() or lock.stat().st_uid != os.getuid():
        raise RuntimeError("Lock must be a directory owned by the current user")

    entries = list(lock.iterdir())
    if len(entries) != 1:
        raise RuntimeError("Lock must contain exactly one owner record; inspect it")
    owner = entries[0]
    if (not re.fullmatch(r"owner_" + job + r"_[0-9]+", owner.name)
            or owner.is_symlink() or not owner.is_file()
            or owner.stat().st_uid != os.getuid()):
        raise RuntimeError("Owner record does not match the expected job and user")
    record = owner.read_bytes()
    if "JOB_ID=" + job not in record.decode("utf-8").splitlines():
        raise RuntimeError("JOB_ID inside the owner record does not match")

    active = query(["squeue", "-h", "-u", getpass.getuser(), "-o", "%i"])
    if job in active.split():
        raise RuntimeError("Owner job is still in the queue; lock retained")
    accounting = query(["sacct", "-X", "-n", "-P", "-j", job,
                        "--format=JobID,State"])
    rows = [line.split("|") for line in accounting.splitlines()]
    states = [row[1].strip() for row in rows
              if len(row) >= 2 and row[0].strip() == job and row[1].strip()]
    terminal = {"COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY",
                "NODE_FAIL", "PREEMPTED", "BOOT_FAIL", "DEADLINE", "REVOKED"}
    if len(states) != 1 or states[0].split()[0].rstrip("+") not in terminal:
        raise RuntimeError("Accounting must confirm this exact job has ended")
    if owner.read_bytes() != record or list(lock.iterdir()) != entries:
        raise RuntimeError("Owner record changed during verification; lock retained")

    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    archive = root / "stale_lock_records" / (
        args.cell_line + "_" + job + "_" + stamp + "_" + str(os.getpid()))
    archive.mkdir(parents=True, exist_ok=False)
    (archive / "verification.txt").write_text(
        "CELL_LINE=" + args.cell_line + "\nOWNER_JOB_ID=" + job
        + "\nVERIFIED_UTC=" + stamp + "\nACCOUNTING=" + accounting,
        encoding="utf-8")
    owner.rename(archive / owner.name)
    lock.rmdir()
    print("STALE_LOCK_RELEASED " + args.cell_line + " owner_job=" + job)
    print("OWNER_RECORD_ARCHIVED " + str(archive))


if __name__ == "__main__":
    try:
        main()
    except (OSError, RuntimeError, ValueError, subprocess.SubprocessError) as error:
        print("LOCK_RECOVERY_STOPPED: " + str(error), file=sys.stderr)
        sys.exit(1)
