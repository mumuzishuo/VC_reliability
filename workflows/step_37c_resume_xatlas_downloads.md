# Step 37c · Resume the two partially downloaded X-Atlas inputs

## Latest confirmed checkpoint, 2026-12-11

The user's queue is empty. HCT116 retry 3316489 and HEK293T retry 3316490
both failed with exit code 75:0 after three seconds on 2026-12-09T21:54:03.
They stopped at the existing writer directories before starting the downloader.

The preceding writers, 3306736 and 3306737, were stopped by Slurm at
2026-12-09T15:20:11 because of the 48-hour job limit. Before that stop, a
30-second sample reported only 0.01 MiB/s for HCT116 and 0.00 MiB/s for HEK293T.
The exact filesystem sizes supplied on December 11 are:

| Context | Partial bytes | Downloaded | Expected total | Progress |
| --- | ---: | ---: | ---: | ---: |
| HCT116 | 172480142107 | 160.63 GiB | 194.98 GiB | 82.39% |
| HEK293T | 165784021423 | 154.40 GiB | 326.12 GiB | 47.34% |

No complete input or full-file MD5 acceptance has been reported.

## Recover a verified stale writer record, then resume

The new explicit recovery command requires a cell line and the expected previous
writer job ID. It checks the directory and owner record, requires the current
user to own both, reads the live queue, and requires accounting to show that exact
job in a terminal state. Queue/accounting errors, active owners, mismatched job
IDs, symlinks or unexpected directory contents stop recovery.

Only after these checks does it move the owner record into a unique directory
under `raw/xatlas_v3/stale_lock_records/`, save the accounting verification,
and remove the now-empty writer directory with `rmdir`.
It does not open, rename or delete an H5AD, partial transfer or advisory lock file.
There is no automatic lock-age expiry.

Use 3306736 and 3306737 as the expected previous writer IDs below; 3316489 and
3316490 were rejected before acquiring those locks. If the recorded owner differs,
the command stops for inspection rather than clearing a different owner's lock.

```bash
cd "$HOME/VC_reliability_repo" &&
git pull --ff-only origin dev &&
python3 scripts/external_metadata/19_clear_stale_xatlas_lock.py HCT116 3306736 &&
python3 scripts/external_metadata/19_clear_stale_xatlas_lock.py HEK293T 3306737 &&
mkdir -p logs/v02_xatlas_h5ad_intake &&
bash -n scripts/external_metadata/17_download_xatlas_h5ad.sh &&
sbatch slurm/step_37b_guard_xatlas_download.slurm HCT116 &&
sbatch slurm/step_37b_guard_xatlas_download.slurm HEK293T
```

The guarded entry point still excludes concurrent writers. Retain the partial
files; the downloader determines the actual resume offsets at runtime.

## Detect slow connections in future retries

After both reported download attempts had ended and the user supplied an empty
queue, the low-speed floor was raised from 1 KiB/s to **32 KiB/s for 300 seconds**.
This is below the previously observed healthy rate of roughly 0.4–0.7 MiB/s and
allows the client to reconnect when a connection keeps delivering only a trickle.
The 12-attempt limit, 300-second retry pauses and 48-hour Slurm limit remain.

This change does not guarantee network recovery or higher bandwidth. Expected
sizes, source URLs, published MD5 values, resume behavior and final-file
publication rules remain unchanged. Acceptance requires the full-file MD5 check
and the `XATLAS_GUARDED_INTAKE_COMPLETE` record.

Validation: Bash syntax and ten download/guard integration scenarios passed.
Ten isolated recovery CLI tests passed, including terminal-owner archival,
active-owner refusal, queue/accounting failure, mismatched metadata, unexpected
contents, symlink refusal, preservation of partial bytes and advisory locks,
and a repeat invocation after successful recovery. Slurm and network responses
are fixtures; no HPC lock was changed from this environment.

The recovery tests are reproducible with:

```bash
python3 -m unittest discover -s tests -p 'test_xatlas_lock_recovery.py' -v
```

## Historical checkpoint, 2026-12-07

The user's complete queue is empty. Both guarded retries ended before Slurm's
48-hour limit and retained their partial files:

| Context | Job | State | Elapsed | Slurm-reported end | Local partial file |
| --- | ---: | --- | --- | --- | --- |
| HCT116 | 3274076 | FAILED, 1:0 | 20:29:10 | 2026-12-04T21:51:14 | 93.65 / 194.98 GiB, 48.03% |
| HEK293T | 3274077 | FAILED, 1:0 | 20:29:11 | 2026-12-04T21:51:15 | 87.87 / 326.12 GiB, 26.94% |

Each first request failed with curl exit 6 (api.figshare.com name resolution).
The second request returned HTTP 206 and received new data: 30,437,284,506 bytes
for HCT116 and 30,502,858,792 bytes for HEK293T. Both then ended with curl exit 28:
"Operation too slow. Less than 1024 bytes/sec transferred the last 300 seconds."
The final three attempts failed with curl exit 7 and S3 connection refusal.

This confirms a low-speed abort followed by connection failures, not the
previously removed 36-hour operation deadline or the Slurm wall limit.
The near-simultaneous failures suggest a shared network interruption, but do not
identify whether the cause was a compute node, gateway or remote service.
The received bytes are retained; neither complete-file MD5 has been verified.

## December 7 retry policy

After confirmation that both jobs had ended, the shared downloader was changed
from five attempts with 15-second pauses to **12 attempts with 300-second pauses**.
Each curl invocation still starts at the pinned official URL and resumes the
current local prefix. If all attempts immediately fail, the pauses span about
55 minutes plus request time, rather than exhausting the retry budget in a few
seconds. Slurm still bounds the job at 48 hours.

The 1 KiB/s, 300-second low-speed protection remains enabled, as do the connection
timeout, single-writer guard, expected file size and full-file MD5 checks.
The change allows more recovery time; it does not repair DNS/S3 access or increase
download bandwidth. A stale writer directory is still inspected rather than
automatically deleted.

Ten local fixture-based integration scenarios passed, including recovery after
four connection failures and continuation after a partially received transfer
exits with code 28. Persistent failure preserves the prefix and releases the
guard; same-file concurrency is rejected even with advisory flock disabled.
The tests mock retry sleeping and network responses; they do not test HPC
connectivity.

Use the guarded commands below once per context after checking the live queue.
A complete byte count alone is not acceptance: require full-file MD5 and the
`XATLAS_GUARDED_INTAKE_COMPLETE` completion record.

## Historical checkpoint, 2026-12-04

No running or queued jobs were listed. Original HCT116 job 3252363 and
HEK293T job 3254594 both failed with exit code 1:0 after 36:01:14.
The partial files remain at the default data directory:

| Context | Downloaded | Total | Progress |
| --- | ---: | ---: | ---: |
| HCT116 | 65.30 GiB | 194.98 GiB | 33.5% |
| HEK293T | 59.46 GiB | 326.12 GiB | 18.2% |

The original error logs now confirm the failure sequence. Both first transfers
ended with curl exit 28 at the 36-hour operation deadline, before Slurm's 48-hour
limit. HCT116 had received 70,118,998,145 bytes and HEK293T 63,843,498,375 bytes.
Each then made four retries that failed with curl exit 7, reporting connection
refusal at s3-eu-west-1.amazonaws.com. The old deadline and subsequent connection
failures are distinct issues.
The fix removes the curl operation deadline. It keeps the connect timeout,
low-speed protection, five attempts, file size checks, full-file MD5,
SHA256 receipt and guarded single-writer entry point.
It does not guarantee S3 reachability or automatically extend Slurm wall time.

## Resume once for each context

Use the guarded Step 37b job. Keep all partial files and lock-owner records.
Do not remove a writer-lock directory without checking its recorded owner.

```bash
cd "$HOME/VC_reliability_repo" &&
git pull --ff-only origin dev &&
mkdir -p logs/v02_xatlas_h5ad_intake &&
bash -n scripts/external_metadata/17_download_xatlas_h5ad.sh &&
bash -n scripts/external_metadata/18_guard_xatlas_download.sh &&
bash -n slurm/step_37b_guard_xatlas_download.slurm &&
sbatch slurm/step_37b_guard_xatlas_download.slurm HCT116 &&
sbatch slurm/step_37b_guard_xatlas_download.slurm HEK293T
```

The downloader reads the actual local byte count at resume time.
Its log prints `RESUME_BYTES` and each attempt's HTTP status, curl exit code,
received bytes, elapsed seconds and average bytes per second.
A new complete-file candidate must still match the pinned MD5 before publication.

## Confirmed retry submissions

The user pulled code commit `36a0ccc` and submitted the guarded jobs:

| Context | Job | Latest reported outcome |
| --- | ---: | --- |
| HCT116 | 3274076 | FAILED after 20:29:10; partial retained at 48.03% |
| HEK293T | 3274077 | FAILED after 20:29:11; partial retained at 26.94% |

These submissions subsequently failed as detailed in the latest checkpoint.
Check the current queue and these terminal records before another submission:

```bash
sacct -X -j 3274076,3274077 --format=JobID,State,ExitCode,Elapsed
tail -n 12 logs/v02_xatlas_h5ad_intake/step37b_3274076.out
tail -n 12 logs/v02_xatlas_h5ad_intake/step37b_3274077.out
ls -lh "$HOME/VC_reliability/raw/xatlas_v3/"
```

The resume offsets should reflect the existing local prefixes. Growth beyond
those offsets establishes new received bytes; acceptance still requires size
and MD5 verification. If requests again report curl exit 7 with no new bytes,
inspect that job's network errors rather than repeating the submission.

## Check the newly returned job IDs

```bash
squeue -u "$USER" -o "%.18i %.25j %.12T %.12M %.12l"
ls -lh "$HOME/VC_reliability/raw/xatlas_v3/"
```

For a failed retry, inspect its own
`logs/v02_xatlas_h5ad_intake/step37b_JOB_ID.out` and `.err`.
Connection refusal requires a network check; do not keep creating duplicate jobs.
A 100% progress display on a redirect is not acceptance of the large input.

Successful intake reports go to `qc/v02_xatlas_h5ad_intake/job_JOB_ID`.
Acceptance is described in [Step 37b](step_37b_guard_xatlas_download.md).
Neither partial file is an accepted external response matrix or performance result.

## Validation of this fix

Bash syntax checks and eight local fixture-based integration scenarios passed.
The curl mock also checks that the new operation deadline is zero.
A separate real curl test against a delayed loopback HTTP fixture reproduced
exit 28 with a finite deadline and succeeded with `--max-time 0`.
No external data was downloaded by these tests, and HPC network access was not
tested from this environment.
