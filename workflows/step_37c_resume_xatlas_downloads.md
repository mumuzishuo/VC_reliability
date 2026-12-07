# Step 37c · Resume the two partially downloaded X-Atlas inputs

## Latest confirmed checkpoint, 2026-12-07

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

## Updated retry policy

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
