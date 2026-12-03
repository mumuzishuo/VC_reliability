# Step 37c · Resume the two partially downloaded X-Atlas inputs

## Confirmed state from the user, 2026-12-04

No running or queued jobs were listed. Original HCT116 job 3252363 and
HEK293T job 3254594 both failed with exit code 1:0 after 36:01:14.
The partial files remain at the default data directory:

| Context | Downloaded | Total | Progress |
| --- | ---: | ---: | ---: |
| HCT116 | 65.30 GiB | 194.98 GiB | 33.5% |
| HEK293T | 59.46 GiB | 326.12 GiB | 18.2% |

The client imposed a 36-hour curl deadline, shorter than the 48-hour Slurm
limit. The identical run durations are consistent with that limit and retries;
the original error logs are still needed to confirm the entire failure sequence.
The fix removes the curl operation deadline. It keeps the connect timeout,
low-speed protection, five retries, file size checks, full-file MD5,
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
