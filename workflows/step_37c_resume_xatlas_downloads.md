# Step 37c · Resume the two partially downloaded X-Atlas inputs

## Confirmed state from the user, 2026-12-04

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

| Context | New job | Status established by supplied output |
| --- | ---: | --- |
| HCT116 | 3274076 | Submitted; transfer progress not yet checked |
| HEK293T | 3274077 | Submitted; transfer progress not yet checked |

Submission alone does not establish a running transfer. Check these jobs before
another submission:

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
