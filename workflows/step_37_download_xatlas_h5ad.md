# Step 37 · Download and verify the external H5AD counts

## Operational update — 2026-12-01

The running v01 jobs 3252363 (HCT116) and 3254594 (HEK293T) remain active.
An additional HCT116 job, 3258268, reached curl despite the advisory lock
and failed on S3 connection refusal, with zero downloaded bytes in each of
five attempts. Its failure was not a lock rejection.

Use [Step 37b](step_37b_guard_xatlas_download.md) for future retries after the
corresponding original job has ended. Its wrapper adds a queue check and a
per-file directory lock. The v01 scripts remain unchanged for the running
jobs. The original submission commands below are retained as history.

The external evaluation protocol was published at
`xatlas-external-protocol-v01`, commit
`318a5e2162151a7245bf9df983830dfb3f465553`.
This intake obtains the pinned count files for subsequent response construction.
It does not change the protocol, prediction H5 or evaluation axes.

The user reports an approximately 5 TB personal allocation. Their filesystem
check shows 53 TB free on shared GPFS. The empty `quota -s` result does not
verify the personal quota or remaining allocation. The download checks filesystem
space with 10 GiB headroom; quota exhaustion stops the transfer and retains
the partial file.

| Context | Figshare v3 file ID | Bytes | Published MD5 |
| --- | ---: | ---: | --- |
| HCT116 | 55021257 | 209354246272 | 223d9171f2826cff7d6c251dc44f6097 |
| HEK293T | 55074802 | 350164035901 | 800f112016036d393b4f23a64a0ec58c |

Use HCT116 first. The default data directory is
`$HOME/VC_reliability/raw/xatlas_v3`, outside the code repository.
Set `VC_XATLAS_RAW` before submission to use another directory.

## Submit HCT116 intake

```bash
cd "$HOME/VC_reliability_repo" &&
git pull --ff-only origin dev &&
mkdir -p logs/v01_xatlas_h5ad_intake &&
bash -n scripts/external_metadata/17_download_xatlas_h5ad.sh &&
bash -n slurm/step_37_download_xatlas_h5ad.slurm &&
sbatch slurm/step_37_download_xatlas_h5ad.slurm HCT116
```

This reserves one CPU and 2 GB with a 48-hour wall limit. It does not reserve
48 hours of actual transfer time or guarantee a completion time.
The download retries up to five times and resumes `.partial` on each attempt.
The v01 advisory lock was intended to prevent simultaneous writers; the incident
above shows that exclusion was not established on the HPC. The script checks the expected size
and published full-file MD5 before publishing the final filename, then computes
a local SHA256. The two hash checks each read the entire file.

## Monitor

Use the returned job ID in these commands.

```bash
sacct -X -j YOUR_JOB_ID --format=JobID,State,ExitCode,Elapsed
ls -lh "$HOME/VC_reliability/raw/xatlas_v3/"
tail -n 15 logs/v01_xatlas_h5ad_intake/step37_YOUR_JOB_ID.out
```

Curl writes its progress bar and network errors to the corresponding `.err`
file, so a nonempty stderr file is not by itself a failed job.
During transfer, the file ends in `.partial`. If a job fails or times out,
inspect its log and resubmit the same Slurm command to resume. Never run two
copies for the same context. A complete file that fails MD5 requires inspection;
the script preserves it rather than discarding or publishing it.

## Accept and archive the small reports

Successful output ends with `XATLAS_H5AD_INTAKE_COMPLETE JOB_ID`.
The run directory is `qc/v01_xatlas_h5ad_intake/job_JOB_ID`.
Its `source.tsv` records the pinned ID, size, verified MD5 and local path.
Its `raw_file.sha256` pins the complete downloaded H5AD.
The run's `SHA256SUMS` checks the small reports and code, without rescanning the
entire H5AD. Check `raw_file.sha256` separately when a full raw-data recheck is
required; that performs another full-file read.

Archive the small reports, code commit and manifests after success.
Keep the full H5AD, partial transfer and lock outside Git. Whole-file checksum
success verifies transport integrity; full-matrix count and denominator checks
are performed during response construction.

## HEK293T follow-up

After HCT116 intake and review, use the same job for the secondary context:

```bash
sbatch slurm/step_37_download_xatlas_h5ad.slurm HEK293T
```

The next stage builds the fixed 1,088-task by 6,637-gene observed responses,
matches controls by GEM and validates the consumed counts and denominators.
No external predictive performance is reported by this download job.
