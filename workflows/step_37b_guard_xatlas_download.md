# Step 37b · Guard future X-Atlas download retries

## User-reported checkpoint, 2026-12-01

The complete queue contained two running jobs and no pending jobs:
HCT116 `3252363` (24:19:01 elapsed) and HEK293T `3254594` (15:43:07).
The rounded local sizes were 43 GiB and 26 GiB respectively.
These are partial transfers, not accepted complete files.

The additional HCT116 job `3258268` failed after 1:15.
Its log records five requests, each with `HTTP=302` and
`BYTES_THIS_ATTEMPT=0`. Curl reported connection refusal at the S3 host.
The progress bar's 100% entries did not establish a completed H5AD.
No successfully received H5AD bytes were reported by this job.

The v01 advisory lock did not exclude that additional job. Its site-specific
cause is unresolved. Do not claim that its failure was a lock rejection.
Retain the original running jobs and their partial files.

## Resumption checkpoint — 2026-12-04

The user supplied an empty live queue and these terminal states:

| Context | Original job | State | Elapsed | Slurm-reported end | Local partial file |
| --- | ---: | --- | --- | --- | --- |
| HCT116 | 3252363 | FAILED, 1:0 | 36:01:14 | 2026-12-02T04:14:58 | 65.30 / 194.98 GiB, 33.5% |
| HEK293T | 3254594 | FAILED, 1:0 | 36:01:14 | 2026-12-02T12:50:52 | 59.46 / 326.12 GiB, 18.2% |

These states are failures before the Slurm 48-hour wall limit. The original
client had `--max-time 129600`, a 36-hour deadline for each curl operation.
The user subsequently supplied both error logs: each first transfer reached
the 36-hour limit with curl exit 28, then four retries failed with curl exit 7
and S3 connection refusal. The received prefixes were 70,118,998,145 bytes for
HCT116 and 63,843,498,375 bytes for HEK293T.
The guarded retry submissions are 3274076 and 3274077; see Step 37c.
The earlier extra job 3258268 had separately confirmed S3 connection refusal.

After confirmation that the original jobs had ended, the shared downloader
was changed to `--max-time 0`. This removes the per-operation deadline while
retaining Slurm's 48-hour job limit, the connection timeout and low-speed
stall protection. This change does not fix a refused network connection.
The client now logs the resume offset, curl exit code, bytes received,
transfer duration and average speed at the end of each attempt.

Continue with [Step 37c](step_37c_resume_xatlas_downloads.md).
The existing partial files are retained. Published full-file MD5 remains
required before accepting either input.

## New protection

`18_guard_xatlas_download.sh` wraps the shared downloader; the original running
code was preserved at the December 1 checkpoint. The December 4 timeout change
was made after the original jobs had ended.

1. It reads the current user's complete Slurm queue. It refuses a new HCT116
   retry while original job 3252363 is active, or an HEK293T retry while
   original job 3254594 is active. Queue-query failure also stops submission
   from reaching the downloader.
2. It creates a per-file `.h5ad.writer-lock` directory before running the
   downloader. A second new wrapper for that file cannot create the same
   directory. Different cell lines use different directories.
3. The owner file records job ID, host, process and UTC start time.
   The directory is released on ordinary exit. A stale directory is retained
   after an unclean termination; inspect its owner and confirm the writer
   has ended before removing it. There is no automatic lock-age expiry.
4. The original size/MD5 verification, SHA256 receipt and resume behavior
   remain in the shared downloader. The transfer deadline was updated only
   after the original jobs had ended, as recorded above.

The queue checks above explicitly cover the two existing v01 jobs. They do not
retrofit a lock into those jobs. Use only the guarded entry point for future
retries; older entry points do not participate in its directory lock.
Do not edit a downloader used by an active job. Record the retry's code commit
and source hashes in its new run directory.

## Future retry, after this context's original job has ended

At the December 1 checkpoint the original jobs were kept running. The December 4
checkpoint confirms both have ended. For a new retry, check the current queue
and use this guarded entry point:

```bash
cd "$HOME/VC_reliability_repo" &&
git pull --ff-only origin dev &&
mkdir -p logs/v02_xatlas_h5ad_intake &&
bash -n scripts/external_metadata/18_guard_xatlas_download.sh &&
bash -n slurm/step_37b_guard_xatlas_download.slurm &&
sbatch slurm/step_37b_guard_xatlas_download.slurm HCT116
```

Substitute `HEK293T` for the other context when its retry is needed.
The pinned IDs, sizes, hashes and default data directory are unchanged.
If the original job is still active, the guard exits with code 75 without
starting curl or changing the partial file.

New run reports go to `qc/v02_xatlas_h5ad_intake/job_JOB_ID` and logs to
`logs/v02_xatlas_h5ad_intake/step37b_JOB_ID.{out,err}`.
Success ends with `XATLAS_GUARDED_INTAKE_COMPLETE JOB_ID`.

## Validation performed

Bash syntax checks passed for the original downloader, new guard and new Slurm
job. Eight local integration scenarios passed using small known fixtures:
legacy jobs active in either context; queue failure; competing same-file writers
with another context allowed in parallel; resume plus existing-file recheck;
five failed network requests preserving the prefix; full-size MD5 mismatch;
and an unclean/stale owner directory.

The test substituted a no-op for `flock`, so duplicate-writer exclusion depended
on the new directory guard. No external data transfer occurred in these tests.
Cross-node behavior on the actual HPC filesystem remains to be observed.
The network routing cause of the S3 refusal is not diagnosed by these tests.
