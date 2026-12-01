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

## New protection

`18_guard_xatlas_download.sh` wraps the unchanged v01 downloader.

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
   remain in the byte-for-byte preserved v01 script.

The queue checks above explicitly cover the two existing v01 jobs. They do not
retrofit a lock into those jobs. Use only the guarded entry point for future
retries; older entry points do not participate in its directory lock.
Preserve both running v01 script files so their completion manifests still
identify the code that actually ran.

## Future retry, after this context's original job has ended

For now keep jobs 3252363 and 3254594. When a context needs a new retry,
check its old state and use this entry point:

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
