# Step 37d · Diagnose the X-Atlas download route before another full transfer

## Reported failure, 2026-12-13

The user supplied the final retry logs for HCT116 job 3324136 and HEK293T job
3324137. Both exhausted their 12 attempts and retained partial files. The shown
HTTP 206 requests averaged about 5.7–11.6 kB/s before curl exit 28. The final
HCT116 request returned HTTP 403 with curl exit 22; the final HEK293T request
again hit the 32 KiB/s, 300-second low-speed protection.

The retry and low-speed changes have not restored useful throughput in these
observations. A 403 alone does not establish why access was denied. Signed-URL
expiry is one possibility, alongside service or network-path restrictions.
The error response and redirect/cache trace are needed to distinguish them.

## Bounded diagnostic

This step compares three entry routes to each pinned Figshare v3 file:

1. The current official API download URL.
2. The same unsigned API entry with a unique query parameter and no-cache header.
3. The official `ndownloader.figshare.com` entry with a unique query parameter
   and no-cache header.

The unique parameter is added only to the unsigned entry, never to a returned
S3 signed URL. All routes still request the original file IDs, 55021257 and
55074802. Each requests one MiB beginning at the current local resume offset,
or the last MiB if the local file is complete. The response Content-Range must
match the requested offset and the pinned total size to count as a valid sample.

A separate control requests the already catalogued 881,915-byte Hugging Face
gene dictionary and checks its pinned SHA256. This measures a small-file control
route; it does not establish that large Parquet downloads will be fast or that
their counts are equivalent to the frozen H5AD inputs.

Seven requests ask for about 6.84 MiB in total. Each has a 45-second timeout and
no automatic retries. Body capture is bounded to the requested count plus one
byte, and the process is killed if the response exceeds that bound. A 10-minute
Slurm job bounds the whole diagnostic; HTTP/TLS/header overhead is additional.

The program reads only local file sizes. Probe bodies and raw redirect metadata
use private temporary files or pipes; the existing H5ADs, partial transfers and
writer locks are not opened for writing. The report records HTTP/curl status,
throughput, response range, final hostname, cache headers, redirect fingerprints,
and XML error Code/Message when available. Full signed redirect URLs are excluded.
The current hostname and accounting records for the previous two jobs help
compare compute nodes.

## Submit one diagnostic job

```bash
cd "$HOME/VC_reliability_repo" &&
git pull --ff-only origin dev &&
mkdir -p logs/v01_xatlas_download_route_probe &&
sbatch slurm/step_37d_xatlas_download_route_probe.slurm
```

Logs: `logs/v01_xatlas_download_route_probe/step37d_JOB_ID.{out,err}`.
Report: `qc/v01_xatlas_download_route_probe/job_JOB_ID/summary.json`.
A completed diagnostic ends with `XATLAS_DOWNLOAD_ROUTE_PROBE_COMPLETE JOB_ID`.
That marker describes completion of the diagnostic, not acceptance of an input.

After completion, inspect the `.out` log, which prints one compact result for
each probe. The detailed JSON also retains the sanitized per-hop trace.

## Interpret the evidence

- A signature/expiry error in the XML response supports refreshing the public
  entry request. A plain 403 without such a response remains unclassified.
- Different outcomes for ordinary and fresh entry requests warrant checking
  redirect caching before changing the full downloader.
- Persistent low throughput across the Figshare routes warrants checking the
  compute-node and network route with HPC support. A fast small-file control
  alone does not prove a large-file alternative will be fast.
- A successful small range does not guarantee sustained full-file throughput.

The evaluation protocol, model, task/gene panels, normalization and pinned
Figshare file identities are unchanged. An alternative count distribution
requires a separate version and equivalence check before use in evaluation.

Official references:

- [Figshare API download guide](https://info.figshare.com/user-guide/how-to-use-the-figshare-api/)
- [AWS presigned-URL expiration behavior](https://docs.aws.amazon.com/AmazonS3/latest/userguide/using-presigned-url.html)
- [AWS 403 troubleshooting](https://docs.aws.amazon.com/AmazonS3/latest/userguide/troubleshoot-403-errors.html)
- [Official X-Atlas/Orion dataset card](https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Orion)

## Validation

Bash syntax and six fixture-based tests passed: exact range acceptance,
oversized-response termination, timeout/short response, XML 403 extraction,
incorrect-range rejection, and a small whole-file control checksum. Tests also
verify that partial bytes are preserved and signed redirect values are omitted
from reported results. They do not test connectivity from the HPC.

```bash
python3 -m unittest discover -s tests -p 'test_xatlas_route_probe.py' -v
```
