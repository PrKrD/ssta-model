# V04-Q2a — Authenticated native ECCO acquisition | 27 December 2026

**Acquired and retained: 363/363.** The user authorized the complete
[Q1 inventory](v04q1_inventory.json) only, February 2008–January 2013
inclusive, including the closing 1 February 2013 boundary. Nothing here
estimates a tendency, reconstructs anomalies, changes production or
authorizes Q2b.

| Native V4r4 family | Verified objects | Logical bytes |
|---|---:|---:|
| Monthly temperature/salinity | 60 | 1,043,753,665 |
| Temperature/salinity snapshots | 61 | 1,057,832,881 |
| SSH snapshots including ETAN | 61 | 361,759,860 |
| Surface heat flux | 60 | 446,384,918 |
| 3D temperature flux | 60 | 3,857,979,941 |
| 3D volume flux | 60 | 1,837,077,623 |
| Geometry | 1 | 8,572,887 |
| **Total** | **363** | **8,613,361,775** |

## Execution and integrity

Nine originals reused (174,931,367 bytes). After two fail-closed redirect
checks (zero science body bytes, two empty staging files retained), the
specific NASA delivery distribution was allowed without forwarding login
credentials. The first new object, March 2008 3D temperature flux
G1996926407-POCLOUD, returned HTTP 200, 64,305,888 bytes, and passed
published SHA-512, NetCDF, variable, dimension, unit, grid and time checks
before any other science transfer. Midpoint 16 March 12:00 UTC, bounds
1 March–1 April 2008. No signed destinations or session state recorded.

Every new file was checked against its own Q1 length and published digest,
and its matching February pilot schema and non-time coordinates. Monthly
bounds and midpoints use real calendar months; snapshots must match the
named midnight. Checksum verification covers all file bytes; structural
checks do not assess scientific values. All nine reused SHA-256 identities
are pinned; geometry alone lacks a published SHA-512. The 3D volume family
remains UVELMASS, VVELMASS, WVELMASS, not oceFWflx. Original file names
under data/raw/ecco; no regridding, cropping, duplicate endpoints or retirement.

## Reproduction and restart

From repository root, use the project environment and existing private
Earthdata netrc configuration. Do not pass credentials on the command line.
The [entry point](../experiments/acquire_v04q2a.py) calls the
[sequential verifier](../src/ssta_model/data/ecco_acquisition.py).

```sh
PYTHONPATH=src .venv/bin/python experiments/acquire_v04q2a.py --verify-only
```

This checks local files and public catalogue revisions, never science
downloads. For an authorized interrupted acquisition omit the flag.
Use the same journal: a lock prevents concurrent runs. Existing files are
verified, never replaced. Fresh partials are flushed, checked and hard-linked
without clobbering into the raw directory on the same filesystem; only the
redundant staging link is removed. Interrupted attempts reserve their full
budget until accounted for. A restart rechecks whole files, not byte ranges.
Stop on discrepancies rather than changing the manifest. Transient errors
allow three attempts with backoff. TLS verification stays enabled, login
authorization is attached only at the Earthdata login host, cookies are in
memory and redirects are checked individually.

The [journal](../runs/scientific_analysis/v04q2a/journal.jsonl) is cumulative.
[Acquisition receipt](../runs/scientific_analysis/v04q2a/receipt-1129.json):
354 installations, 8,438,430,408 science bytes, 1,463,748 CMR bytes,
1,411.73 s cumulative acquisition runtime including stopped attempts;
8,630,726,656 incremental allocated bytes at receipt sampling, 210,961,596,416
bytes free. Counts are application response bodies, not TCP/TLS metering;
headers, redirects and protocol overhead are not measured. Disk figures
use allocated blocks, not uniquely reclaimable APFS space. The 10 GB
transfer and disk caps and 20 GB free floor were not approached closely
enough for these accounting differences to affect the decision.

## Final verification

The [complete machine-readable receipt](../runs/scientific_analysis/v04q2a/receipt-1519.json)
(SHA-256 `5a09fdb28e4a9eaf55bd9538cae49d8bff88c7d16171250491288e5221a929ed`)
matches all 363 acquisition object records exactly, including both hashes
per file. Directory names equal the inventory set. The first run checked
CMR revisions for new objects; the follow-up verification-only mode checked
all 363 concept IDs and revisions in batches, reread installed bytes and
repeated structural checks. No science retransfers: 354 HTTP 200 payloads.
The final utility adds this mode, journal pin validation, a 250 MB network
margin and receipt breakdown; the successful acquisition source is retained
under runs/scientific_analysis/v04q2a/executed alongside predecessor documents.

Cumulative totals through verification: 8,441,177,042 body bytes including
2,746,634 metadata bytes; 1,469.84 s active runtime; 8,630,304,768 allocated
bytes for new raw files alone, 8,631,033,856 incremental bytes in the
receipt's raw and top-level audit sample before writing that receipt,
210,960,654,336 bytes free. Preserve both receipts and the journal prefix
through event 1519 (SHA-256 `85a355a7d8d7295c6ad22bd0c0ec1db3bc671ec158ea75a769de31d49841a924`).
Q1's authentication condition is resolved for this package only.
