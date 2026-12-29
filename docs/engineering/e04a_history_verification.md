# E04a · Accepted-history verification · 29 December 2026

**Outcome B.** Adopt incremental v3 for new portable and bounded E03d runs.
The owner explicitly superseded identical detection timing for inactive
history in a trusted, local, single-user environment. This is not equivalent
to continuous historical surveillance. The primary projected product-rehash
obstacle is removed; repeated identity and input work remains. No extension
of the scientific launch envelope.

## Reference and scope

Frozen [E03d](e03d_representative_scale_qualification.md) main
`9e4555fd821c6af76914e6b43191496319969d26`, push 52488057622, completion
SHA-256 `ef0812363a4f0c076e811f0a6ce98d60939970b4a4978be85a7f21751d5979e2`.
Checked remote, seals, 3,342 retained entries, exact live transitions and
both source inventories. Before edits, preserved executable source/test
snapshot (710 paths), lifecycle, resource limits, comparisons and gates
under runs/e04a. The amendment there separates the earlier metadata-only
v2 trial from the adopted design. [Results](e04a_results.json) include
individual samples, counts, projections and paired fault observations.

## Contract, format and alternatives

For a cooperative local writer on the existing POSIX filesystem, admission
authenticates the source inventory, configuration, prepared data, plan,
backend and implementation. Unchanged guards recheck effective cases,
initial bytes, source, inputs and implementation. No process-spanning
cache. Before state or control use, require a safe path and SHA-256 equal
to the committed receipt (or verified initial), not a newly learned digest.
Recheck brackets around computation, audit and refinement. The old loop
could initially read an already altered endpoint and catch it only during
prefix verification; the new pin rejects it before use.

[Journal](../../src/ssta_model/accepted_history.py) and
[writer](../../src/ssta_model/headless.py): full prefix on entry; remember
count, predecessor SHA and committed state path→digest map only after a
head. Check the immediate predecessor marker and head, next position,
independently derived monthly membership, sizes, complete product,
dependency and verification hashes and actual passed audit. Flush files
and directories, publish a durable prepared record, hard-link marker,
check admission and manifest before atomic no-clobber head, sync, unlink
draft. A marker alone is not a commit. Prepared work must match and be
re-audited; archive incomplete unaccepted output with accounting. A
surviving identical draft hard link after a committed head is harmless.
No accepted month is recomputed. Exclusive flock remains mandatory.

V3 JSON uses Python JSON defaults with sorted keys, indent 2, ASCII
escaping, no nonfinite values, UTF-8 and one trailing LF. One inputs.json
has journal_version 3, experiment, member, execution (request including
entire order, inputs, source and native identity), code, cases and, for
real runs, qualification (bounds, executed order, verification, sampling,
controls and sites). Receipt fields: version 3, identity containing only
manifest_sha256 (lowercase hex SHA-256 of exact canonical bytes), key,
previous_global_receipt_sha256 (null first), accepted_at_UTC (aware ISO),
audit, files, dependencies, verification_files (three root-relative path
to hex digest maps), sizes (union to integer bytes). Head: version 3,
zero-based position, key, receipt_sha256 over marker bytes. No rewriting
v2, automatic migration or cross-identity resume. The original L route
keeps its own v2 contract.

At entry, completion and [read-only inspection](command_catalogue.md#full-verification-before-reuse-outside-the-writer)
verify all committed bytes, order, heads, independent membership and
manifest. Entry also handles drafts and partial prefixes; inspection
requires completeness. Completed re-entry performs two full passes.
Inspection takes a shared lock; it is independent of writer memory and
current-source admission, not an independent physics rerun. Use a retained
manifest pin and original seals for attribution. Recheck before external
consumption; no guarantee after returning or during noncooperating races.
Missing or different on-disk manifest blocks restart/commit/completion;
an in-loop change may now allow work until pre-head, not a new head.
Older unrelated receipts, heads and products can remain damaged until
a full pass, even across later commits. Thus interim heads are not a
release. Never consume a failed history or repair it by resealing.
A hash chain authenticates commitments, not current unseen file bytes.
Neither version detects transient restored changes, coordinated rewriting
with new trust anchors, or proves against wholesale rollback without
external evidence. Size/mtime alone cannot detect equal-size substitution.

| Option | Cost, guarantees and decision |
|---|---|
| A · frozen v2 | Revisit each prefix before accepting; early detection at that observation, not continuous. Quadratic content; growing schedules can make metadata traversal cubic. |
| B · within-event | Adopt one no-follow metadata observation for type/size per path check. Intermediate split v2 runs exact; no asymptotic fix. Deduplicating byte reads saves at most the measured within-pass duplicate bytes but changes observation windows; keep separate dependency checks. |
| C · compact alone | One manifest plus bounded receipts, linear storage; still quadratic content with prefix replay. Explicit version avoids ambiguous reads. |
| D · incremental alone | Linear transaction visits, but embedded schedules still cost quadratic storage and inactive damage could escape entirely without E. Reject alone. |
| C+D+E · adopted | Same local lock, sync, recovery and scientific gates. In-memory commitments rebuilt on restart. Linear content with fixed fan-out; delayed inactive detection bounded by full passes. |
| F · sealed segments | Fixed segment length bounds local replay, not unseen changes outside a segment. Still need full boundary checks; extra index, crash joins and format transitions without a measured benefit. |
| G · snapshots or filesystem integrity | Could move verification to storage under stronger trust and portability requirements; not established here. No persistent service, metadata cache, special filesystem or database. |

## Failure and recovery comparison

The [paired matrix](e04a_results.json) records expected and observed
boundary, subsequent computed months, new heads, completion and preservation
of untouched prior bytes for every injection. Prefix four, zero-based
positions. Disposable synthetic histories except four proof/product flips
on isolated scientific copies. Same-size flips restored original mtime.
No fault targeted retained originals.

| Injection | Frozen v2 | Default v3 |
|---|---|---|
| Member, cases, execution, order, backend, gamma | manifest, 0/0 | same |
| Early/recent state, primary tendency, audit, monitor, post-completion corruption, missing/empty/extra/truncated files, symlink | restart, 0/0 | same |
| Gap, wrong head, receipt bytes, rebound predecessor/key/identity/traversal | restart, 0/0 | same |
| Active previous or control changed just before compute | bracket, 0/0 | same |
| Inactive tendency at 4 | before acceptance, 1/0 | final, 4/4 |
| South B0 state at 4 needed at 7 | before acceptance, 1/0 | before reuse, 3/3 |
| Inactive monitor at 7 after successful check | before acceptance, 1/0 | final, 1/1 |
| Refined tendency/audit, comparison, physical proof after prior pass | full inspection, 0/0 | same |
| Concurrent writer | lock, 0/0 | same |
| Crash after draft or durable marker before head | recover, 3/4 | same |
| Incomplete candidate | recover, 4/4 | same |

Numbers are further computations/commits. Only recovery cases finished.
No prior undamaged product was lost. A final rejection can leave eight
heads; completeness by count is not verification.

## Bounded measurements

Apple M1, 16 GiB, single-thread BLAS/OMP/Accelerate/NumExpr settings.
Fresh build and read processes; no cache eviction. First restart is
process-cold, not disk-cold; re-entry second pass and inspection are
warm. Three matched trials alternating order, medians ± unscaled MAD.
These are journal mechanics, not scientific acceptance. With each frozen
module use the same explicit order, product map, audit stub and independent
membership function. Precreate and hash sparse payloads before timing;
include lock, empty-prefix check, validation, durable publication and final
pass, not input admission, integration or product creation. Count actual
validation calls against the formula. V2 invokes prefix before each
accept; v3 checks manifest pre-head. Read process checks stored identity
then times three full passes separately. Warm JSON timings are additional
single-batch parses and dumps. Physical SSD traffic unavailable; sparse
files and OS cache make logical bytes especially different from I/O.

For small cases, four alternating control/B0 north then south per month,
64-byte state and tendency, prior state or initial, B0 current and prior
control when available, two extra verification files at offsets 1 and 3
mod 48. Include full synthetic order, not the real source inventory.
Sized case uses exact eight E03d NumPy receipt group names and lengths,
including refinement and large February dependencies (198.75 MB unique),
not scientific bytes. Local bench.py, build/read JSON and prefix/accept
samples in runs/e04a retain the fixture and procedure.

| Transactions | v2 visits → v3 | v2 wall s | v3 wall s |
|---|---:|---:|---:|
| 8 | 44 → 16 | 0.240 ± 0.009 | 0.154 ± 0.036 |
| 24 | 324 → 48 | 0.941 ± 0.130 | 0.506 ± 0.219 |
| 48 | 1224 → 96 | 3.100 ± 0.210 | 0.587 ± 0.020 |
| 96 | 4752 → 192 | 8.723 ± 0.292 | 1.408 ± 0.017 |
| 240 | 29160 → 480 | 47.327 ± 0.486 | 3.521 ± 0.140 |
| 8 sized | 44 → 16 | 1.616 ± 0.024 | 0.718 ± 0.080 |

At 240: 13.4× cumulative improvement, CPU 32.47 → 2.12 s,
median peak 30.5 → 21.4 MB, receipt storage 1.904 → 0.268 MB.
Acceptance alone excluding prefix averaged 11.4 → 12.4 ms per
transaction (median trial); restart 345 → 313 ms, final 345 → 411 ms.
The benefit is avoiding revisits, not faster individual commits or full
passes. Content opens 118,902 → 1,956; marker reads 462.58 → 1.07 MB
(including both hash and parse), plus 1.57 MB v3 manifest hashing.
Sized validation reads 1,510.58 → 512.03 MB; v3 includes 57.27 MB repeated
within final verification. Sized restart 251 → 273 ms. See machine
samples for scatter, per-group bytes, heads, duplicate reads and RAM.

## Real equivalence

The exact staged tree `deafb3bdafefdcc8b55f8180fd0e102800f9bd07`
on the frozen parent preceded documentation. Each backend ran fresh
uninterrupted and stopped after four heads, resumed in a fresh process
and re-entered complete. Both also ran the earlier split metadata-only
candidate. Same authenticated requests, inputs and native build; no
fallback. Both full grids, January bracket, 1 February through 1 April
2008 exclusive, original sites and active masks. Fixed winter H,
potential-temperature anomaly, γ 16.072239642825945 W m⁻² K⁻¹,
κ 1000 m² s⁻¹, ρ 1025 kg m⁻³, cp 3990 J kg⁻¹ K⁻¹. Unchanged matched
thermal controls, B0 transport, half-day primary and February quarter-day
B0 using the same primary endpoints. No changes to operators, arithmetic,
solver, donor, calendar, monitoring, sampling, conservation, cancellation
criteria or [E1–E11](e02b_equivalence.json).

Against both sealed uninterrupted and February-split E03d runs per backend:
ten monthly folders, 46,108,016 decoded values per comparison, exact masks,
finite float64 bits including signed zero, increments, coordinates, units,
deterministic diagnostics, budgets, comparison rows, physical proofs and
receipt membership. Exclude durations, separately bound code identity and
cold matrix reuse flags only across different restart patterns. Unchanged
independent numerical and physical gates passed. Exact joins to
[E03d cross-backend evidence](e03d_results.json) preserve its 700 common
probes and maximum saved difference 1.78 × 10⁻¹⁵ K, not bitwise agreement
between backends or new probe runs.

Uninterrupted NumPy/native wall 228.62/169.19 s, CPU 223.08/162.64 s,
peak 1.21/1.35 GB, output 198.92/198.93 MB, eight receipts 58,178/58,194
bytes plus one 116,170/118,916-byte manifest. Split wall 248.39+91.25 /
138.77+66.44 s; completed re-entry 6.95/8.45 s. Single qualification
observations, not matched solver speedups; split runs overlapped some
fault testing. Earlier receipts were about 129–133 kB **each**.

## Scaling and limits

One startup and one final walk of three journal trees vs n+2 walks;
pre-accept prefixes sum to n(n−1)/2. Including candidate and final,
v2 validates n(n+3)/2 vs v3 2n. With bounded fan-out and product bytes P
per transaction this changes O(n²P) to O(nP). State pins use O(n) memory.
For identity length S, v2 serializes O(nS), repeatedly parses/hashes
O(n²S), potentially cubic for growing orders. V3 stores O(S+n);
one digest check per head and two per boundary still read (n+4)S,
quadratic **bytes** if S grows linearly. Repeated in-memory schedule
encoding also remains. The ordinary loop still calls three admission
guards per transaction plus boundary guards and additional refinement
checks. At 250 years that's 36,000 loop calls, each covering source,
prepared inputs and both hemispheres; not included in journal traffic.
E03d's separate interrupted profile counted 224 input hashes (7.22 GB)
and 111 MB source hashing; not an uninterrupted rate.

Native ordinary March endpoints, four transactions/month, same E03d
integration and output arithmetic, independent members, no assumed
future refinement frequency. GB decimal. Scale the E03d group means by
visit counts; v3 uses measured March receipt mean and grows order by
24.5 B/entry from the 240-entry manifest. Compare **one receipt length
per validation**, not every open; separate v3 manifest reads at right.
Actual marker bytes in the fixture count hash and parse separately.
No physical traffic or total runtime forecast.

| Years | Integration / writer h | Products GB | Validations | v2 GB incl receipts | v3 product + dependency + receipt GB | v3 manifest reads GB |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 0.152 / 0.00566 | 0.197 | 1224 → 96 | 6.321 | 0.3937 + 0.08957 + 0.000618 | 0.00594 |
| 10 | 1.52 / 0.0566 | 1.97 | 115920 → 960 | 599.9 | 3.937 + 0.8957 + 0.00618 | 0.0604 |
| 50 | 7.60 / 0.283 | 9.84 | 2883600 → 4800 | 1.506e+4 | 19.69 + 4.479 + 0.0309 | 0.413 |
| 100 | 15.2 / 0.566 | 19.7 | 11527200 → 9600 | 6.087e+4 | 39.37 + 8.957 + 0.0618 | 1.11 |
| 250 | 38.0 / 1.41 | 49.2 | 72018000 → 24000 | 3.930e+5 | 98.43 + 22.39 + 0.154 | 4.89 |
| 4x250 | 152 / 5.66 | 197 | 288072000 → 96000 | 1.572e+6 | 393.7 + 89.57 + 0.618 | 19.5 |

At 250 years, v2 ~295.4 TB product, 67.2 TB dependency and 30.5 TB
receipt traversal; storage 5.08 GB receipts → 77.2 MB plus ~407 kB shared.
Content amplification vs unique products falls from ~7,367× to 2.455×.
One full check (already included for final) adds 60.41 GB content at
completion length; restart at fraction f adds approximately f times that.
Four separate members: ~1.57 PB → ~503.46 GB including v3 manifest checks.
NumPy integration/writer ~70/1.63 h per member, ~280/6.50 h for four;
both backends and every horizon in JSON. These are components, not totals:
exclude initial file recording, extra bracket reads, metadata syscalls,
sync stalls, proof work, startup, input guards and later inspections.
Long or repeated restarts can still be expensive. No long run performed.

## Reproduction, ownership and rollback

Use the [catalogue](command_catalogue.md) on the exact checkout, fresh
roots, trusted pins and unchanged thread limits. Run
`python -m pytest -ra tests/test_e04a.py tests/test_e03b.py tests/test_e03d.py tests/test_accepted_history.py`.
Local runs/e04a retains freeze, trial, comparison, matrix, scaling,
publication and seal scripts. Do not rerun into evidence roots. For
rollback use the frozen revision in a separate checkout with fresh roots;
retain v3 evidence and use the matching verifier. Never weaken a failed
check, translate history or resume across identities.

Local full suite: 1,350 passed, same 12 retained-input skips and Starlette
deprecation as E03d. Targeted set: 648 passed serially. The first targeted
run overlapped the full suite and hit Git index lock contention in the
native pin test; retained its log, no lock removal or test relaxation.
The four standalone tests passed with a NumPy size warning during extension
import; no decoded differences in the independent clean real environment.
Both formats rejected a missing manifest, wrong external pin and stray
product, and admitted the verified post-head draft hard link. Ruff lint
and format passed; frontend build and 77 tests passed. The unchanged lock
still reports one high and one critical npm advisory as in E03d.
Post-push evidence belongs in the local completion receipt.

[Register](engineering_findings.json): 17 verified, ENG-008 partial
(repeated source/input and schedule work), five open including ENG-014
(E04c). No new infrastructure or unresolved timing decision under this
trust model. Broader trust or launch scope requires reassessment. Keep
the [roadmap](../../PROJECT_STATE.md#roadmap) and E06 holdbacks intact.

**Immediate recommendation: E04b — execution identity, source and input
verification.** Not started.
