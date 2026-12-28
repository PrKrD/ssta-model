# E00 · Documentation migration and acceptance

29 December 2026 · **Outcome B**. The scientific record is preserved;
some historical navigation and reproduction require the original layout.
E00 is the user's insertion between [A14](a14_scientific_synthesis.md)
and E01, not a revision of A14's Outcome B or its original recommendation.
No new model run, data recovery, software change to the model, parameter
decision or independent engineering review was undertaken.

## Authority and preservation

The old state and cumulative diary mixed instructions, experiment history,
method and publication evidence. Start instead with [state](../PROJECT_STATE.md)
for present decisions and sequence, [provenance](../PROVENANCE.md) for
methods and input lineage, and the [index](experiment_index.md) for report
selection. Reports own detailed evidence. [Governance](../AGENTS.md)
requires replacement of outdated status, topic maintenance, dated decisions
and explicit hash transitions, not append-only onboarding.

Clean local and remote main were both
`87c4aa254faad4f16b9754c21812103b6bbb75a5` (about 191 GiB available).
Local A14 completion SHA-256
`d7adbf17d59e3f0bbf879d1d798d105b1d89387d69173049c8ef786a58d745d0`;
integrity SHA-256
`4e066ab836466e7ec823b584dc9a3e7459db8c5155d9fdf13fa2ae6d9c5aa650`.
Checked publication, predecessor transitions, product sizes and hashes,
tracked sources and 22,075 inherited identities. The frozen local E00
declaration SHA-256 is
`b2f3d692cac014910bff73c3c60d51766fa62ea6a72b0e1dacf3d6db3bf64bae`.

Before replacement both originals matched the unchanged working files and
Git blobs byte for byte. [Manifest](archive/pre_e00/archive_manifest.json)
records sizes, hashes, blobs and time. [Original context](archive/pre_e00/README.md)
provides pinned links and offline reconstruction. No banner or link repair
was inserted. Keep the two original blobs even where they include obsolete
directions. The old [provenance path](model_data_and_process_provenance.md)
is a navigation page because reports link to it, including §§8.1 and 9.3.
It is neither the original file nor an authorized substitute for a checksum.

## Dependencies

Scanned 1,408 tracked paths (1,289 text candidates), including configurations,
source, scripts, tests, CI and documentation. Followed imported constants,
version records, path joins and redirects. After filtering general prose
and cookie data the tracked inventory contains these candidate lines:

| Class | Lines | Treatment |
|---|---:|---|
| A · current navigation | 4 | Updated instructions, architecture and layout; added README entry links. |
| B · operational | 16 | Four test modules exercise historical contracts. Keep fixtures and run them. No current numerical or application reader requires the old scientific text. |
| C · historical implementation | 30 | Preserve V04-F through K consumers, including captured final version maps. Reproduce in the matching historical checkout. |
| D · integrity | 35 | Preserve relocation/predecessor records, version helpers, V04-M preservation, A09–A14 seals and imported identities. |
| E · historical reference | 30 | Includes 16 lines in the two originals and 14 in reports or archive navigation. Keep their context. |
| F · external reference | 1 | Original A01 GitHub citation to state at ca3933a; checked original Git lines locally, not network reachability. |

Separately streamed 83,393 text/metadata files under runs and data, excluding
E00 and symlinks. The 3,862 candidate files include indirect version-helper
references (287 code, 3,443 structured records, 132 other historical files).
These are conservative search counts, not 3,862 runtime consumers. No
historical generated record was edited. This audit cannot enumerate private
bookmarks or promise external media availability.

[A13](../experiments/a13.py) defines LIVE; [A14](../experiments/a14.py)
imports it. Their seals refer to the two paths at their executed revisions.
The [version helper](../src/ssta_model/historical_document_versions.py)
also checks exact d306445 Git bytes, with distinct current hashes. Do not
run a historical sealer against the new layout to recreate an old receipt.
Use a detached historical checkout, the original inputs and exact predecessor
versions. No fallback or missing-file exemption was added. The E00 transition
binds old and new state, old provenance to archive and navigation page,
new root provenance, instructions, overview, architecture and layout.
The inherited check was repeated with only the exact existing live keys
advanced; new products are sealed separately.

## Information-loss review

The [machine crosswalk](archive/pre_e00/coverage.json) gives original
line ranges, section starts, topic routes, counts and finding dispositions.
The full local inventory splits paragraphs, table rows, headings and lists
into 2,705 groups (599 state, 2,106 diary), including formatting. It retains
source, positions, text, digest, routing, treatment, reasoning and evidence.
Topic tags overlap; a section's primary tags are search aids, not exclusive
claims. A second pass read both archives against Git and before-images,
independently indexed all 7,013 lines with positions for numbers, units,
signs, cases, links and qualifiers, then reconciled contiguous groups.
The 255 heading lines and opening material are covered. Exact preservation
protects fine detail; interpretation was reviewed separately as follows.

| Check | Before → after and semantic test |
|---|---|
| A · sections | Chronological chapters and amendments → exact originals plus range-to-report map, topical reference and current roadmap. Earlier future labels convey no authority. |
| B · parameters | State §§2–4 and diary §§3–7 → geometry, feedback and numerics. Keep two radii, full precision historical γ versus future 16, κ, ρ, cₚ, units and explicit sensitivity overrides. |
| C · data | Source tables and O/V reports → atmosphere, circulation, observations and ECCO. Check 574 versus 564 months, maximum before remap, strict velocity versus renormalized H corners, conversion before volume weighting. |
| D · physics | Notes and Tasks 2A/B → purpose and exchange. Positive downward heat is not positive upward water. Outgoing heat remains even when its concentration effect cancels. |
| E · algorithms | S/N/V controls and A02/A04 → numerics and clocks. Verify split times, boundary interpolation, cap projection, signed work versus heat, physical versus numerical loss. |
| F · rejection | Blends, failed V02, seasonal maps, radiation, memory, J1 and regularization screens → individual index rows. Executed tests are not adopted proposals. |
| G · limits | M, Q and T tables → inference. Check 0.042920/0.181189 against 23.69% variance and 48.67% SD, 80.46% regional versus 5.42% departure retention and two slow bins. No causal fraction follows. |
| H · corrections | V04-H2/I/J pending versus completed entries, O01 → O01-T, A01 → A01b, A02 → A02b → A02c and Q3 → A10 remain traceable. B0 coastal reach is not a general equivalence proof. |
| I · claims | Matched support, weather transform and M/Q/T values checked against [specification](a14_model_specification.md), synthesis and linked reports. Preserve donor coverage, fallback sink, shared products and endpoint qualifications. |
| J · reproduction | M01–M04 → evidence section. Separate tracked, retained local, retired, externally transferred and commit-specific material. No restored-data claim. |
| K · findings | All twenty IDs, questions and dispositions compared with [A13](a13_audit_register_closure.md): two corrected, six answered, seven limitations, three partial and two deferred engineering. Preserve the full ledger's qualifications. |
| L · authority | [Future design](a14_future_research_design.md) → conditional roadmap. Four independent 250-year members are planning guidance only. E02–E06 depend on E01. |

The index links all 85 genealogy reports plus 12 early investigations,
four regional tracer cases, A14 and 13 preservation/navigation entries
including E00. Cross-checked top-level reports and archived investigations;
companion A14 documents are parts of one synthesis, not experiments.
Detailed logs, superseded plans and original table notes remain in original
context rather than repeated in live prose. No material omission identified.
Neither text coverage nor this review is an independent validation of the
underlying science.

## Reading burden and verification

Whitespace words, physical lines and UTF-8 bytes. Context estimates use
bytes/4 rounded to whole tokens, not a tokenizer measurement.

| Document | Bytes | Lines | Words | Estimated tokens |
|---|---:|---:|---:|---:|
| Original state | 127,030 | 1,647 | 14,412 | 31,758 |
| Original diary | 451,743 | 5,366 | 54,668 | 112,936 |
| Original pair or exact snapshots | 578,773 | 7,013 | 69,080 | 144,693 |
| Current state | 11,724 | 183 | 1,502 | 2,931 |
| Current provenance | 43,566 | 706 | 5,822 | 10,892 |
| Current pair | 55,290 | 889 | 7,324 | 13,823 |
| Index | 27,989 | 193 | 3,721 | 6,997 |
| Current pair plus index | 83,279 | 1,082 | 11,045 | 20,820 |
| Compatibility page | 711 | 12 | 40 | 178 |

The pair is 90.4% smaller by bytes. Instructions plus mandatory initial
reading fell from 582,274 to 15,503 bytes (about 145,569 to 3,876 tokens,
97.3% less **before** task-specific topics). Reports, archives and index
are not compulsory front-to-back reading. A new reader can locate the
research question, matched cases, interpretation limits, evidence and
next decision in state before selecting a process.

Run [the validator](../experiments/e00.py) from a full-history checkout
and [focused tests](../tests/test_e00.py). Check local paths and simple
heading anchors, including the two original Git objects behind the pinned
URLs; exclude relocated archive bodies. Check new README and architecture
links separately. Missing or changed originals and nonexistent anchors
must fail. The focused suite passed 124 tests across E00, A13/A14,
retirement, reference integrity and historical forcing, budget, shear
and transport contracts. Ruff lint and format checks passed. Verified
322 link occurrences (317 in the validator including two commit-pinned
targets, four added README links and one changed architecture link).
The staged whitespace check is clean outside the exact archives. Six
pre-existing trailing-space lines in the diary are preserved, not repaired.
The local runs/e00 records hold the inventory, line checks,
exact transitions, test logs, integrity manifest and publication receipt.
They are not part of a clone.

**Next: E01 independent repository architecture and engineering audit**,
including comparison of this documentation to the actual implementation.
Not started.
