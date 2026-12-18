# Provenance of the 2026-12-17 amendments

The study was run in a private working repository with full history; this public repository has a single history. The private commits that fix the order of events are:

| Commit | Local time | Content |
|---|---|---|
| 05af346 | 2026-12-17 20:30:30 -05:00 | Section 18 (Stages 0 to 4 specified) with checksums; no new result computed |
| cbf1c1d | 20:30:45 | Line endings of amendment records made byte-exact; note on the PROJECT.md hash |
| bac6351 | 20:33:53 | Section 18.8 clarification; Stage 1b and 1c scripts and outputs |
| 407260f | 20:35:03 | Stage 2 (gene-level, descriptive) |
| ae47cf5 | 20:46:31 | Stage 3 (exploratory) and Stage 4 (scope only) |
| ab60a8d | 20:47:31 | Section 19 (E1 to E4) specified; not yet computed |
| 162c84a | 20:48:49 | E1 to E4 results |

SHA-256 of the private PROJECT.md as committed in 05af346: the working copy had CRLF line endings (hash in SHA256SUMS.txt); the same file with LF endings as stored in the
repository blob has SHA-256 5e0b83a1b48564db574ba9a0ce83ac5caef35831ffa49898c04da48cd505cdfc. PROJECT.md in this public repository differs from the private one by the redactions
listed in RELEASE_NOTES.md, so its hash differs; sections 18 and 19 are appended verbatim.

The private history is not part of this repository. Anyone who wants to check the ordering claim needs that history; it is to be archived with the Zenodo record (see the manuscript).
