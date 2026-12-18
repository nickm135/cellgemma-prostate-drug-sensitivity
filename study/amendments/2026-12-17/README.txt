Amendments of 2026-12-17 (PROJECT.md sections 18 and 19)

What is here
  AMENDMENT.md        Section 18 as committed: the biology-first question, Stages 0 to 4, gates and decision rules.
  CLARIFICATION_1.md  Section 18.8, written after Stage 1b and before any Stage 2 value (closes a gap in gate G1b; removes analyses).
  AMENDMENT_2.md      Section 19 as committed: measured line-specificity analysis E1 to E4, specified before it was computed.
  SHA256SUMS*.txt     Checksums recorded in the private working repository at the time of each commit (see PROVENANCE.md). They also list
                      files that are not in this repository (inputs and the private PROJECT.md) and are kept verbatim as a record.
  SHA256SUMS_public.txt  Checksums of the files in this release (use these to verify this repository).
  PROVENANCE.md       Private-repository commit identifiers and timestamps for each amendment and result.

Order of events (private repository, local time, 2026-12-17): 05af346 (20:30) section 18 committed with checksums, nothing computed; bac6351 (20:33) 18.8
and Stage 1b and 1c outputs; 407260f (20:35) Stage 2; ae47cf5 (20:46) Stages 3 and 4; ab60a8d (20:47) section 19 committed before E1 to E4 were
computed; 162c84a (20:48) E1 to E4 results.

Running the scripts from a clean checkout (nothing below is stored in the repository; each input has a URL and SHA in data/provenance/*/MANIFEST.json)
  1. python scripts/fetch_gdsc.py, then python scripts/restore_gdsc.py          (GDSC2 workbook, CC BY-NC-ND; stays on your machine)
  2. python scripts/assemble_decoded_lfc.py, then python scripts/score.py       (writes results/scoring_check/, including per_drug_*.csv, which are GDSC-derived and git-ignored)
  3. Download h.all.v2026.2.Hs.symbols.gmt (48,694 bytes; SHA-256 56bba1300555fb6302844fc8cdca63406eb50fa1a2472ec86468747efb3fb89b) from
     https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.2.Hs/ into data/external/msigdb/. Its licence has not been verified here and it is not redistributed.
  4. Place geneinfo_beta.txt (LINCS 2020 beta) in data/provenance/lincs/lincs2020_beta/ and the GEO GSE92742 pert_info and sig_info tables and the GSE70138 sig_info table
     in the phase directories (all checked against the manifests).
  5. python scripts/amendment2_stage1b.py, amendment2_stage1c.py, amendment2_stage2.py, amendment2_stage3.py, amendment2_stage4.py
  6. python scripts/positive_control_fetch.py (range-reads LINCS 2020 beta; rebuilds results/positive_control/blocks/), then
     python scripts/amendment3_measured_line_specificity.py
  The outputs were regenerated this way in a clean copy of the public repository and matched the files in results/amendment_2026-12-17/ (numbers to 1e-9).

Not released (GDSC CC BY-NC-ND): results/amendment_2026-12-17/local_only/stage1c_annotations.csv (per-drug target and pathway table, written locally), and the
per-drug outcome-derived summary of the single hormone-related compound in stage3_by_pathway.json (replaced by a note). Stage 3 group-level counts are aggregates.
