# ggNetView compatibility preserving bug fixes

Approved direction, 2026-11-16: correct genuine errors by default while preserving how existing customers call the package. Do not preserve incorrect numerical results as defaults. Do not track REPORT.txt.

## Compatibility contract

Keep existing exported function names, existing argument names/order/defaults, legacy aliases, and return keys/classes. Preserve established plot defaults and all unaffected numerical outputs. An intentional numerical change must correspond to a reproduced defect and be covered by a reference-value regression test. Fix previously failing supported inputs without broadening validation so aggressively that working callers break. Do not change dependency requirements, package version, layout algorithms, or user data in this repair batch.

## Implementation boundaries

Use the audit reproducible cases as evidence, not an instruction to refactor broadly. Repair input alignment and undirected edge deduplication, center-safe filtering, probability adjustment, graph exports and signed igraph schema. Separate distance/strength/unweighted centrality semantics; use an explicit documented unweighted path convention for network topology and structural attack metrics so target/null models share a definition. Keep strength-based spectral metrics separate. Repair RMT degenerate scoring and integrate the attack curve over its fraction coordinates. Repair the Mantel helper indexing/control matrix bugs, label alignment in press matrices, and SparCC bootstrap shape. Honor the declared Mantel alternative, including its default two.sided; document this intentional numerical correction without changing the calling interface. Dispatch specialized GO/pie plotting before module-based layout; retain specialized field handling and normal ggNetView defaults.

## Verification

Start from HEAD b699041 and the fresh 112-block/330-assertion baseline. For every defect write and execute a failing regression before the production change, then run affected existing tests. Compare the complete exported signatures and plotting outputs against a baseline captured before fixes, allowing only the documented numerical defects. Finish with all NOT_CRAN tests, 64-layout rendering and coordinate reproducibility, full vignette build, R CMD check, and an independent code review. Keep logs outside Git. Leave main untouched; no push or merge is authorized by this work.
