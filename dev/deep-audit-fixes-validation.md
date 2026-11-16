# Confirmed audit fixes: disposition and validation

This records the first completed repair snapshot. Additional compatibility
review and the subsequently authorized local merge are recorded in
[deep-audit-merge-validation.md](deep-audit-merge-validation.md).

Baseline: `36072618495143aec28d93a2b3f4721c00c6090e` (main).
Repair branch: `codex/fix-confirmed-audit-issues`.
Date: 2026-11-16. Runtime: `/usr/local/bin/R`, R 4.6.1, macOS arm64.

The scope is the confirmed function/parameter audit findings. Real numerical
errors are corrected by default. Exported call signatures/default expressions
and valid unaffected behavior are retained. This branch is kept separate from
main; no push, release or user-library installation is part of this work.

## Per-finding disposition

Tests below are in `tests/testthat/`. Their test titles contain the finding ID.
Documentation-only decisions retain existing runtime behavior. Several findings
share a regression because their failure has the same identity/metadata cause.

| ID | Final behavior | Regression / verification |
|---|---|---|
| BF01 | Supplied-module graphs accept unweighted edges with unit weights. | `test-deep-builders.R`: unweighted supplied modules |
| BF02 | Adjacency-module builder honors `directed=TRUE`. | builders: asymmetric directed associations |
| BF03 | Preserve extra edge attributes; retain effective global igraph weight and explicit metadata aggregation policies. | builders: duplicate edges, named/default/list/scalar policies; plots: colliding annotations |
| BF04 | Node utilities work independently of the active edge table. | builders: active-table invariance |
| BF05 | Zero/absent associations do not vote at threshold or top-K cutoff zero. | builders: independent sparse consensus expectations |
| BF06 | Generated node schema remains authoritative; conflicting annotations receive unique `_annotation` suffixes. | builders: annotation values and suffix collisions |
| BF07 | Factor STRING scores convert by displayed values. | builders: factor scores |
| BF08 | Signed edge builders supply consistent `corr_direction` metadata. | builders: signed df/module/node-edge/STRING |
| BF09 | Empty graph inspection and extraction return valid typed empty results. | builders: zero nodes/edges |
| BF10 | Named TOM axes align to expression feature IDs; contradictory IDs fail before relabeling. | builders: reordered TOM and inconsistent feature sets |
| BF11 | Document existing inclusion of all nonzero ties at top-K cutoff. | builders: tie regression also passes baseline |
| BF12 | Correlation backends consistently use documented strict `p < p.threshold`. | builders: exact equality, original SparCC cutoff checks |
| B27 | Explain missing WGCNA module/schema inputs; preserve valid numeric long-format matrices. | builders: required-module diagnostic and edge-matrix compatibility |
| N01 | IVI `weights=NULL` explicitly computes unweighted importance. | `test-deep-network.R`: independent influential reference |
| N02 | Seeded per-sample parallel analysis uses the serial caller's RNG kind. | network: real two-worker equality/state restoration; extra three-RNG-kind probes |
| N03 | Directed influence/press propagates from sources downstream. | network: independently specified directed chain and explicit response matrix |
| N04 | Directed natural connectivity uses an unweighted undirected union projection. | network: analytical path spectrum and node-order invariance |
| N05 | Undirected-only modularity uses a strength projection; null graphs retain directedness. | network plus `test-deep-directed-nulls.R`: dense directed serial/parallel API |
| N06 | `bootstrap=0` makes no null/robustness draws and returns missing estimates. | network: traced draw count and both APIs |
| N07 | Empty retained correlation matrices preserve static topology; undefined estimates are NA. | network: empty-filter correlation path |
| N08 | Zi-Pi scores attach to authoritative IDs while retaining display names. | network: conflicting names, reordered IDs and missing-score handling |
| N09 | Sequential future wrapper temporarily permits unlimited globals, restoring caller options/plan; parallel mode keeps its existing 6-GiB limit. | network and `test-topology-globals-size.R`: success/error restoration |
| S01 | Main, `_2` and module heatmaps use historical default raw pairwise p-values consistently across orientations. | `test-deep-statistics.R` and `test-deep-module-heatmaps.R`: independent cor.test comparisons |
| S02 | Overlapping blocks keep distinct endpoint identities and one geometric link per statistic. | statistics/module heatmaps: overlapping selectors, quadrants, selected Mantel links |
| S03 | Triple heatmaps align explicit sample IDs and reject mismatched/ambiguous sets; unnamed internal calls retain positional semantics. | statistics: reordered, duplicate, missing and unnamed samples |
| S04 | SparCC/SPIEC inputs validate finite nonnegative data and sufficient dimensions before native work; positive fractions remain supported. | statistics: invalid inputs and fractional values |
| S05 | Nonfinite/nonpositive-diagonal or materially asymmetric backend covariance/precision fails with convergence guidance; accepted estimates remain unchanged. | statistics: controlled invalid matrices and direct real huge references |
| S06 | `exclude_others=FALSE` retains Others membership. | statistics: module membership, including NA handling |
| S07 | Reject unsupported B-StARS explicitly; preserve named/factor StARS; document reserved `lambda.log`; forward full-name `lambda` correctly. | statistics: seeded real huge fits, explicit grids and forwarded calls |
| S08 | Invalid distance names fail clearly; data-dependent undefined distances retain the NA policy. | statistics: invalid name and degenerate distances |
| S10 | Undefined/nonfinite RMT correlations produce actionable input diagnostics. | statistics: constant-variable matrix |
| S11 | RMT tested thresholds contain exactly the thresholds actually scored. | statistics: early-stop metadata cardinality |
| PF01 | Nonzero centered variables survive multi-network filtering. | `test-deep-plots.R`: zero-sum nonzero rows |
| PF02 | Layout edge endpoints resolve graph IDs before coordinates, independent of node order or annotation names. | plots: sorted identities, colliding metadata, all-layout smoke identity invariants |
| PF03 | Rectangle rings cover the full four-sided perimeter. | plots: independent side/extent checks |
| PF04 | Logical `scale=FALSE` does not collapse star coordinates. | plots: finite separated coordinates; unchanged default layout comparison |
| PF05 | Custom fills/visual grouping/numeric outline groups work without losing annotations. | plots: fill mapping, outlines, palettes and metadata preservation |
| PF06 | Module heatmaps honor explicitly supplied network style options while retaining historical default rendering. | module heatmaps: sizes, constants/mappings, grouping, labels, nullable range; baseline/current pixels |
| PF07 | Magnified subgraphs retain effective custom full palettes. | plots: same/recomputed layouts and palette ordering |
| PF08 | Multi-network wrappers accept numeric group labels. | plots: both wrappers |
| PF09 | All module-label strategies respect `group_by` and the matching palette. | plots: numeric/custom groups and label-node color equality |
| PF10 | Jitter/no-scaling paths work without optional direction metadata; mapped colors survive every curve branch. | plots: optional branches, mapped edge colors, reserved metadata names |
| PF11 | Singleton groups have finite centered coordinates. | plots: one-node scaling |
| PF12 | Explicit module order synchronizes metadata and is retained by subsequent layouts. | builders: ordered module fields/user-order flag |
| PF13 | Forty iterative ring constructors reject nonpositive/noninteger `node_add` before looping. | plots: invalid guards; unchanged legal defaults and full layout smoke |
| PF14 | Module eigengene/abundance helpers honor inclusion of Others. | plots and module heatmaps: explicit inclusion/exclusion |
| PF15 | Numeric shape/linetype mappings are discrete without mutating numeric node data. | plots: actual built aesthetics and original columns |
| PF16 | Required export sizes, `limitsize=FALSE`, multi-link `k_nn=12`, matrix orientation, distance-method scope and legacy heatmap options are documented accurately. | source/Rd comparison, unchanged formals, examples and vignettes |

There is no S09 implementation item: the audit identified a deliberately
reserved argument, not a confirmed runtime defect. Reserved shape/fontsize and
legacy Mantel options are not assigned invented behavior. The full scope has
48 disposition rows, including boundary and documentation decisions.

## Compatibility and verification evidence

Raw evidence is retained locally in the ignored directory
`dev/audit_20261114/fixes_20261116/`; no REPORT.txt or raw audit output is tracked.
Each behavioral issue has a permanent regression and preserved pre-fix failure
evidence. BF11/PF16 document existing behavior and need no artificial failure.

- All 58 exported function formals/default expressions match baseline exactly;
  legacy aliases remain accepted (`plot-compatibility-final.log`).
- Nine representative unaffected multi-link configurations have identical
  returned statistics/link data and complete plotting layers. Original
  undirected topology/influence/press/sample outputs were compared directly with
  baseline functions loaded into a disposable environment. Accepted backend
  estimates were compared with direct `huge` references.
- Default straight/curved module heatmaps and four representative main,
  multi-link and magnified-subgraph renderings have zero changed pixel channels.
  Thirty-nine unaffected iterative layouts have identical default coordinates.
- All 64 layout families were exercised in 396 adapted cases, including edge
  identity, finite coordinates, small/unequal modules and multi-layout wrappers.
- Real two-worker tests use an isolated installation of the current source,
  verify loaded function bodies, and compare serial/parallel numerical results.
  Additional probes cover Mersenne-Twister, L'Ecuyer-CMRG and Wichmann-Hill,
  directed dense graphs and RNG/options/plan restoration.
- Independent specification and quality reviews cover builders/module heatmaps,
  network/statistics and plots. Detected integration issues were reproduced,
  repaired and independently retested before approval.

The final current-source full suite passes **230 test blocks and 1,129
expectations**, with zero failures, errors or skips. Its only warning is the
same existing rarefaction input advisory observed before these changes
(`final-tests.log/.csv/.rds`). The pre-change suite had 156 blocks and 626
passing expectations, with that same advisory.

The final source tarball builds successfully, including all eight vignettes.
`R CMD check --no-manual` finishes with **Status: OK** (zero errors, warnings
or notes), including compiled code, examples, tests and rebuilt vignettes.
All 275 packaged R/man/tests/src source files match the checkout byte for byte;
the archive excludes REPORT.txt, dev audit output and Git metadata
(`package-result.json`, `package-source-manifest.json`, `build.log`, `check.log`).
Pandoc is supplied only to the verification subprocess from the existing
RStudio installation; no project/system configuration is changed. The first
environment-only missing-Pandoc failure is retained as `missing-pandoc-*`.

The original main reference and all 352 snapshotted tracked file contents/modes
are unchanged, including the pre-existing user modification to `.omc`.
The original REPORT.txt hash is unchanged. Final preservation evidence is in
`preservation-final.json`. The new repair REPORT.txt is ignored and is neither
staged nor packaged.

## Intentional changes and verification limits

Results change for affected incorrect computations: raw p-values in formerly
adjusted orientations, sample/feature identity, weighted-default IVI, directed
response/projection/null calculations, zero-bootstrap handling and exact p-value
cutoffs. Invalid or unsupported inputs can now fail earlier with useful messages.
These changes do not require users to adopt a new calling syntax.

The existing SparCC cutoff assertions now test strict `<` instead of `<=`.
The globals-size fixture explicitly uses raw p-values so it retains actual
nodes instead of becoming an empty Holm-adjusted graph at cutoff 1. Its test
asserts that the fixture is nonempty; future-state checks are not weakened.

Checks are local macOS execution on installed dependency versions. They do not
establish Windows/Linux execution, large-memory/performance guarantees, or
scientific calibration of every estimator. Unconfirmed SparCC tied-maximum
bookkeeping and RMT calibration/outlier uniqueness questions remain outside
this repair; no unverified scientific algorithm rewrite was introduced.
