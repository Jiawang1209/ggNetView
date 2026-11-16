# Local merge compatibility review — 2026-11-16

User authorization: re-review the confirmed fixes, protect existing usage and
normal functionality, then merge locally to main when checks pass. Do not
commit REPORT.txt and do not push. This supersedes the initial repair phase's
instruction to keep the branch unmerged.

Original main: `36072618495143aec28d93a2b3f4721c00c6090e`.
Reviewed repair commit: `427be65a90f2d0d14282120cf225f3366cc5ac69`.
The follow-up below remains on `codex/fix-confirmed-audit-issues` until the
final integration gates pass. R runtime: `/usr/local/bin/R`, R 4.6.1, macOS arm64.

## Additional compatibility findings resolved before merge

The new review independently inspected the baseline-to-repair diff and probed
combinations beyond the first regression suite. It found the following
remaining gaps; all were reproduced before their production correction.

| Scope | Finding and final correction | Permanent regression |
|---|---|---|
| PF09 | Labels and leaders in the combined custom-group/module-outline branch still used old module colours. Both now use the selected `group_by`, matching the label-only branch. | `test-deep-plots.R`: actual label/leader colours in all three placement strategies |
| PF07 | A full-network palette for Category was incorrectly interpreted as a module palette in the magnified panel. Only module-field palettes are inherited; unrelated full-panel mappings retain their prior subgraph behaviour. | plots: non-module palettes in both same/recomputed sub-layouts; module-palette regression retained |
| PF06 | Reusing the main renderer changed otherwise unspecified wrapper outline defaults, layer order and legends. Restore bandwidth 1, width 1.25, linetype 2, edges/boundaries/nodes stacking, and suppressed module-fill guides. Explicit style overrides and independent attribute guides remain effective. | `test-deep-module-heatmaps.R`: nonempty spline/KDE polygon data, explicit/default styles, stacking and fill/colour-routed guides |
| PF06 | A standalone custom palette must remain a valid call, without partially matching its name when looking up `node_fill`. Use exact list lookup. | module heatmaps: standalone palette values/call; numeric and custom-group tests retained |
| B27 | The new numeric-type guard rejected historically valid character-ID long-format matrices and numeric-text weight data frames. Accept numeric-coercible text without altering the original character weight attributes. Factor weights use displayed values instead of level codes. | `test-deep-builders.R`: character matrix/data frame, factor weights, independent strengths and edge values/types |
| S05 tests | The regression depended on a specific backend release continuing to produce an invalid estimate. Replace that assumption with controlled asymmetric sparse estimates at the actual extraction/conversion boundaries; retain valid-estimate and positive-diagonal checks. Statistical production code is unchanged. | `test-deep-statistics.R`: controlled covariance/precision fixture; real-backend integration comparison retained |

The initial outline test fixture was corrected before accepting RED evidence:
small circular modules could produce no polygon; the final test uses 27 nodes
in a force-directed layout, asserts nonempty polygon data, and distinguishes
network circles from module polygons. The strength check compares values after
removing vector names; actual graph ID/name attributes are retained.

## Independent evidence and compatibility comparisons

Raw scripts, logs, renders and reports are ignored under
`dev/audit_20261114/premerge_20261116/`. Earlier initial-pass evidence is retained
separately; final integration uses the source including all follow-up changes.

- Two independent reviewers examined builders/plots and numerical/statistical
  changes. All reported findings were addressed and re-executed before approval.
- Unaffected topology, influence, press, structural perturbation and complete
  sample results were compared with original function definitions from Git.
- Historical positional and partially named SPIEC arguments were exercised.
  Mixed-presence sample data with reordered feature rows runs the entire
  cohesion, robustness and stability pipeline, including real two-worker runs
  under three RNG kinds and caller-state restoration.
- Four additional baseline/current module-heatmap renders (jitter, standalone
  palette, filled network boundary, custom palette with KDE module boundary)
  have zero changed pixel channels. Their actual network layer data, parameters,
  order and rendered legend text agree with baseline.
- Public-formal comparisons, the nine earlier multi-link compatibility cases,
  default module renders, 39 unaffected layout coordinates and the 396-case
  layout smoke are rerun against the final source.

The focused follow-up suites pass: builders 19 blocks / 96 expectations,
plots 22 / 68, module heatmaps 13 / 83, statistics 15 / 244; no failures,
errors or warnings. The final complete source suite passes **236 blocks and
1,183 expectations**, with zero failures, errors or skips. Its sole warning
is the same pre-existing rarefaction input advisory.

All eight integration/compatibility scripts exit successfully. They verify
all 58 exported formals/defaults, nine unaffected multi-link cases, the 39
unchanged layout defaults, the complete 396-case smoke, representative default
pixels and actual current-source workers. README.Rmd, README.md, DESCRIPTION
and NAMESPACE remain identical to the original main snapshot.

The final source package builds, including all eight vignettes, and
`R CMD check --no-manual` finishes with **Status: OK**, with zero errors,
warnings or notes. All 275 packaged R/man/tests/src files match the final
checkout byte for byte; REPORT.txt, dev audit output and Git metadata are
excluded. The current build/check runtime is recorded in `package-result.json`
and distinguished from the preserved initial pass.

## Merge and preservation gates

Use a local fast-forward only after review, full regression and source-package
checks pass. Do not fetch/pull/push or alter remote refs. Preserve the user's
existing `.omc/project-memory.json` content and original tracked-file permission
modes. Other working-tree content must match the approved commit, except the
pre-existing user change. Keep raw audit evidence outside commits and packages.
Run the complete suite again from the main working directory after the
fast-forward, and record the actual merge/ref and post-merge results in ignored
`merge-result.json`, `postmerge-tests.*` and REPORT.txt.

This is local macOS validation, not an executed Windows/Linux matrix, a large
data benchmark, or scientific calibration of every estimator. Confirmed
numerical error corrections intentionally change affected old results without
requiring a new calling syntax.
