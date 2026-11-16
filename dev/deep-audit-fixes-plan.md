# ggNetView confirmed audit fixes

This records the initial repair phase. Subsequent user-authorized local merge
review is recorded in [deep-audit-merge-validation.md](deep-audit-merge-validation.md).

Baseline: `3607261`. User approved the conservative fixes described in the
2026-11-16 function/parameter audit, with regression verification for every
confirmed issue. Keep released public signatures, defaults and successful
non-defective behavior. Correct real errors by default. No merge to main,
push or publication. REPORT.txt and raw audit evidence remain ignored.

## Design and acceptance

Keep the current builders, layout engines and statistical backends. Correct
identity joins before coordinate assignment, align explicit sample IDs, and
use one p-value policy independent of display orientation. Match the existing
default right-triangle raw p-values; do not introduce a new adjustment default.
Keep serial RNG results authoritative when fixing the sample-parallel path.
Do not repair inaccurate backend estimates merely by averaging them: diagnose
material invalidity explicitly and retain valid estimates unchanged.

The audit's unconfirmed algorithmic/calibration risks are outside implementation.
Document deliberately reserved/no-op compatibility arguments instead of inventing
new behavior. Correct misleading docs to match released defaults where the
runtime default itself is not a demonstrated error.

## Work packages and file ownership

For each item: write a focused test of the expected external result, run it
against baseline and save the actual failure, apply the smallest correction,
rerun it and the relevant existing tests, then record the item and evidence.
Use `/usr/local/bin/Rscript`, not Miniforge R. No per-agent commits or shared
NEWS edits; the integrating reviewer stages explicit paths after verification.

- [x] Builders: BF01-BF07/BF09/BF10; audit boundary/doc items BF08/BF11/BF12
  and unusable WGCNA defaults. Own `R/build_graph*`, `builder_input_utils.R`,
  `trans_TOM_in_WGCNA.R`, graph inspection/order/subgraph utilities and their
  new `test-deep-builders.R`. Preserve graph metadata, optional annotations,
  numeric input identities and canonical ordinary outputs. Check consensus
  votes with independently specified sparse matrices and directed adjacency
  against igraph. Use consistent documented strict p cutoff at equality.
- [x] Network: N01-N09, owned network/node/sample/press/topology/RNG/ZiPi
  implementations and `test-deep-network.R`. Compare IVI with explicitly
  unweighted influential output; directed responses with a three-node chain;
  parallel results with the current source installed in an isolated library;
  bootstrap=0 with zero actual draws. Preserve RNG/options/plans on errors.
- [x] Statistics: S01-S08/S10/S11, owned ordinary/triple heatmaps, Mantel,
  SparCC/SPIEC/RMT and `use_function.R`; add `test-deep-statistics.R`.
  Test identical p/stars after reflection, one link per selected block pair,
  sample order invariance, supported selector behavior, count diagnostics,
  backend matrix validity, and exact RMT metadata cardinality. New shared
  heatmap helpers belong in a separate private file, not the RNG utility.
- [x] Plot/layout: PF01-PF16, owned `ggnetview.R`, `ggNetView_multi*.R`,
  `get_geo_neighbors.R`, `get_location.R`, `create_layout*`,
  `ggnetview_modularity_heatmaps.R`, subgraph rendering, export docs;
  add `test-deep-plots.R` and focused follow-up regression cases.
  PF12 order metadata is implemented by the builder owner and verified here.
  Extend S01/S02 fixes to the module heatmap using the statistical helper.

## Integration and final review

- [x] Consolidate a complete issue-to-test disposition table, including
  diagnostics/docs and explicit reasons for any rejected audit assertion.
- [x] Check all 58 exported formals/defaults against `3607261`; retain old
  aliases. Run the full suite including old numeric and plot references.
- [x] Repeat 64 adapted layout rendering/finite/seed checks, plus unequal
  modules, reordered vertex identities and fixed non-default parameters.
- [x] Build source tarball in an isolated output directory; verify contents
  match this worktree and exclude audit artifacts/REPORT/.git; run current
  `R CMD check --no-manual` with NOT_CRAN=true, examples and vignettes.
- [x] Review spec compliance first, then code quality/compatibility with
  independent reviewers; resolve substantive findings and rerun affected
  verification before accepting. Update NEWS with numerical changes.
- [x] Stage only explicit product/tests/documentation paths, inspect diff
  and staged file modes, make local reviewable commits if all checks pass.
  Retain the repair branch/worktree and do not merge main.
- [x] Verify original main HEAD, tracked contents/modes, user dirty .omc and
  original REPORT are preserved; verify no REPORT is tracked or staged.
