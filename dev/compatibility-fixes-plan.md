# ggNetView compatibility fixes implementation plan

> Execute the independent file groups with the dispatching-parallel-agents skill, using test-driven development; the root agent reviews and integrates every group.

**Goal:** Fix reproduced defects without breaking existing public calls or unaffected outputs.

**Architecture:** Keep public signatures stable and use small internal helpers only where fixes must be shared. Graph building, numerical analysis, statistical utilities, and plotting have separate file ownership during implementation.

**Tech stack:** R, testthat, igraph, tidygraph, ggplot2/ggraph, existing Rcpp engines.

## Batch A: builders and graph interchange

Files: R/build_graph_from_double_mat.R, R/build_graph_from_double_mat_with_module.R, R/build_graph_from_multi_mat.R, R/build_graph_from_mat.R, R/ggNetView_multi.R, R/get_graph_adjacency.R, R/build_graph_from_consensus.R, R/build_graph_from_igraph.R, and a new focused test file. The builder agent may add a private helper file.

- [x] Write tests for permuted sample IDs, duplicate undirected correlations, centered rows, SparCC adjusted edge counts, signed adjacency, tied consensus ranks, negative igraph weights and active-edge graph extraction.
- [x] Run `Rscript --vanilla -e 'pkgload::load_all(); testthat::test_file("tests/testthat/test-audit-builders.R")'` and inspect the expected failures.
- [x] Apply minimal fixes to those paths, retaining graph schemas and standard positive-data outputs.
- [x] Rerun the focused tests and existing builder/graph/consensus tests.

## Batch B: centrality and network analysis

Files: R/get_node_centrality.R, R/get_network_topology.R, R/get_network_topology_parallel.R, R/get_network_perturbation.R, R/ggNetView_RMT.R, and a new focused test file.

- [x] Write analytic triangle tests against igraph reference calls for unweighted/distance/strength measures; add target/null topology parity, attack AUC and constant-RMT-score tests.
- [x] Run the new file and confirm failures before editing production code.
- [x] Fix weighting per metric, degenerate scores and fraction-aware integration; retain output keys and all exported signatures.
- [x] Verify against centrality, topology parallel parity, RNG preservation, RMT and perturbation tests.

## Batch C: statistical utilities

Files: R/mantel_utils.R, R/sparcc_matrix_rcpp.R, R/press_perturbation.R and a new focused test file.

- [x] Write tests for unnamed/partial-named Mantel blocks, partial Mantel without omission, explicit hypothesis alternatives, reordered press labels and R=1 SparCC.
- [x] Execute those tests and inspect failures, then implement small fixes.
- [x] Preserve all existing signatures and make the declared alternative, including default two.sided, effective; document its corrected p values.
- [x] Verify serial/parallel SparCC seed preservation and default R=20 output equality.

## Batch D: specialized plotting and integration

Files: R/ggnetview.R, a new internal specialized-plot helper if needed, tests/testthat/test-audit-specialized-plots.R, NEWS.md, affected Rd topics.

- [x] Write actual ggplot build tests for GO dendrogram, a general named directed tree and pie-builder output; execute to confirm missing-field failures.
- [x] Route supported specialized data before modular layout without changing existing standard layout code.
- [x] Compare original successful plot layers and coordinates with the baseline, including legacy aliases and all 64 layouts.
- [x] Document only deliberate numeric corrections and preserved calling conventions. Regenerate affected Rd files without committing unrelated generator drift.
- [x] Run `NOT_CRAN=true Rscript --vanilla -e 'devtools::test()'`, full build and `R CMD check --no-manual` in the scratch directory. Inspect status and logs.
- [x] Review every diff, run independent code review, and fix material findings before claiming completion.
- [x] Stage only explicit source/test/doc/plan paths; verify `git ls-files "*REPORT.txt"` is empty and no logs, user data, permissions-only changes or OMC state enter the commit.
