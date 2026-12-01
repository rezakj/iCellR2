# iCellR2 2.0.13

* Fix `run.knetl`: knn SODA sidecars are keyed by source reduction
  (`graphs/knetl/pca` vs `graphs/knetl/aligned_pca`) and reuse requires a
  matching `source` in `knetl.json`. Previously both paths shared
  `graphs/knetl/` and only checked n/k/joint, so `use = "aligned_pca"`
  could reuse a prior `pca` graph and write an identical `aligned_knetl`
  map. Classic neighbor / layout math is unchanged.

# iCellR2 2.0.12

* CRAN readiness: Non-ASCII cleared in R sources, `License: GPL-3 + file LICENSE`,
  and `@my.freq` documented on the `iCellR2` class (merged from 2.0.8 CRAN fixes).
* Includes tip features from 2.0.8--2.0.11: atlas-scale `run.knetl` speedups,
  honor `zoom` as-is on the large-n path, classic KNetL math with same-algorithm
  speedups, and KNetL as a first-class `gene.plot` / plotter reduction.

# iCellR2 2.0.11

* Make KNetL a first-class `gene.plot` reduction.

# iCellR2 2.0.10

* Restore classic KNetL math with same-algorithm speedups.

# iCellR2 2.0.9

* Honor `zoom` as-is on the large-n knetl path (no auto-cap / force.zoom).

# iCellR2 2.0.8

* Atlas-scale `run.knetl` speedups; CRAN packaging fixes (ASCII, License, Rd slots).

# iCellR2 2.0.7

* Stream + `n_threads` tip merges.
