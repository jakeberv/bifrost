# bifrost (development version)

* Updated the recommended package citation to the paper published in
  *Methods in Ecology and Evolution* on December 1, 2026
  ([10.1111/2041-210x.70442](https://doi.org/10.1111/2041-210x.70442)).

# bifrost 0.2.3

* Use `parallelly::supportsMulticore()` in place of the deprecated re-export
  from `future`, avoiding warnings and test failures with parallelly 1.50.0.
  Thanks to Henrik Bengtsson for identifying the problem and contributing the
  fix.
* Clarify the fixed-order greedy search, numerical stability, rate-map
  diagnostics, and worked examples. Update the jaw-shape correlation heatmap
  to match the manuscript's color scale.

# bifrost 0.2.2

* The console IC-history plot now pads both ends of the iteration axis so
  baseline and final points do not overwrite its frame at typical text widths.
* Progress refreshes every 100 ms. Spinner frames follow elapsed time so
  progress-bar updates do not reset the animation's timing.
* Searches now default to `start_strategy = "legacy_1.2.1"`: data-dependent
  BM/BMM starting values following the mvMORPH 1.2.1 development initializer used
  for the cached vignettes (including the singleton safeguard added after the
  CRAN 1.2.1 release), supplied to the
  installed mvMORPH through `start`. This establishes an explicit initialization
  baseline without pinning or modifying mvMORPH. Set `start_strategy = "native"`
  to use mvMORPH's own initialization (required for EmpBayes). Explicit `start`
  and `grid.search = FALSE` take precedence. Results and fitted models record
  the requested/actual strategy and mvMORPH version. The compatibility policy
  retains the older strategy's scale dependence, random second-tip selection
  for singleton regimes, and convergence limitations. Reproducing the cached
  jaw sweep also requires its sequential `set.seed(1)` workflow; a standalone
  threshold run has a different random state.
* Turning `progress` on or off now preserves the same fitting random sequence
  and results for the same seed and search settings. Background serial fits
  continue the caller's random stream, including draws consumed before a fit
  fails; parallel fits use the same per-item streams as the non-progress path.
* Progress reporting now preserves numerical-thread environment settings for
  single-fit stages, including the greedy search, serial IC weights, and searches
  with `num_cores = 1`. Concurrent candidate and IC-weight fits request one
  numerical thread per worker using startup settings and `RhpcBLASctl` runtime
  controls. Worker pools are refreshed and cleaned up so their thread settings
  do not carry over into later stages or the caller's Future plan.

# bifrost 0.2.1

* Updated the primary package citation to the accepted, in-press article in
  *Methods in Ecology and Evolution*, retaining a separately labeled bioRxiv
  preprint link. Aligned the README citation guidance and publication badges,
  and completed the application paper's volume and page details.
* GitHub source archives now omit website articles, empirical example data,
  development tooling, and maintainer files already absent from the CRAN
  package. Package code, help, tests, licensing, and citation metadata remain
  included. Repository clones retain the complete tracked source.
* Added validated `CITATION.cff` metadata for GitHub citations and Zenodo
  release archiving, with the in-press package paper as the preferred citation.
  The file is excluded from the R source-package build.
* Removed the standalone software manual entry from the recommended citations;
  software authors and version remain recorded in `CITATION.cff`.
* Clarified the distinction between the CRAN release, the planned GitHub release,
  and development source.

# bifrost 0.2.0

## Changes for existing users

* Indexed predictor terms now require one column each. The previously working
  `trait_data[, 1:2] ~ trait_data[, 3:4]` shorthand is rejected. Use
  `trait_data[, 1:2] ~ trait_data[, 3] + trait_data[, 4]`, or preferably named
  columns: `cbind(y1, y2) ~ x1 + x2`. Multiple predictors remain supported.
* Increased the minimum supported R version from 4.1 to 4.2.
* Search defaults are now `min_descendant_tips = 10` and
  `shift_acceptance_threshold = 20`, matching the focal settings of Berv et al.
  (2026). These defaults can change search results when arguments are omitted.
* Searches with `IC = "BIC"` now default to `method = "LL"`. An explicitly
  supplied method takes precedence; GIC searches retain the `mvgls()` default.
* Removed `plot_ic_acceptance_matrix()`. For a `bifrost_search` or compatible
  search-result list, use `plot(icTrajectory(x))`. Legacy callers using a raw
  two-column `matrix_data` object can migrate with:

  ```r
  legacy <- list(
    baseline_ic = baseline_ic,
    IC_used = "GIC",
    model_fit_history = list(ic_acceptance_matrix = matrix_data)
  )
  plot(icTrajectory(legacy))
  ```

  Plotting arguments map from `plot_title` to `main`,
  `plot_rate_of_improvement` to `show_delta`, and `rate_limits` to
  `delta_limits`. Supply `baseline_ic` to `icTrajectory()`.
* Vignettes and empirical datasets are now distributed through the package
  website rather than the CRAN package. Replace former
  `system.file("extdata", ...)` paths with `bifrost_example_file()`. The first
  uncached request downloads the checksum-verified artifact tracked on GitHub
  `main`; subsequent calls use the verified cache unless `refresh = TRUE`.
  Installation, attachment, and package examples do not require these downloads.
* `runSearchTuningGrid()` now pairs simulated datasets across settings in both
  serial and parallel runs. Separate GIC and BIC calls with matching simulation
  inputs and seeds are also paired. Previously seeded grid results will change;
  existing cached results are not replaced. Returned objects record
  `paired_settings` and `study_seeds`.

## Search and result inspection

* Fixed a regression in formula normalization that added an intercept to
  formulas explicitly using `0 +` or `- 1`. Searches now preserve the requested
  intercept setting for numeric and factor predictors.
* Expanded formula support to accept formula objects, numeric response-only
  data frames for intercept-only searches, and named-column data-frame formulas
  for pGLS-style workflows.
* Added `icTrajectory()` and its plot method for inspecting search histories.
  Results now record candidate nodes, resolved progress settings, and detailed
  proposal histories, including accepted, rejected, and errored fits.
* Added persistent, Future-compatible progress displays for candidate scoring,
  shift evaluation, and IC-weight re-estimation. Use `progress = FALSE` to
  disable them independently of `verbose` output.
* Strengthened validation of descendant-tip cutoffs, shift-acceptance thresholds,
  and conflicting uncertainty-weight options. Diagnostics flag small clade
  sizes, low acceptance thresholds, and searches with no eligible candidates.
  Simulation runs muffle repeated settings advisories while preserving fitting
  and optimizer warnings.
* Baseline-only results consistently retain regime label `"0"` and the fitted
  global BM covariance in `VCVs[["0"]]`. Covariance summaries no longer issue
  the proportional multi-regime warning for this single covariance.
* Fixed printing of expression-valued search inputs.

## Rates, shifts, and regime covariance

* Added `rateMap()` and supporting methods for inspecting branch-rate patterns.
  Legends respect uneven category breaks. `generateViridisColorScale()` requires
  numeric input and uses sorted rank rather than numeric distance.
* Added `lineage_rates()` and tools for summarizing shift nodes, transitions,
  waiting times, and magnitudes; fitting and bootstrapping rate distributions;
  and comparing shift magnitudes.
* Added `fit_regime_covariances()`, `fit_regime_covariance_runs()`, module
  diagnostics, correlation-matrix PCA, integration summaries, and
  `regime_integration_pgls()` for post-hoc analyses of fitted regimes.
* Covariance validation now uses a tolerance relative to matrix scale, so tiny
  asymmetric or indefinite matrices cannot pass merely because their entries
  are small. Valid covariance summaries are unchanged.

## Simulation and tuning

* Added reproducible simulation templates, null and shifted datasets,
  false-positive and shift-recovery studies, recovery evaluation, and fixed-IC
  tuning grids.
* Added empirical null, proportional-shift, and integration-rate robustness
  workflows based on fitted residual covariance. Generators default to
  `simulation_generator = "original"` to reproduce the published operations;
  the full-covariance Wishart/spectral generator is available with `"empirical"`.
* Added `selectTunedSearchParameters()` to filter settings using false-positive
  and evaluability safeguards and rank feasible settings by fuzzy balanced
  accuracy by default.
* Tuning recommendations now retain `method` and `error` settings inherited
  from the simulation template. Explicit search overrides remain authoritative;
  simulation fits, scores, and the selection rule are unchanged.
* Fixed recovery evaluation for successful searches with a `NULL` shift-node
  vector. Zero-shift results now contribute missed shifts to strict, fuzzy,
  and weighted summaries. Saved results can be reassessed without refitting;
  failed or incomplete records remain excluded.
* Fixed F1 scores incorrectly reported as `NA` when recovery is zero. Undefined
  cases retain `NA`. Corrected the supplementary replicate metrics and their
  export pipeline; pooled vignette summaries and selected settings are unchanged.
* Reduced data transfer to parallel workers. Parallel search and simulation
  preserve the caller's Future plan and reproducible RNG state while avoiding
  nested worker oversubscription.

## Documentation and maintenance

* Added runnable help examples and website guides for rate maps, avian skeleton
  analyses, simulation, and tuning, with downloadable PDFs and Colab notebooks.
  Longer help examples use bounded `\donttest{}` blocks exercised in CI.
* Updated citation metadata for the published *Nature Ecology & Evolution*
  article and added a CRAN downloads chart to the README and website.
* Added minimum dependency versions `future (>= 1.49.0)` and
  `phytools (>= 2.0-3)`, added `plotrix`, corrected dependency declarations,
  and moved website-only dependencies to `Config/Needs/website`.
* Improved validation and error handling across lineage-rate, regime-integration,
  simulation, and tuning workflows, and reorganized search internals while
  preserving existing positional arguments.
* Replaced the fragile method-forwarding test affected by mvMORPH 1.2.2 with
  balanced examples that check the requested method and a finite GIC. This
  changes the tests, not the BMM starting-value calculation in mvMORPH.

# bifrost 0.1.4

* Documentation / vignettes:
  - Added a new "Quick Start with bifrost" vignette with a minimal end-to-end simulated example.
  - Clarified `searchOptimalConfiguration()` documentation around acceptable tree inputs, recommended `mvgls()` methods (`"H&L"` vs `"LL"`), and the role of `error = TRUE`.
  - Reworked the README to foreground installation, documentation, and citation guidance.
  - Added two pkgdown-only background articles on multivariate Brownian motion / shifts and on whole-tree PCA / model-selection issues.

* Citation / metadata:
  - Updated package authorship metadata to reflect the current author list.
  - Updated `citation("bifrost")` for the live bioRxiv preprint and the application paper.
  - Added the foundational `mvMORPH` citations to the package citation metadata.
  - Added a formatted citation section and dynamic bioRxiv badge to the README.

* Maintenance:
  - Disabled a deprecated vignette-preview step in GitHub Actions CI.

# bifrost 0.1.3

* Addressed CRAN reviewer feedback following review of 0.1.2:
  - Added explicit return-value documentation (`@return` / `\value{}`) for the exported
    `print.bifrost_search()` method, clarifying that the function returns the input object
    invisibly and is called for its printing side effects.

* Plotting:
  - `plot_ic_acceptance_matrix()` gains an optional `baseline_ic` argument to plot and compute
    `diff(IC)` relative to the true no-shift baseline (useful when `matrix_data` begins at the
    first evaluated shift model rather than the true baseline).

* Documentation / vignettes:
  - Updated the jaw-shape vignette with additional static figures (evolutionary correlation heatmap,
    IC-trajectory plot, and branch-rate visualization) and improved plotting annotations.

# bifrost 0.1.2

* Addressed CRAN reviewer feedback following review of 0.1.1:
  - `plot_ic_acceptance_matrix()` now saves and restores the user’s graphical parameters via an immediate `on.exit()` (prevents leaking `par()` settings across calls).

* Plotting:
  - Added `rate_limits` argument to `plot_ic_acceptance_matrix()` (default `c(-400, 150)`) to control the secondary y-axis limits for the rate-of-improvement overlay (validated numeric length-2, finite).

* Search results output:
  - Added a `bifrost_search` S3 class and `print.bifrost_search()` method for `searchOptimalConfiguration()` results (compact console summary; optional ASCII IC-history plot via `txtplot` when `store_model_fit_history = TRUE`; prints IC weights when present).
  - Print output includes a citation hint (`citation("bifrost")`); package citation metadata updated in `inst/CITATION`.

* IC weights / no-shift behavior:
  - Standardized `ic_weights` output across serial and parallel uncertainty-weight modes; always returns a `data.frame` with consistent columns, and returns an empty `data.frame` with the same schema when no shifts are detected.
  - When no shifts are detected, `model_no_uncertainty` now returns the baseline `mvgls` model (instead of `NULL`).

* Documentation / vignettes / tests:
  - Updated jaw-shape vignette chunk printing of `ic_weights` to avoid RStudio paged/Unicode rendering issues.
  - Expanded and stabilized unit tests and CI configuration (including `Config/testthat/parallel: false`).

# bifrost 0.1.1

* Addressed CRAN reviewer feedback following review of 0.1.0:
  - Replaced all uses of shorthand `T`/`F` with `TRUE`/`FALSE`.
  - Ensured all informational output is suppressible via `message()`/`warning()` and controlled by a `verbose` flag.
  - Redirected all on-disk output generated during model fitting to `tempdir()` to comply with CRAN file system policies and avoid writing to the user’s working directory.
  - Ensured graphical parameters and global options are restored using immediate `on.exit()` calls.
  - Refined parallelization behavior to be CRAN-safe and cross-platform:
    - Parallel candidate evaluation uses `future` with `multicore` on Unix outside RStudio and `multisession` otherwise.
    - BLAS/OpenMP threads are capped to one per worker during parallel execution to avoid CPU oversubscription.
    - Sequential execution remains the default when `num_cores = 1`.
  - Improved documentation clarity around parallel execution, verbosity, and model fit history storage.

# bifrost 0.1.0

* Initial CRAN submission.
