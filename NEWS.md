# kfl1ou 3.0.28

- Mark the repository as archived and link to NWKIT's guide to detecting
  OU shifts without R.

# kfl1ou 3.0.27

- Dependabot dependency update (automated metadata).

# kfl1ou 3.0.26

- Update the pinned R actions to 2.14.1 and the Pages artifact action to
  5.0.1. Group future r-lib action updates in a single Dependabot request.

# kfl1ou 3.0.25

- Record roxygen2 8.1.2 in `DESCRIPTION` to match the version used in CI.

# kfl1ou 3.0.24

- Add a square project logo for software listings.

# kfl1ou 3.0.23

- Dependabot dependency update (automated metadata).

# kfl1ou 3.0.22

- Dependabot dependency update (automated metadata).

# kfl1ou 3.0.21

- Dependabot dependency update (automated metadata).

# kfl1ou 3.0.20

- Maintenance and compatibility updates.

# kfl1ou 3.0.19

- Dependabot dependency update (automated metadata).

# kfl1ou 3.0.18

- Dependabot dependency update (automated metadata).

# kfl1ou 3.0.17

- Dependabot dependency update (automated metadata).

# kfl1ou 3.0.16

- Dependabot dependency update (automated metadata).

# kfl1ou 3.0.15

- Dependabot dependency update (automated metadata).

# kfl1ou 3.0.14

- Notify the central Dependabot controller after prepared updates finish CI.

# kfl1ou 3.0.13

- Add ordinary AIC (without the AICc small-sample correction) to shift selection,
  fixed-layout scoring, convergence and full trait-covariance scoring.

- Correct diagonal-trait pBIC to evaluate coefficient uncertainty in OU optimum
  coordinates. The free-fit solver uses mean displacements; the determinant
  now includes their `1 - exp(-alpha * parent_age)` change of coordinates.
- Evaluate convergent pBIC at the constrained fitted alpha rather than at the
  unconstrained seed, and exclude fixed alpha from the pBIC parameter count.
  These corrections can change selected pBIC models; rerun previous pBIC
  analyses and score-based weights. BIC, AICc, pBICess and the separate full
  trait-covariance criterion are unchanged.
- Score shifted exact-Brownian fits as infinite pBIC because their OU optima
  are unidentifiable. Retain their finite fitted means for diagnostics.
- Use the conditional mean-information covariance in diagonal-trait pBIC
  fits with known observation variances. Their residual-adjusted coefficient
  covariance does not generally recover this information by the usual sample
  size correction. BIC, AIC and AICc likelihoods and parameter counts are unchanged.

# kfl1ou 3.0.12

- Maintenance and compatibility updates.

# kfl1ou 3.0.11

- Maintenance and compatibility updates.

# kfl1ou 3.0.10

- Maintenance and compatibility updates.

# kfl1ou 3.0.9

- Update the selected CodeQL, Pandoc, TinyTeX, R package-check and Pages
  deployment actions, with synchronized release metadata for dependency-only
  maintenance.

# kfl1ou 3.0.8

- Preserve observation-error row identities across tree-ensemble permutations,
  including errors supplied through saved options, and treat automatic
  data-frame row names as positional rows.
- Exclude non-finite profile scores before model-averaging candidate selection
  and validate score/configuration alignment and retained edge indices.
- Allow shift-configuration lookup when evaluated shift counts have gaps.
- Reject invalid bootstrap shift indices before integer conversion so that
  uncertainty summaries cannot silently report a different configuration.
- Accept unnamed matrix and data-frame rows in placeholder output tables while
  retaining explicit tip-label matching.
- Accept named single-column observation-error matrices and data frames when
  sharing their variances across multiple traits.
- Calibrate clade residual diagnostics using simulated GLS residuals with the
  fitted mean space removed, matching the observed residual calculation.
- Compute marginal-model measurement-error fractions using evolutionary
  variance at the tips rather than the diffusion variance rate.
- Exclude local agent-development instructions from source packages.

# kfl1ou 3.0.7

- Correct documentation for default tree normalization and tip removal,
  sparse-path rescaling, multivariate BIC parameter counts, returned fields,
  Windows parallelism, and parametric versus residual bootstrap.
- Fix the manual installation route to avoid requiring vignette dependencies,
  and document the prerequisites for builds that include the guides.
- Provide a runnable README quick start and dedicated guides for preparation,
  observation error, search diagnostics and correlated multivariate inference.
  Make covariance-comparison examples use matching observed and bootstrap
  shift-selection rules with explicit configurations and search limits.
- Repair site links to licensing, provenance and development instructions;
  check the generated site's internal links and assets before deployment.
- Run the documented calibration blocks with small simulation counts in the
  existing documentation CI job, using the current checkout's installation.
- Make generated-file checks detect staged and untracked changes relative to
  HEAD, and align the contributor workflow with that requirement.

# kfl1ou 3.0.6

- Fix univariate ensemble subsampling and report attempted, successful and failed
  paths instead of silently discarding dimension errors.
- Preserve every evaluated configuration across serial, fork and socket search,
  keeping candidate profiles and model-averaging weights consistent.
- Restrict unregularized full-covariance searches to estimable mean dimensions
  while retaining validation of explicitly requested invalid fixed models.
- Preserve known observation errors and convergent-regime equality constraints
  in final fits, conditional refits, error profiles and diffusion-rate comparisons.
  Full sensitivity and bootstrap selection retain candidate-generation settings
  and repeat convergence discovery for convergent inputs.
- Use the fitted OU mean design for residual diagnostics, preserve failed alpha
  profile rows, and retain parameter names in parametric confidence intervals.
- Make Gaussian simulation invariant to variance scale, including tiny positive
  and positive-semidefinite covariances.
- Rebuild tree-dependent state when options are reused, keep caches out of fitted
  options, and construct only selected-edge designs for fixed configurations.
- Skip Hessians during candidate scoring and intermediate fits, retaining them
  for the final selected fit. Reuse diagnostic factors, precision blocks and
  clade designs, and guard dense allocation by the full response dimension.
- Add focused test commands, quick checks without vignette rebuilding, an
  idempotent metadata update command, and benchmarks that install and identify
  the current checkout before timing it.
- Gate expensive CI on metadata validation and relevant changes, retain full
  scheduled/manual compatibility coverage, and require omitted checks before
  releasing a tag.

# kfl1ou 3.0.5

- Update the pinned CodeQL actions from 4.37.6 to 4.37.7.

# kfl1ou 3.0.4

- Use the UTC calendar date for release metadata so GitHub-hosted validation
  cannot see a future package date.

# kfl1ou 3.0.3

- Keep package and citation version metadata synchronized during releases.

# kfl1ou 3.0.2

- Calibrate the scheduled explicit-pruning benchmark against its first
  GitHub-hosted Ubuntu measurement while retaining a 1.6x regression ceiling.

# kfl1ou 3.0.1

- Update the pinned build-provenance attestation action to version 4.2.2.

# kfl1ou 3.0.0

- Move `ape` from `Depends` to `Imports`, so attaching kfl1ou no longer
  modifies the user's search path; examples now qualify user-facing ape calls.
- Add reusable fit contexts, request-local configuration-score caches, lazy
  multivariate tree caches, and shared task execution with socket-cluster
  support on Windows.
- Improve optimizer and bootstrap diagnostics while avoiding dense tip-by-tip
  covariance construction for explicit pruning fits that do not require it.
- Add a one-command development workflow, dependency bootstrap instructions,
  metadata consistency checks, CI-script fixtures, relative benchmark
  regression gates, and extended scheduled benchmarks.
- Reduce redundant CI work and make documentation, coverage, dependency-audit,
  benchmark, and release checks use only the dependency sets they require.
- Shorten the high-dimensional covariance regression fixture while preserving
  its defining condition, and expand coverage gates around performance-critical
  likelihood and orchestration code.

# kfl1ou 2.5.4

- Keep CodeQL initialization and analysis on the same pinned release, and
  group their future Dependabot updates into one pull request.

# kfl1ou 2.5.3

- Accelerate full multivariate OU fits with direct covariance construction,
  cached tree geometry, cost- and memory-aware automatic likelihood selection,
  vectorized pruning preprocessing and diagonal message algebra, and optional
  parallel execution of deterministic optimizer starts within the configured
  CPU budget.
- Extend the deterministic benchmark gate to cover automatic full-covariance
  fits and tighten the existing exhaustive and ensemble search budgets.

# kfl1ou 2.5.2

- Record and verify release provenance metadata consistently across package,
  citation, security, and release automation files.

# kfl1ou 2.5.1

- Keep the CodeQL initialization and analysis actions on the same pinned
  release so dependency updates cannot create a mixed-version analysis job.

# kfl1ou 2.5.0

- Correct convergent-regime design matrices for nested shifts, refit the final
  design at the estimated adaptation rate, retain continuous OU weights when
  alpha is fixed, and base BIC/AICc penalties on the dimensions of the models
  actually fitted.
- Preserve finite expected mean shifts at the exact Brownian boundary while
  marking unidentifiable optimum shifts as missing, propagate fixed-alpha
  bounds consistently, and handle observation-error entries for unobserved
  multivariate cells during latent simulation.
- Strengthen tree, shift, candidate-edge, replicate, ensemble-weight, and
  simulation validation; reconstruct complete latent fitted means for
  missing-data simulations and distinguish raw from trait-whitened diagnostic
  correlations.
- Label non-nested and regularized trait-covariance comparisons explicitly,
  calibrate them only when justified, and report their actual fitted parameter
  difference.
- Harden native pruning, covariance, configuration-score, and group-lasso
  routines against interrupted unwinding, size overflow, input mutation,
  subnormal branch loss, non-finite scores, and unstable large-scale arithmetic.
- Expand public-API and regression coverage, execute a lightweight
  multivariate vignette, test the minimum supported testthat and reduced
  dependency sets, build the PDF manual, audit the R dependency closure with
  CycloneDX and OSV, and gate releases on successful checks and provenance
  attestation.

# kfl1ou 2.4.3

- Stabilize OU branch transformations and design matrices near the Brownian
  motion boundary, and warn when a stationary-root covariance is intrinsically
  ill-conditioned at extremely small adaptation rates.
- Ignore machine-precision group-lasso coefficients when identifying active
  supports and add randomized objective-equivalence regression coverage for
  the C++ and vendored solvers.
- Run deterministic search benchmarks for pushes and pull requests, enforce
  generous performance-regression budgets, and use stable `log1p` evaluations
  in native and R likelihood calculations.
- Derive the installed package citation version from `DESCRIPTION` so release
  metadata cannot silently drift.

# kfl1ou 2.4.2

- Validate native tree topology, dimensions, branch lengths, group-lasso
  controls, and numerical inputs before entering allocation and traversal
  kernels; use R-managed memory so native errors cannot leak workspaces.
- Stop regularized convergent-regime searches once all shifts have merged into
  one regime instead of attempting to build an empty relation matrix.
- Replace unsafe sequence construction in legacy loops and add regression
  coverage for malformed native inputs, multi-shift convergence, and all plot
  annotation paths.

# kfl1ou 2.4.1

- Prevent integer overflow when sizing native three-point likelihood
  workspaces, reject infeasible allocations before entering C, and handle
  allocation failure without dereferencing null pointers.

# kfl1ou 2.4.0

- Exercise the requested sparse-search backends explicitly in regression tests
  instead of allowing automatic exhaustive search to bypass them.
- Harden continuous integration with pinned actions, concurrency cancellation,
  timeouts, generated-file drift checks, patch and critical-file coverage
  gates, dependency review, CodeQL, and scheduled extended platform checks.
- Add scheduled AddressSanitizer, UndefinedBehaviorSanitizer, and Valgrind
  checks using the CRAN-like R-hub containers.
- Add reproducible performance and determinism benchmarks for exact and
  ensemble shift searches.
- Add Dependabot configuration, release automation, a pkgdown site workflow,
  contribution and security policies, and machine-readable citation metadata.
- Publish coverage and benchmark artifacts so regressions can be inspected
  without rerunning a workflow.

# kfl1ou 2.3.0

- Add automatically certified exhaustive shift searches for small
  configuration spaces, seeded ensemble-path augmentation for larger searches,
  candidate-space coverage diagnostics, and complete candidate profiles.
- Make full-search bootstrap intervals work for models created by `fit_OU()`;
  non-selected exact-edge coefficients now contribute zero, with exact-edge
  and tip-partition reselection probabilities reported explicitly.
- Add canonical tip partitions, equivalent-scenario enumeration, partition
  bootstrap summaries, weighted tip co-assignment, and tree-ensemble
  sensitivity analysis.
- Add projected residual contrasts, fitted-model predictive checks,
  conditional tip outlier scores, clade diffusion-rate diagnostics, and a
  scan-calibrated clade rate-shift likelihood comparison.
- Retain trait-specific branch effects in multivariate sparse paths by default,
  iteratively regenerate full-covariance candidates after mean refits, and add
  a localization-aware multivariate pBIC sensitivity criterion.
- Replace the fixed covariance-shrinkage heuristic with an analytic estimate
  based on phylogenetically whitened residuals, while retaining an explicit
  fixed-lambda option.
- Add replicated-measurement fitting, measurement-error profiles, full-pipeline
  covariance bootstrap selection, and root/alpha/criterion sensitivity grids.
- Restore Windows builds by isolating POSIX-only runtime symbol lookup, and
  harden the native three-point likelihood boundary against malformed input.
- Keep non-evaluated vignette examples out of extracted check code, expand
  residual-bootstrap regression coverage, and enforce coverage floors in CI.
- Prevent Wald intervals from interpreting covariance parameters as fixed
  adaptation rates; penalized Hessians are no longer exposed as ordinary
  parameter covariance matrices.
- Correct information-criterion parameter counts when alpha is fixed, and
  support the exact alpha-zero Brownian boundary in fixed-alpha fits and
  likelihood profiles.
- Restore warning and random-number state on all error and seeded simulation
  paths, and make parametric full-search shift bootstrap the inferential
  default with explicit failure accounting.
- Correct the native root-state traversal and safely support root polytomies.
- Use a single shrinkage-penalty definition across dense, pruning, complete,
  and incomplete fits, and honor explicit likelihood-engine requests.
- Remove dense trait-by-tip covariance construction from pruning
  initialization and add direct Gaussian tree simulation.
- Validate numeric traits, finite values, unique labels and positive branch
  lengths at public boundaries, including strict integer/logical controls and
  known-error dimensions; retain normalized-tree time scales and provide
  original-unit and half-life conversion helpers.
- Separate coefficient `vcov()` semantics from evolutionary innovation
  covariance through `evolutionary_vcov()`.
- Add alpha likelihood profiles, clade-level bootstrap summaries, Monte Carlo
  error for covariance comparisons, and safer refitted model averaging.

- Generalize the correlated multivariate OU model to a diagonal drift matrix,
  allowing a separate adaptation rate for every trait together with a full
  evolutionary innovation covariance matrix.
- Add an exact Gaussian tree-pruning likelihood for diagonal-drift OU models.
  It supports fixed or stationary roots, missing trait entries, known
  observation variances, and estimated measurement error; dense and pruning
  likelihoods are regression-tested against one another.
- Add deterministic multi-start optimization, boundary checks, covariance
  conditioning diagnostics, optional numerical Hessians, and recorded
  optimizer runs.
- Add covariance shrinkage toward a diagonal target for high-dimensional or
  poorly conditioned trait sets.
- Add standard model methods (`coef`, `fitted`, `residuals`, `logLik`, `nobs`,
  `vcov`, `predict`, `simulate`, and `confint`) plus `diagnose_l1ou()`.
- Add parametric-bootstrap comparison of diagonal versus full trait
  covariance, bootstrap shift co-selection summaries, and
  information-criterion model averaging across shift configurations.

# kfl1ou 2.1.0

- Add an opt-in, joint multivariate OU likelihood with a shared adaptation rate
  and an estimated positive-definite evolutionary trait covariance matrix.
  The full model supports trait-specific missing data, observation error,
  convergent-regime refitting, BIC model selection, and joint bootstrap
  simulation.
- Keep the historical block-diagonal, trait-specific-alpha likelihood as
  `trait.covariance = "diagonal"` for backward compatibility.
- Reject information-criterion penalties that have not been derived for the
  correlated multivariate model instead of applying them heuristically.

# kfl1ou 2.0.3

- Correct the likelihood for known tip-specific observation variances so that
  phylogenetic and observation variances are scaled separately.
- Refit convergent-regime models under their equality constraints and return
  constrained coefficients, fitted values, residuals, optima, variances, and
  likelihoods. Convergent fits now preserve the selected root model.
- Use the observed marginal covariance for multivariate GLS whitening and make
  the multivariate residual bootstrap support trait-specific missingness.
- Continue scanning non-monotone sparse solution paths after configurations
  that exceed `max.nShifts`.
- Make `alpha_upper_bound()` invariant to tip numbering and restore its
  documented minimum-external-branch definition.
- Make automatic tree repair opt-in and enforce the requested relative-change
  bound for every repair backend.
- Add regression tests, declared optional dependencies, CI, and explicit
  documentation of the statistical limitations of OU shift inference.
