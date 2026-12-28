# adapt3 2.0.9.9000 (20XX-XX-XX)

## USER-VISIBLE CHANGES

* Function invade3() now estimates fitness as the slope of log population size
  against time, making it a true estimate of the dominant Lyapunov exponent. The
  slope of untransformed population size was used previously. Fitness values
  will differ from those of previous versions in all analyses, though their signs
  should differ only rarely, mostly in stochastic simulations. Variants extinct
  at the end of a simulation now have a fitness of -Inf.

* Functions project3() and invade3() now yield a warning if vrm_input objects
  include annual covariate terms, which are not supported and are ignored.

* Functions project3() and invade3() now yield a warning if the chosen patch
  occurs in several populations.

## BUG FIXES

* Fitness is no longer rounded to 0 on ARM-based Linux systems. There, all fitness
  values between -1 and 1, and the -Inf fitness of extinct variants, were treated
  as integers and reported as 0 under zap_min = TRUE. The same problem affected
  comparisons of fitness in searches for ESS values.

* Setting substoch = 2 in functions project3() and invade3() now limits density
  dependent survival such that total survival from each stage is no more than
  1.0. Previously, density dependent survival elements were set to 0 whenever
  that total was exceeded. Fecundity is no longer included in the total.

* Density dependence in fecundity now operates in age-by-stage MPMs in functions
  project3() and invade3(). Previously, it was applied to offspring of the wrong
  age, and so generally had no effect.

* Function project3() no longer fails with fb_sparse = TRUE when matrices are
  developed prior to projection.

* ESS values estimated by function invade3() with trait_optima = TRUE now agree
  with pairwise invasibility plots in function-based analyses. Previously, trait
  values were added twice to vital rate models in elasticity analyses, placing
  sign changes in elasticity fitness at about half of the correct trait value.
  The search for the ESS was then conducted between the wrong variants.

* Trait values are no longer added twice in all function-based runs of function
  invade3() in which argument dev_terms is used.

* Elasticity analyses of traits with values including or spanning 0 now use the
  same difference between resident and invader at all trait values. Previously,
  resident and invader were identical at 0, making 0 appear to be an ESS.

* The search for ESS values now works when fitness declines with the trait, no
  longer gets stuck at the edge of the search area while reporting convergence, and
  always reports the test point with fitness closest to 0.

* Function invade3() no longer stops with errors when trait_optima = TRUE and
  an ESS must be searched for, or when no ESS can be found.

* Functions project3() and invade3() now use annual matrices in the correct order.
  Previously, the order depended on the C++ library used to compile the package.
  On Linux, projections with 14 or more annual matrices used them in the wrong
  order, and applied year weights given in tweights to the wrong years.

* Populations sharing the same patch name are no longer mixed in projections.

* All objects created with vrm_import() can now be used. Previously, most led to
  errors.

* Stage group coefficients are now assigned correctly when stage groups are not
  numbered consecutively from 0, or are not given in order.

* Patches are now matched by exact name in function-based projections.

* Function project3() now uses all values in ind_terms, and only the years given
  in argument years, when matrices are developed prior to projection.

* Values of ind_terms, dev_terms, and sp_density are now matched to time steps.
  Previously, each replicate continued from the last values used in the previous
  replicate, and trait optimization in invade3() could skip values.

* MPMs entering a deterministic projection after time 0 now start with the annual
  matrix and covariates for that time step in all cases. Previously, function
  project3() started with the first annual matrix, unless force_fb = TRUE.

# adapt3 2.0.9 (2026-06-07)

## USER-VISIBLE CHANGES

* Citation updated.

* More unit tests for function-based projections added.

## BUG FIXES

* Fixed bug leading to loss of offset values in supplements passed to function
  batch_project3() when projecting function-based MPMs.
  
* Fixed fatal error occurring with function-based Leslie MPMs when using
  supplements.
  
* Unit test bugs fixed.

# adapt3 2.0.8 (2026-02-12)

## BUG FIXES

* Cleared up potential memory leak in function-based application of project3().

# adapt3 2.0.7 (2026-02-12)

## NEW FEATURES

* A benchmark option has been added to functions project3(), invade3(), and
  batch_project3().

* Unit tests added.

## BUG FIXES

* Processing of age-related parameters in batch projection of Leslie MPMs fixed.

* Processing of supplements in batch_project3() no longer leads to an occasional
  memory leak.

# adapt3 2.0.0 (2026-02-09)

## NEW FEATURES

* Trait axes now include individual covariate values that can be used to create
  variants.
  
* Density dependence through the additive limit and absolute limit functions has
  been added to projection and invasion functions.
  
* Equivalence frames and density frames can now be added per annual matrix.
  
* Community projections with projection3() can now handle post-processing of
  pre-existing MPMs with argument `supplemental`.
  
* Function `batch_project3()` now runs batches of community projections using
  vectors of alterations input as matrix element offsets, given rate changes,
  and multipliers.
  
* Function `summary.adaptProjBatch()` now summarizes batch community
  projections.
  
* Function `project3()` now includes aggregate density in the output.

* Function `summary.adaptProj()` now also outputs mean final population sizes
  for each MPM across replicates.
  
* Function `plot.adaptInv()` now processes the first variable trait in the trait
  axis as the source of axis labels by default to PIPs, and to the x axis in
  elasticity plots.
  
## USER-VISIBLE CHANGES

* The output list structure for function project3() has changed, with item
  `comm_out` renamed to `structure`, and with its own structure changing such
  that the top-level list refers to replicates, and the lower-level list refers
  to input MPMs.

## BUGS FIXED

* Projection via vrm_input with deviance terms now no longer crashes.

* Function project3() no longer always incorporates the current MPMs start
  vector as the vector at time 0, but instead incorporates it only as the
  correct start time.
  
* Corrected issue resulting in Leslie-format function-based MPMs yielding
  matrices full of NAs if the format vector is missing.
  
* Fixed fatal error in project3() occurring when the number of MPMs entered is
  smaller than the times projected using unequal stage weights across MPMs.
  
* Fixed bug that led function `summary.adaptProj()` to acknowledge only a single
  replicate.

# adapt3 1.0.2 (2025-08-27)

## NEW FEATURES

* ESS trait value optimization now handled via Golden section Nelder-Mead
  search algorithm.
  
* Standard error bootstrapping example added to invasibility analysis vignette.

## USER-VISIBLE CHANGES

* Corrections to documentation.

* Corrected default axis labels in function plot.adaptInv().

## BUGS FIXED

* Corrected optimization trait axis calculations in cases where traits span both
  positive and negative values.

* Corrected ESS trait value calculations in cases where traits span both
  positive and negative values.

* Function plot.adaptInv() now correctly labels axes with user-supplied values.

* Function summary.adaptInv() now gives the correct number of variants tested.

# adapt3 1.0.1 (2025-07-11)

## USER-VISIBLE CHANGES

* Corrections to documentation.

# adapt3 1.0.0 (2025-07-10)

## NEW FEATURES

* New community projection vignette.

## USER-VISIBLE CHANGES

* Corrected help files for certain functions.

# adapt3 0.9.9 (2025-07-08)

## USER-VISIBLE CHANGES

* Invasibility analysis vignette fully created.

## BUGS FIXED

* Function invade3() now correctly subsets converged trait optima rows.

# adapt 0.9.8 (2025-07-07)

## NEW FEATURES

* Functions plot.adaptInv() and summary.adaptInv() created to plot and
  summarize invasibility analyses, respectively.

# adapt3 0.9.7 (2025-07-05)

## NEW FEATURES

* Functions plot.adaptProj() and summary.adaptProj() created to plot and
  summarize community projections, respectively.

* ESS optimization routine enabled for function invade3().

* New invasibility analysis vignette added.

* Threshold values for 0s created for function invade3().

# adapt3 0.9.6 (2025-04-12)

## NEW FEATURES

* Function invade3() added to run invasibility analyses.

* Function plot.adaptInv() created to plot the results of pairwise invasibility
  analyses.

* Functions ta_skeletion() and trait_axis() created to develop quick trait axis
  data frames.

# adapt3 0.9.5 (2025-03-09)

## NEW FEATURES

* Full project3() function developed. First full pre-invasion version.

## USER-VISIBLE CHANGES

* Updated error messages.

# adapt3 0.9.3 (2025-02-19)

## USER-VISIBLE CHANGES

* Underlying functions adapted to newest LefkoUtils.

# adapt3 0.9.2 (2024-05-12)

## NEW FEATURES

* Function project3() split up to allow creation of main invasion functions.

# adapt3 0.9.1 (2024-05-02)

## NEW FEATURES

* Cypripedium parviflorum dataset added.

# adapt3 0.9 (2024-04-28)

## NEW FEATURES

* First development version. Core function addyn_proj() function and
  accessory function equiv_input() developed.


