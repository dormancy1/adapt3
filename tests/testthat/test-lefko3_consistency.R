# Projections must match annual matrices built with package lefko3, multiplied
# in chronological order

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

small_sf <- function() {
  quiet(lefko3::sf_create(sizes = c(1, 2, 3), stagenames = c("A", "B", "C"),
    repstatus = c(0, 1, 1), obsstatus = rep(1, 3), matstatus = c(0, 1, 1),
    immstatus = c(1, 0, 0), indataset = rep(1, 3), binhalfwidth = rep(0.5, 3)))
}

# Each annual matrix is recognizable by its values
annual_mats <- function(n) lapply(seq_len(n), function(i) {
  matrix(c(0.1, 0.5, 0.1, 0.2, 0.3, 0.4, 0.6, 0.1, 0.7), 3) * (0.8 + 0.03 * i) +
    diag(3) * 0.2 * (i %% 3)
})

mpm_from <- function(mats, pop = 1, patch = 1, year = seq_along(mats)) {
  quiet(lefko3::create_lM(mats, small_sf(), historical = FALSE, poporder = pop,
    patchorder = patch, yearorder = year))
}

multiply <- function(mats, times, start = rep(1, nrow(mats[[1]]))) {
  n <- matrix(start, ncol = 1)
  for (i in seq_len(times)) {
    n <- cbind(n, as.matrix(mats[[(i - 1) %% length(mats) + 1]]) %*% n[, i])
  }
  unname(n)
}

invade_N <- function(axis_stages, sf, times, ...) {
  ta <- quiet(trait_axis(stageframe = sf, stage3 = rep(axis_stages[1], 2),
    stage2 = rep(axis_stages[2], 2), multiplier = c(1, 1), type = c(1, 1)))
  quiet(invade3(axis = ta, times = times, var_per_run = 1, fitness_times = 2,
    entry_time = 0, ...))
}

test_that("annual matrices are used in chronological order", {
  for (n in c(2, 13, 14, 17, 40)) {
    mats <- annual_mats(n)
    m <- mpm_from(mats)
    p <- quiet(project3(mpms = list(m), times = n + 2))
    expect_equal(p$structure[[1]][[1]], multiply(mats, n + 2), info = n)
    
    i <- invade_N(c("B", "A"), small_sf(), n + 2, mpm = m)
    expect_equal(i$N_out[[1]][1, , 1], colSums(multiply(mats, n + 2)), info = n)
  }
})

test_that("year weights are applied to the correct years", {
  mats <- annual_mats(17)
  weights <- c(0, 1, rep(0, 15))
  p <- quiet(project3(mpms = list(mpm_from(mats)), times = 10, stochastic = TRUE,
    tweights = list(weights)))
  expect_equal(p$structure[[1]][[1]], multiply(mats[2], 10))
})

test_that("populations with the same patch name are not mixed", {
  mats <- annual_mats(6)
  m <- mpm_from(mats, pop = rep(c("p", "q"), each = 3), year = rep(1:3, 2))
  expect_warning(p <- project3(mpms = list(m), times = 6), "several populations")
  expect_equal(p$structure[[1]][[1]], multiply(mats[1:3], 6))
  expect_equal(as.character(p$labels$pop), "p")
  
  i <- invade_N(c("B", "A"), small_sf(), 6, mpm = m)
  expect_equal(i$N_out[[1]][1, , 1], colSums(multiply(mats[1:3], 6)))
})

# Imported vital rate models
cyp_sf <- function(groups = 0:2) {
  sf <- lefko3::sf_create(sizes = c(0, 0, 0, 0, 0, 0, 1, 2.5, 4.5, 8, 17.5),
    stagenames = c("SD", "P1", "P2", "P3", "SL", "D", "XSm", "Sm", "Md", "Lg",
      "XLg"),
    repstatus = c(0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1),
    obsstatus = c(0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1),
    matstatus = c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1),
    immstatus = c(0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0),
    propstatus = c(1, rep(0, 10)), indataset = c(rep(0, 5), rep(1, 6)),
    binhalfwidth = c(0, 0, 0, 0, 0, 0.5, 0.5, 1, 1, 2.5, 7))
  sf$group <- rep(groups, c(6, 2, 3))
  sf
}

cyp_supp <- function(sf) {
  quiet(lefko3::supplemental(stage3 = c("SD", "P1", "P2", "P3", "SL", "D", "XSm",
      "Sm", "SD", "P1"),
    stage2 = c("SD", "SD", "P1", "P2", "P3", "SL", "SL", "SL", "rep", "rep"),
    eststage3 = c(NA, NA, NA, NA, NA, "D", "XSm", "Sm", NA, NA),
    eststage2 = c(NA, NA, NA, NA, NA, "XSm", "XSm", "XSm", NA, NA),
    givenrate = c(0.10, 0.20, 0.20, 0.20, 0.25, NA, NA, NA, NA, NA),
    multiplier = c(NA, NA, NA, NA, NA, NA, NA, NA, 0.5, 0.5),
    type = c(1, 1, 1, 1, 1, 1, 1, 1, 3, 3), stageframe = sf, historical = FALSE))
}

cyp_vrm <- function(patches = 1, groups = 0:2, zi = TRUE, ...) {
  v <- lefko3::vrm_import(years = 2004:2006, patches = patches, groups = groups,
    zi = zi, dist.fec = "poisson", use.juv = TRUE, ...)
  v$vrm_frame$surv[1:2] <- c(0.5, 0.1)
  v$vrm_frame$sizea[1:2] <- c(2, 0.6)
  v$vrm_frame$fec[1:2] <- c(0.3, 0.05)
  for (i in c("obs", "sizeb", "sizec", "repst", "jsurv", "jobs", "jsizea",
      "jsizeb", "jsizec", "jrepst", "jmatst")) v$vrm_frame[[i]][1] <- 1
  v$st_frame[3] <- 2
  v$year_frame$surv <- c(0, -0.5, 0.8)
  v
}

# Compares projections to matrices made with flefko2(). Arguments for flefko2()
# are given in ref, and those for project3() and invade3() in args.
expect_vrm_match <- function(v, sf = cyp_sf(), ref = list(), args = list(),
  mats_used = NULL, info = NULL, times = 7) {
  
  m <- quiet(do.call(lefko3::flefko2, c(list(stageframe = sf, modelsuite = v,
    supplement = cyp_supp(sf), reduce = FALSE), ref)))
  mats <- if (is.null(mats_used)) m$A else m$A[mats_used]
  truth <- multiply(mats, times)
  
  for (force_fb in c(FALSE, TRUE)) {
    p <- quiet(do.call(project3, c(list(vrms = list(v), stageframes = list(sf),
      supplements = list(cyp_supp(sf)), times = times, force_fb = force_fb),
      args)))
    expect_equal(p$structure[[1]][[1]], truth, tolerance = 1e-6,
      info = paste(info, "project3, force_fb =", force_fb))
  }
  i <- do.call(invade_N, c(list(c("Sm", "Md"), sf, times, vrm = v,
    stageframe = sf, supplement = cyp_supp(sf)), args))
  expect_equal(i$N_out[[1]][1, , 1], colSums(truth), tolerance = 1e-6,
    info = paste(info, "invade3"))
}

test_that("all forms of vrm_import() objects can be projected", {
  covs <- list(cat.indcova = c("u", "v"), cat.indcovb = c("u", "v"),
    cat.indcovc = c("u", "v"))
  for (zi in c(TRUE, FALSE)) for (interactions in c(TRUE, FALSE)) {
    for (used_covs in list(list(), covs[1], covs)) {
      v <- do.call(cyp_vrm, c(list(zi = zi, interactions = interactions),
        used_covs))
      expect_vrm_match(v, info = paste("zi", zi, "interactions", interactions,
        "categorical covariates", length(used_covs)))
    }
  }
})

test_that("zero-inflation terms in vrm_import() objects are used", {
  v <- cyp_vrm()
  v$vrm_frame$fec_zi[1:2] <- c(1, -0.2)
  expect_vrm_match(v, info = "fixed terms")
  v <- cyp_vrm()
  v$group2_frame$fec_zi <- c(0, 0.8, -0.8)
  expect_vrm_match(v, info = "group terms")
  v <- cyp_vrm()
  v$year_frame$fec_zi <- c(0.5, -0.5, 0)
  expect_vrm_match(v, info = "year terms")
})

test_that("stage group coefficients are matched by group number", {
  for (g in list(0:2, 1:3, c(0, 5, 9), c(1, 2, 12), c(2, 0, 1))) {
    v <- cyp_vrm(groups = g)
    v$group2_frame$surv <- c(0.2, 0.7, -0.4)
    v$group2_frame$fec <- c(0.1, -0.7, 0.3)
    expect_vrm_match(v, cyp_sf(g), info = toString(g))
  }
})

test_that("patches are matched by exact name", {
  for (patches in list(c("1", "10"), c("10", "1", "101"), c("XY", "X"))) {
    v <- cyp_vrm(patches = patches)
    v$patch_frame$surv <- c(-0.6, 0.6, 0.2)[seq_along(patches)]
    for (k in patches) {
      # Matrices are ordered by patch, and then by year
      expect_vrm_match(v, args = list(patches = k),
        mats_used = (match(k, patches) - 1) * 3 + 1:3, info = paste(toString(patches), "using", k))
    }
  }
})

test_that("subsets of years are cycled correctly", {
  expect_vrm_match(cyp_vrm(), args = list(years = c("2004", "2005")),
    mats_used = 1:2)
})

ind_values <- function(x) data.frame(a = x, b = 0, c = 0)

test_that("all covariate values are used", {
  v <- cyp_vrm()
  v$vrm_frame$fec[v$vrm_frame$main_effect_1 == "indcova2"] <- 0.4
  x <- c(0.2, 0.9, 1.6)
  expect_vrm_match(v, ref = list(inda = x), args = list(ind_terms = ind_values(x)))
})

project_covs <- function(effect, force_fb, times, ...) {
  v <- cyp_vrm()
  v$vrm_frame$fec[v$vrm_frame$main_effect_1 == effect] <- 0.4
  quiet(project3(vrms = list(v), stageframes = list(cyp_sf()),
    supplements = list(cyp_supp(cyp_sf())), times = times, force_fb = force_fb,
    ind_terms = ind_values(c(0.2, 0.9, 1.6)), ...))
}

test_that("covariates in time t-1 are the same with and without force_fb", {
  expect_equal(project_covs("indcova1", FALSE, 8)$N_out,
    project_covs("indcova1", TRUE, 8)$N_out)
})

test_that("deterministic replicates are identical", {
  p <- project_covs("indcova2", TRUE, 4, nreps = 3)
  expect_equal(p$N_out[[2]], p$N_out[[1]])
  expect_equal(p$N_out[[3]], p$N_out[[1]])
  
  v <- cyp_vrm()
  v$vrm_frame$fec[v$vrm_frame$main_effect_1 == "indcova2"] <- 0.4
  i <- invade_N(c("Sm", "Md"), cyp_sf(), 4, vrm = v, stageframe = cyp_sf(),
    supplement = cyp_supp(cyp_sf()), nreps = 3,
    ind_terms = ind_values(c(0.2, 0.9, 1.6)))
  expect_equal(i$N_out[[3]], i$N_out[[1]])
})

test_that("annual covariate terms lead to a warning", {
  run <- function(v) project3(vrms = list(v), stageframes = list(cyp_sf()),
    supplements = list(cyp_supp(cyp_sf())), times = 2)
  v <- cyp_vrm()
  expect_no_warning(run(v))
  v$vrm_frame$surv[v$vrm_frame$main_effect_1 == "annucovb1"] <- 0.1
  expect_warning(run(v), "Annual covariate")
})

test_that("function-based Leslie MPMs match those made with fleslie()", {
  v <- cyp_vrm()
  v$vrm_frame$surv[c(1, 2, 10)] <- c(1, 0, 0.1)
  v$vrm_frame$fec[c(1, 2, 10)] <- c(-1, 0, 0.2)
  m <- quiet(lefko3::fleslie(modelsuite = v, start_age = 1, last_age = 4,
    fecage_min = 2))
  for (force_fb in c(FALSE, TRUE)) {
    p <- quiet(project3(vrms = list(v), stageframes = list(NULL), format = 5,
      firstage = 1, finalage = 4, fecage_min = 2, cont = TRUE, times = 7,
      force_fb = force_fb))
    expect_equal(p$structure[[1]][[1]], multiply(m$A, 7), tolerance = 1e-6)
  }
})

test_that("late entrants start with the matrix for their time step", {
  mats <- annual_mats(5)
  late <- function(m, entry, times) {
    cbind(matrix(0, nrow(m[[1]]), entry),
      multiply(m[(entry + seq_along(m) - 1) %% length(m) + 1], times - entry))
  }
  m <- mpm_from(mats)
  p <- quiet(project3(mpms = list(m, m), times = 9, entry_time = c(0, 2)))
  expect_equal(p$structure[[1]][[1]], multiply(mats, 9))
  expect_equal(p$structure[[1]][[2]], late(mats, 2, 9))
  
  # Function-based, with covariates changing in time
  v <- cyp_vrm()
  v$vrm_frame$fec[v$vrm_frame$main_effect_1 == "indcova2"] <- 0.4
  x <- c(0.2, 0.9, 1.6)
  fb <- quiet(lefko3::flefko2(stageframe = cyp_sf(), modelsuite = v,
    supplement = cyp_supp(cyp_sf()), reduce = FALSE, inda = x))$A
  for (force_fb in c(FALSE, TRUE)) for (entry in c(1, 2, 4)) {
    p <- quiet(project3(vrms = list(v, v), stageframes = list(cyp_sf(), cyp_sf()),
      supplements = list(cyp_supp(cyp_sf()), cyp_supp(cyp_sf())), times = 8,
      ind_terms = list(ind_values(x), ind_values(x)), entry_time = c(0, entry),
      force_fb = force_fb))
    expect_equal(p$structure[[1]][[1]], multiply(fb, 8), tolerance = 1e-6)
    expect_equal(p$structure[[1]][[2]], late(fb, entry, 8), tolerance = 1e-6,
      info = paste("force_fb", force_fb, "entry", entry))
  }
  
  axis <- function(sf, s) quiet(trait_axis(stageframe = sf, stage3 = rep(s[1], 2),
    stage2 = rep(s[2], 2), multiplier = c(1, 1), type = c(1, 1)))
  i <- quiet(invade3(axis = axis(small_sf(), c("B", "A")), mpm = m, times = 9,
    var_per_run = 2, fitness_times = 2, entry_time = c(0, 2)))
  expect_equal(i$N_out[[1]][2, , 1], colSums(late(mats, 2, 9)))
  i <- quiet(invade3(axis = axis(cyp_sf(), c("Sm", "Md")), vrm = v,
    stageframe = cyp_sf(), supplement = cyp_supp(cyp_sf()), times = 8,
    var_per_run = 2, fitness_times = 2, entry_time = c(0, 2),
    ind_terms = ind_values(x)))
  expect_equal(i$N_out[[1]][2, , 1], colSums(late(fb, 2, 8)), tolerance = 1e-6)
})
