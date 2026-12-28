# Density dependent projections compared against direct calculations in R

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

dd_sf <- quiet(lefko3::sf_create(sizes = c(0, 1, 2),
  stagenames = c("SD", "V", "FL"), repstatus = c(0, 0, 1),
  obsstatus = c(0, 1, 1), matstatus = c(0, 1, 1), immstatus = c(1, 0, 0),
  propstatus = c(1, 0, 0), indataset = c(0, 1, 1), binhalfwidth = rep(0.5, 3)))

# Projects with Ricker density dependence, given matrix cells to alter
direct_projection <- function(A, U, cells, alpha, beta, type, start, times) {
  output <- start
  for (i in seq_len(times)) {
    current <- A
    surv <- colSums(U)
    N <- sum(start)
    for (j in seq_len(nrow(cells))) {
      row <- cells[j, 1]
      col <- cells[j, 2]
      element <- current[row, col] * alpha * exp(-beta * N)
      if (type == 1) {
        others <- surv[col] - current[row, col]
        element <- min(element, max(1 - others, 0))
        surv[col] <- others + element
      }
      current[row, col] <- element
    }
    start <- as.vector(current %*% start)
    output <- cbind(output, start)
  }
  return(unname(output))
}

dd_ahstages <- cbind(stage_id = 1:3, as.data.frame(dd_sf))
dd_ahstages$alive <- 1
dd_ahstages$almostborn <- 0

make_mpm <- function(U, F, agestages) {
  mpm <- list(A = list(U + F), U = list(U), F = list(F), hstages = NA,
    agestages = agestages, ahstages = dd_ahstages, labels = data.frame(pop = 1,
      patch = 1, year2 = 1), dataqc = c(NA, NA))
  class(mpm) <- "lefkoMat"
  return(mpm)
}

sparse_mpm <- function(mpm) {
  for (i in c("A", "U", "F")) mpm[[i]][[1]] <- as(as(mpm[[i]][[1]],
    "generalMatrix"), "CsparseMatrix")
  return(mpm)
}

# Stage-based MPM, and age-by-stage MPM with 3 ages and survival at the last age
one_U <- matrix(c(0.1, 0.4, 0, 0, 0.5, 0.2, 0, 0.3, 0.4), 3)
one_F <- matrix(0, 3, 3)
one_F[1, 3] <- 20
stage_mpm <- make_mpm(one_U, one_F, NA)

ages <- rep(1:3, each = 3)
stages <- rep(c("SD", "V", "FL"), 3)
age_U <- age_F <- matrix(0, 9, 9)
for (i in 1:3) age_U[ages == min(i + 1, 3), ages == i] <- one_U
age_F[1, stages == "FL"] <- 20
age_mpm <- make_mpm(age_U, age_F, data.frame(stage_id = rep(1:3, 3),
  stage = stages, age = ages))

run_p3 <- function(density, times = 5, ...) {
  x <- quiet(project3(times = times, density = list(density), substoch = 2, ...))
  unname(x$structure[[1]][[1]])
}

test_that("fecundity density dependence acts on offspring in the first age", {
  fec_dd <- quiet(lefko3::density_input(age_mpm, stage3 = "SD", stage2 = "FL",
    alpha = 0.5, beta = 0.001, type = 2))
  expect_equal(fec_dd$age2, 1:3)
  expected <- direct_projection(age_U + age_F, age_U, cbind(1, c(3, 6, 9)), 0.5,
    0.001, 2, rep(1, 9), 5)
  ta <- quiet(trait_axis(stageframe = dd_sf, agebased = TRUE,
    stage3 = rep("V", 2), stage2 = rep("SD", 2), age3 = c(2, 2), age2 = c(1, 1),
    multiplier = c(1, 1), type = c(1, 1)))
  
  for (mpm in list(age_mpm, sparse_mpm(age_mpm))) {
    expect_equal(run_p3(fec_dd, mpms = list(mpm)), expected)
    x <- quiet(invade3(axis = ta, mpm = mpm, density = fec_dd, times = 5,
      var_per_run = 1, fitness_times = 2, entry_time = 0, substoch = 2))
    expect_equal(x$N_out[[1]][1, , 1], colSums(expected))
  }
})

test_that("substoch = 2 caps survival, excluding fecundity", {
  # Column FL has survival of 0.7 and fecundity of 20, and column V survival 0.7
  for (alpha in c(1.2, 2, 5)) {
    cap_dd <- quiet(lefko3::density_input(stage_mpm, stage3 = c("FL", "FL", "V"),
      stage2 = c("FL", "V", "V"), alpha = alpha, beta = 0.0001, type = 1))
    cells <- cbind(c(3, 3, 2), c(3, 2, 2))
    
    for (mult in c(1, 1.5)) {
      # Traits alter the element from V to FL
      U <- one_U
      U[3, 2] <- U[3, 2] * mult
      expected <- direct_projection(U + one_F, U, cells, alpha, 0.0001, 1,
        rep(1, 3), 5)
      ta <- quiet(trait_axis(stageframe = dd_sf, stage3 = rep("FL", 2),
        stage2 = rep("V", 2), multiplier = c(mult, mult), type = c(1, 1)))
      
      for (mpm in list(stage_mpm, sparse_mpm(stage_mpm))) {
        if (mult == 1) expect_equal(run_p3(cap_dd, mpms = list(mpm)), expected)
        x <- quiet(invade3(axis = ta, mpm = mpm, density = cap_dd, times = 5,
          var_per_run = 1, fitness_times = 2, entry_time = 0, substoch = 2))
        expect_equal(x$N_out[[1]][1, , 1], colSums(expected))
      }
    }
  }
})

test_that("substoch = 2 caps survival in function-based projections", {
  sf <- quiet(lefko3::sf_create(sizes = c(1, 2, 3), stagenames = c("A", "B", "C"),
    repstatus = c(0, 1, 1), obsstatus = rep(1, 3), matstatus = c(1, 1, 1),
    immstatus = c(1, 0, 0), indataset = rep(1, 3), binhalfwidth = rep(0.5, 3)))
  supp <- quiet(lefko3::supplemental(stage3 = "A", stage2 = "rep",
    multiplier = 1, type = 3, stageframe = sf, historical = FALSE))
  vrm <- lefko3::vrm_import(years = 2004:2005, dist.fec = "poisson")
  vrm$vrm_frame$surv[1:2] <- c(0.5, 0.1)
  vrm$vrm_frame$sizea[1:2] <- c(0.2, 0.2)
  vrm$vrm_frame$obs[1] <- 1
  vrm$vrm_frame$repst[1] <- 0.5
  vrm$vrm_frame$fec[1] <- 1
  
  mpm <- quiet(lefko3::flefko2(year = 2004, stageframe = sf, modelsuite = vrm,
    supplement = supp))
  A <- as.matrix(mpm$A[[1]])
  U <- as.matrix(mpm$U[[1]])
  dd <- quiet(lefko3::density_input(mpm, stage3 = c("B", "C"),
    stage2 = c("B", "C"), alpha = 20, beta = 0.0001, type = 1))
  expected <- direct_projection(A, U, cbind(2:3, 2:3), 20, 0.0001, 1,
    rep(1, 3), 5)
  uncapped <- direct_projection(A, U * 0, cbind(2:3, 2:3), 20, 0.0001, 2,
    rep(1, 3), 5)
  expect_false(isTRUE(all.equal(expected, uncapped)))
  
  ta <- quiet(trait_axis(sf, stagebased = TRUE, agebased = FALSE,
    historical = FALSE, surv_dev = c(0, 0)))
  for (sparse in c(FALSE, TRUE)) {
    # Matrices may be developed before projection, or at each time step
    for (force in c(FALSE, TRUE)) {
      expect_equal(run_p3(dd, vrms = list(vrm), stageframes = list(sf),
        supplements = list(supp), format = 3, years = list(2004),
        fb_sparse = sparse, force_fb = force), expected)
    }
    x <- quiet(invade3(axis = ta, vrm = vrm, format = 3, stageframe = sf,
      supplement = supp, years = 2004, density = dd, times = 5, var_per_run = 1,
      fitness_times = 2, entry_time = 0, substoch = 2, fb_sparse = sparse))
    expect_equal(x$N_out[[1]][1, , 1], colSums(expected))
  }
})
