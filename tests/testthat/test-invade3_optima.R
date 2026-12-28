# Elasticity analysis and ESS searches must use the same trait values as the main
# invasibility analysis

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

opt_sf <- quiet(lefko3::sf_create(sizes = c(1, 2, 3),
  stagenames = c("A", "B", "C"), repstatus = c(0, 1, 1), obsstatus = rep(1, 3),
  matstatus = c(1, 1, 1), immstatus = c(1, 0, 0), indataset = rep(1, 3),
  binhalfwidth = rep(0.5, 3)))

opt_supp <- quiet(lefko3::supplemental(stage3 = "A", stage2 = "rep",
  multiplier = 1, type = 3, stageframe = opt_sf, historical = FALSE))

opt_vrm <- lefko3::vrm_import(years = 2004:2005, dist.fec = "poisson")
opt_vrm$vrm_frame$surv[1:2] <- c(0.5, 0.1)
opt_vrm$vrm_frame$sizea[1:2] <- c(0.2, 0.2)
opt_vrm$vrm_frame$obs[1] <- 1
opt_vrm$vrm_frame$repst[1] <- 0.5
opt_vrm$vrm_frame$fec[1] <- -1

run_optima <- function(values, ...) {
  ta <- quiet(trait_axis(opt_sf, stagebased = TRUE, agebased = FALSE,
    historical = FALSE, surv_dev = values))
  quiet(invade3(axis = ta, vrm = opt_vrm, format = 3, stageframe = opt_sf,
    supplement = opt_supp, years = 2004, entry_time = c(0, 5), times = 10,
    fitness_times = 4, var_per_run = 2, ...))
}

test_that("trait values are applied once in elasticity analysis", {
  values <- c(0.5, 1, 1.5)
  x <- run_optima(values, trait_optima = TRUE)
  x_995 <- run_optima(values * 0.995)
  
  # Run i of elasticity analysis has variant i as resident
  resident <- match(1:3, x$fitness$variant1)
  invader <- match(1:3, x_995$fitness$variant2)
  for (i in 1:3) {
    expect_equal(x$optim$N_elas_out[[1]][1, 1:5, i],
      x$N_out[[1]][1, 1:5, resident[i]])
    expect_equal(x$optim$N_elas_out[[1]][2, 6:11, i],
      x_995$N_out[[1]][2, 6:11, invader[i]])
  }
  expect_false(isTRUE(all.equal(x$N_out[[1]][1, , resident[1]],
    x$N_out[[1]][1, , resident[2]])))
})

test_that("trait values are applied once when dev_terms is used", {
  a <- run_optima(c(0.5, 1))
  b <- run_optima(c(0.5, 1), dev_terms = as.data.frame(matrix(0, 1, 17)))
  expect_equal(b$N_out, a$N_out)
})

test_that("zero is not mistaken for an ESS", {
  x <- run_optima(c(-1, 0, 1), trait_optima = TRUE)
  fit <- x$optim$fitness$fitness_variant2_e995
  expect_true(all(fit < 0))
  expect_equal(length(x$optim$ESS_values$surv_dev), 0)
  
  # Residents and invaders both start with 1 individual, at times 0 and 5
  N <- x$optim$N_elas_out[[1]][, , 2]
  expect_gt(N[1, 6] - N[2, 11], 1e-6)
})