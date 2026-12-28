# Fitness must be the slope of log population size on time

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

fit_sf <- quiet(lefko3::sf_create(sizes = c(1, 2, 3),
  stagenames = c("A", "B", "C"), repstatus = c(0, 1, 1), obsstatus = rep(1, 3),
  matstatus = c(1, 1, 1), immstatus = c(1, 0, 0), indataset = rep(1, 3),
  binhalfwidth = rep(0.5, 3)))

fit_supp <- quiet(lefko3::supplemental(stage3 = "A", stage2 = "rep",
  multiplier = 1, type = 3, stageframe = fit_sf, historical = FALSE))

fit_vrm <- lefko3::vrm_import(years = 2004:2005, dist.fec = "poisson")
fit_vrm$vrm_frame$surv[1:2] <- c(0.5, 0.1)
fit_vrm$vrm_frame$sizea[1:2] <- c(0.2, 0.2)
fit_vrm$vrm_frame$obs[1] <- 1
fit_vrm$vrm_frame$repst[1] <- 0.5
fit_vrm$vrm_frame$fec[1] <- -1

run_fitness <- function(values, vrm = fit_vrm, ...) {
  ta <- quiet(trait_axis(fit_sf, stagebased = TRUE, agebased = FALSE,
    historical = FALSE, surv_dev = values))
  quiet(invade3(axis = ta, vrm = vrm, format = 3, stageframe = fit_sf,
    supplement = fit_supp, years = 2004, ...))
}

test_that("fitness is the slope of log N, and equals log lambda", {
  x <- run_fitness(c(0, 1), entry_time = c(0, 5), times = 60,
    fitness_times = 20, var_per_run = 2)
  fit <- cbind(x$fitness$fitness_variant1, x$fitness$fitness_variant2)
  
  for (i in seq_len(nrow(fit))) {
    for (j in 1:2) {
      N <- x$N_out[[1]][j, 42:61, i]
      expect_equal(fit[i, j], unname(coef(lm(log(N) ~ seq_along(N)))[2]))
      # No density dependence, so growth is exponential
      expect_equal(fit[i, j], log(N[20] / N[19]), tolerance = 1e-6)
    }
  }
})

test_that("extinct variants have fitness of -Inf and can be plotted", {
  # Single individuals are lost when rounding down
  x <- run_fitness(c(-3, -2, -1), entry_time = c(0, 5), times = 20,
    fitness_times = 5, var_per_run = 2, integeronly = TRUE, trait_optima = TRUE)
  expect_true(all(x$N_out[[1]][2, 21, ] == 0))
  expect_true(all(x$fitness$fitness_variant2 == -Inf))
  expect_equal(length(x$optim$ESS_values$surv_dev), 0)
  
  # Some invaders persist, and others are extinct
  y <- run_fitness(c(-3, 0, 2), entry_time = c(0, 5), times = 20,
    fitness_times = 5, var_per_run = 2, trait_optima = TRUE)
  y$fitness$fitness_variant2[y$fitness$variant2 == 1] <- -Inf
  y$optim$fitness$fitness_variant2_e995[1] <- -Inf
  
  pdf(NULL)
  on.exit(dev.off())
  for (z in list(x, y)) {
    expect_error(quiet(plot(z)), NA)
    expect_error(quiet(plot(z, pip = TRUE, filled = FALSE)), NA)
    expect_error(quiet(plot(z, pip = FALSE, elast = TRUE)), NA)
    expect_output(summary(z))
  }
})

test_that("rounding to zero leaves all but negligible fitness values intact", {
  slow_vrm <- fit_vrm
  slow_vrm$vrm_frame$surv[1:2] <- c(2, 0.5)
  slow_vrm$vrm_frame$fec[1] <- 0.5
  args <- list(values = c(-0.5, 0, 0.5), vrm = slow_vrm,
    entry_time = c(0, 5), times = 60, fitness_times = 20, var_per_run = 2)
  x <- do.call(run_fitness, c(args, zap_min = TRUE))$fitness
  y <- do.call(run_fitness, c(args, zap_min = FALSE))$fitness
  
  # Must include values between -1 and 1, which must not be treated as integers
  expect_true(any(abs(y$fitness_variant2) < 1 & abs(y$fitness_variant2) > 0.01))
  expect_equal(x$fitness_variant1, y$fitness_variant1)
  expect_equal(x$fitness_variant2, y$fitness_variant2)
})