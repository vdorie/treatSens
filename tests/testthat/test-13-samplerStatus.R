context("a failure in the BART sampler")

## Every call the driver makes on a dbarts sampler returns a status; one that
## failed is an error. An interrupted run is in test-08-interrupt.R. The calls
## are reached through the driver itself, on samplers that refuse them.

set.seed(1125)
n <- 40
x <- matrix(rnorm(n * 2), n)
z <- as.double(rbinom(n, 1, pnorm(0.5 * x[, 1])))
y <- as.double(1 + x %*% c(1, -1) + 1.5 * z + rnorm(n))
x.test <- cbind(x, 1 - z)
control <- treatSens:::cibartControl(n.sim = 2L, n.burn.init = 2L, n.burn.cell = 1L,
                                     n.thin = 1L, n.thread = 1L)

outcomeSampler <- function(response = y, binary = FALSE)
  treatSens:::makeBartSampler(
    treatSens:::makeBartSpecs(cbind(x, z), response, x.test, binary, n.trees = 5L, n.thin = 1L,
                              n.sim = 2L, n.burn = 2L, leaf.prior = quote(normal(2.0))))
propensitySampler <- function()
  treatSens:::makeBartSampler(
    treatSens:::makeBartSpecs(x, z, NULL, TRUE, n.trees = 5L, n.thin = 1L, n.sim = 1L,
                              n.burn = 0L, leaf.prior = quote(normal(2.0))))
drive <- function(outcome = outcomeSampler(), propensity = NULL, zetaY = c(0, 1), zetaZ = 0.5) {
  model <- if (is.null(propensity)) treatSens:::probitEM() else treatSens:::bart()
  set.seed(22)
  .Call("treatSens_fitSensitivityAnalysis", y, z, x, x.test, zetaY, zetaZ, 0.5, "ATE", model,
        control, FALSE, outcome$getPointer(),
        treatSens:::samplerPointer(propensity), PACKAGE = "treatSens")
}
## a sampler whose next run its sweep hook ends with 'value'
hooked <- function(sampler, value) {
  .Call("treatSens_testSweepHook", sampler$getPointer(), value, PACKAGE = "treatSens")
  sampler
}

test_that("the driver runs on these samplers", {
  expect_equal(dim(drive()$sens.coef), c(2L, 2L, 1L))
  expect_equal(dim(drive(propensity = propensitySampler())$sens.coef), c(2L, 2L, 1L))
})

test_that("a failed run is an error", {
  expect_error(drive(hooked(outcomeSampler(), -1L)), "sweep hook")
  expect_error(drive(propensity = hooked(propensitySampler(), -1L)), "sweep hook")
})

test_that("a run stopped early is an error, its draws unused", {
  expect_error(drive(hooked(outcomeSampler(), 1L)), "stopped before it finished")
  expect_error(drive(propensity = hooked(propensitySampler(), 1L)), "stopped before it finished")
})

test_that("a refused value is an error", {
  ## a probit sampler has no residual standard deviation to set
  expect_error(drive(outcomeSampler(z, binary = TRUE)), "dbarts_sampler_setSigma")
  ## the second cell's response is not finite
  expect_error(drive(zetaY = c(0, Inf)), "dbarts_sampler_setResponse")
  ## nor is the propensity sampler's offset
  expect_error(drive(propensity = propensitySampler(), zetaZ = Inf), "dbarts_sampler_setOffset")
})
