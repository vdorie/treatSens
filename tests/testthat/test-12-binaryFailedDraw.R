context("treatSens draws of U that fail")

set.seed(1)
nObs <- 150
age <- rnorm(nObs)
binData <- data.frame(Y = NA_real_, Z = rbinom(nObs, 1, pnorm(age)), age = age)
binData$Y <- age + binData$Z + rnorm(nObs)

## The draws of U that find the range of the grid must work, so the sampler
## is made to fail once the range is found, in the draws of the grid itself.
failAfterRange <- function(name, envir = parent.frame())
{
  failing <- FALSE
  calc.range <- treatSens:::calc.range
  real <- get(name, envir = asNamespace("treatSens"))
  testthat::local_mocked_bindings(
    calc.range = function(...) {
      out <- calc.range(...)
      failing <<- TRUE
      out
    },
    .package = "treatSens", .env = envir)
  mocked <- list(function(...) if (failing) stop("forced failure") else real(...))
  names(mocked) <- name
  do.call(testthat::local_mocked_bindings, c(mocked, list(.package = "treatSens", .env = envir)))
}

test_that("a draw of U that fails is NA with a warning, not an error", {
  failAfterRange("contYbinaryZU")
  expect_warning(fit <- treatSens(Y ~ Z + age, trt.family = binomial(link = "probit"), data = binData,
                                  nsim = 2, grid.dim = c(2, 2), seed = 3),
                 "8 of 8 draws of U failed")
  expect_true(all(is.na(fit$tau)))
  expect_equal(dim(fit$tau), c(2, 2, 2))
})

test_that("a draw of U that fails without covariates is NA with a warning", {
  failAfterRange("contYbinaryZU.noX")
  expect_warning(fit <- treatSens(Y ~ Z, trt.family = binomial(link = "probit"), data = binData,
                                  nsim = 2, grid.dim = c(2, 2), seed = 3),
                 "draws of U failed")
  expect_true(all(is.na(fit$tau)))
})

test_that("a draw of U that fails under a continuous treatment is NA with the same warning", {
  set.seed(2)
  contX <- rnorm(nObs)
  contData <- data.frame(Z = rnorm(nObs, contX), X1 = contX)
  contData$Y <- rnorm(nObs, contX + .25 * contData$Z)
  failAfterRange("contYZU")
  expect_warning(fit <- treatSens(Y ~ Z + X1, data = contData, nsim = 2, grid.dim = c(2, 2), seed = 3),
                 "8 of 8 draws of U failed")
  expect_true(all(is.na(fit$tau)))
})
