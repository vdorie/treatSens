context("treatSens seeded parallel runs")

## The foreach workers are separate processes, so set.seed in the main process
## does not reach them: each task is given its own stream and sets it when it
## starts. The serial path takes the same streams, so these tests pin that two
## identical calls agree exactly at any core count, serial included. The last tests pin that a parallel call,
## however it ends, stops its workers and leaves a sequential foreach backend.

rngStreams <- treatSens:::rngStreams
withRNGStream <- treatSens:::withRNGStream

## the parallel runs start socket clusters and, for the foreach code, need the
## installed package on the workers
skipUnlessCluster <- function()
{
  skip_on_cran()
  skip_if_not_installed("parallel")
  skip_if_not_installed("foreach")
  skip_if_not_installed("doParallel")
}

## the generator's kind and state, restored by the caller of this function
restoreRNG <- function(kind) suppressWarnings(do.call(RNGkind, as.list(kind)))

## runs expr with the cluster treatSens starts cut to one worker; a result that
## does not change with the worker count does not depend on how tasks are scheduled
withOneWorker <- function(expr)
{
  makeCluster <- parallel::makeCluster
  local_mocked_bindings(makeCluster = function(spec, ...) makeCluster(1L, ...), .package = "parallel")
  expr
}

set.seed(1)
nObs <- 150
age <- rnorm(nObs)
binData <- data.frame(Y = NA_real_, Z = rbinom(nObs, 1, pnorm(age)), age = age)
binData$Y <- age + binData$Z + rnorm(nObs)

set.seed(2)
nObs <- 100
contX <- matrix(rnorm(3 * nObs), nObs, 3)
contData <- data.frame(Z = rnorm(nObs, contX %*% c(.5, -.5, .2)), X1 = contX[,1], X2 = contX[,2], X3 = contX[,3])
contData$Y <- rnorm(nObs, contX %*% c(.5, 1, -1) + .25 * contData$Z, 2)

set.seed(3)
nObs <- 60
group <- rep(1:6, each = 10)
mlmX <- matrix(rnorm(3 * nObs), nObs, 3)
mlmData <- data.frame(Z = rnorm(nObs) + rep(rnorm(6), each = 10) + mlmX[,1], X1 = mlmX[,1], X2 = mlmX[,2], X3 = mlmX[,3], g = group)
mlmData$Y <- rnorm(nObs) + rep(rnorm(6), each = 10) + .25 * mlmData$Z

set.seed(11)
nObs <- 40
group <- rep(1:4, each = 10)
X1 <- rnorm(nObs)
X2 <- rnorm(nObs)
U <- rbinom(nObs, 1, .5)
Z <- rbinom(nObs, 1, pnorm(.5 * X1 - .25 * X2 + rep(rnorm(4, sd = .5), each = 10) + .5 * (U - .5)))
Y <- rnorm(nObs) + rep(rnorm(4, sd = .5), each = 10) + .5 * X1 + .25 * Z + .5 * (U - .5)
binMLMData <- data.frame(Y = Y, Z = Z, X1 = X1, X2 = X2, g = group)

fitBinary <- function(...)
  treatSens(Y ~ Z + age, trt.family = binomial(link = "probit"), data = binData, nsim = 3, grid.dim = c(3, 2), ...)
fitContinuous <- function(...)
  treatSens(Y ~ Z + X1 + X2 + X3, data = contData, nsim = 3, grid.dim = c(3, 2), standardize = FALSE, ...)
fitMLM <- function(...)
  suppressWarnings(treatSens.MLM(Y ~ Z + X1 + X2 + X3 + (1 | g), data = mlmData, grid.dim = c(2, 2), nsim = 2,
                                 standardize = FALSE, zero.loc = "full", ...))

## the singular-fit notes of lme4 are messages
fitBinaryMLM <- function(...)
  suppressMessages(suppressWarnings(
    treatSens.MLM(Y ~ Z + X1 + X2 + (1 | g), data = binMLMData, trt.family = binomial(link = "probit"),
                  grid.dim = c(2, 2), nsim = 1, iter.j = 1, standardize = FALSE, zero.loc = "full", ...)))

test_that("rngStreams depends on the seed alone and leaves the caller's generator as it was", {
  oldKind <- RNGkind()
  on.exit(restoreRNG(oldKind))

  RNGkind("Wichmann-Hill")
  set.seed(5)
  before <- .Random.seed
  first <- rngStreams(10L, 4L)
  expect_identical(.Random.seed, before)
  expect_identical(RNGkind()[1L], "Wichmann-Hill")

  RNGkind("Mersenne-Twister", "Box-Muller")
  set.seed(6)
  expect_identical(rngStreams(10L, 4L), first)
  expect_identical(RNGkind()[1:2], c("Mersenne-Twister", "Box-Muller"))

  ## the sample kind is part of a stream too, so it is fixed
  suppressWarnings(RNGkind(sample.kind = "Rounding"))
  expect_identical(rngStreams(10L, 4L), first)
  ## L'Ecuyer-CMRG, Inversion and Rejection; R-devel adds a binomial kind above
  expect_identical(first[[1L]][1L] %% 100000L, 10407L)

  ## so is the binomial kind, where R has one
  if (length(RNGkind()) > 3L) {
    suppressWarnings(RNGkind(binom.kind = "Buggy BTPE"))
    expect_identical(rngStreams(10L, 4L), first)
    expect_identical(RNGkind()[4L], "Buggy BTPE")
  }

  expect_length(first, 4L)
  expect_false(anyDuplicated(first) > 0L)
  expect_false(identical(rngStreams(11L, 1L)[[1L]], first[[1L]]))
  expect_length(rngStreams(10L, 0L), 0L)
})

test_that("the stream helpers leave a generator with no state as they found it, kinds included", {
  oldKind <- RNGkind()
  on.exit(restoreRNG(oldKind))

  suppressWarnings(RNGkind("Wichmann-Hill", "Box-Muller", "Rounding"))
  if (length(RNGkind()) > 3L) suppressWarnings(RNGkind(binom.kind = "Buggy BTPE"))
  kinds <- RNGkind()
  rm(".Random.seed", envir = globalenv())
  streams <- rngStreams(10L, 2L)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  expect_identical(RNGkind(), kinds)

  withRNGStream(streams[[1L]], rnorm(2L))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  expect_identical(RNGkind(), kinds)
})

test_that("withRNGStream draws from its stream and leaves the process's own generator as it was", {
  oldKind <- RNGkind()
  on.exit(restoreRNG(oldKind))

  streams <- rngStreams(1L, 2L)
  RNGkind("Wichmann-Hill")
  set.seed(7)
  before <- .Random.seed
  a <- withRNGStream(streams[[1L]], c(rnorm(3L), rbinom(3L, 1L, 0.5)))
  b <- withRNGStream(streams[[1L]], c(rnorm(3L), rbinom(3L, 1L, 0.5)))
  other <- withRNGStream(streams[[2L]], c(rnorm(3L), rbinom(3L, 1L, 0.5)))
  expect_identical(a, b)
  expect_false(identical(a, other))
  expect_identical(.Random.seed, before)
  expect_identical(RNGkind()[1L], "Wichmann-Hill")
})

test_that("treatSens without cores gives the draws of the per-cell streams", {
  ## recorded from a run on two cores, as hexadecimal floats so they are exact
  expected <- as.numeric(c("0x1.02089f74c3581p-1", "0x1.4db67b158b024p+0", "0x1.02089f74c3581p-1",
                           "0x1.14a8cb59ad50ep-2", "0x1.02089f74c3581p-1", "-0x1.7b0f92fd62361p-3",
                           "0x1.02089f74c3581p-1", "0x1.6acdec47626cp+0", "0x1.02089f74c3581p-1",
                           "0x1.8ced9f9bd0c88p-2", "0x1.02089f74c3581p-1", "-0x1.42217f53f2653p-2",
                           "0x1.02089f74c3581p-1", "0x1.59795d2a00b6ap+0", "0x1.02089f74c3581p-1",
                           "0x1.8dc75ed9d7676p-2", "0x1.02089f74c3581p-1", "-0x1.e77ed43cbaa63p-3"))
  fit <- fitBinary(core = NULL)
  expect_identical(fitBinary(core = NULL)$tau, fit$tau)

  ## the draws are the same everywhere, but the glm fits that follow them can
  ## differ in the last bits between platforms, so the digits compared are cut
  ## there; the exact values are compared on the build they were recorded on, and not
  ## on CRAN's machines, whose BLAS may not be the reference one
  expect_identical(signif(as.vector(fit$tau), 9L), signif(expected, 9L))
  skip_on_cran()
  skip_if_not(grepl("^aarch64-apple-darwin", R.version$platform), "exact values were recorded on arm64 macOS")
  expect_identical(as.vector(fit$tau), expected)
})

test_that("a serial run leaves the caller's generator as the parallel one does", {
  oldKind <- RNGkind()
  on.exit(restoreRNG(oldKind))
  RNGkind("Wichmann-Hill")
  fitBinary(core = NULL)
  after <- .Random.seed
  expect_identical(RNGkind()[1L], "Wichmann-Hill")
  ## the generator is as the work before the grid left it: a second run starts from the same state
  fitBinary(core = NULL)
  expect_identical(.Random.seed, after)
})

test_that("serial and parallel runs give the same numbers, for every kind of fit", {
  skipUnlessCluster()
  skip_if_not(packageVersion("testthat") >= "3.2.0")
  oldKind <- RNGkind()
  on.exit(restoreRNG(oldKind))

  same <- function(fit, ...) {
    parallel <- fit(core = 2)
    expect_true(all(is.finite(parallel$tau)))
    expect_identical(fit(core = NULL)[c("tau", "se.tau")], parallel[c("tau", "se.tau")])
    expect_identical(fit(core = 1)[c("tau", "se.tau")], parallel[c("tau", "se.tau")])
  }
  same(fitBinary)
  same(fitContinuous)
  same(fitMLM)
  same(fitBinaryMLM)
})

test_that("one core is the serial run, as the documentation says", {
  skip_if_not(packageVersion("testthat") >= "3.2.0")

  local_mocked_bindings(makeCluster = function(...) stop("a cluster was started"), .package = "parallel")
  expect_identical(fitBinary(core = 1)$tau, fitBinary(core = NULL)$tau)
  expect_identical(fitMLM(core = 1)$tau, fitMLM(core = NULL)$tau)
})

expectSamplerRuns <- function(cy, cz, offset, g = binMLMData$g)
{
  x <- as.matrix(binMLMData[, c("X1", "X2")])
  out <- suppressMessages(treatSens:::contYbinaryZU.mlm(binMLMData$Y, binMLMData$Z, x, cy, cz, 0.5, iter.j = 1L,
                                                        weights = NULL, offset = offset, p = NULL, g = g))
  expect_true(all(out$U %in% 0:1))
  expect_length(out$U, nObs)
  expect_true(all(out$p >= 0 & out$p <= 1))
}

test_that("the binary-U multilevel sampler runs when a sensitivity parameter is zero", {
  ## each parameter alone, in both ways of fitting the models
  for (offset in c(TRUE, FALSE)) {
    expectSamplerRuns(0, 0.5, offset)
    expectSamplerRuns(0.5, 0, offset)
  }
})

test_that("the binary-U multilevel sampler runs with a group of one and several covariates", {
  singleton <- binMLMData$g
  singleton[nObs] <- 5L
  expectSamplerRuns(0.5, 0.5, TRUE, singleton)
})

test_that("treatSens.MLM with a binary treatment fits every grid cell, those with a zero sensitivity parameter included", {
  fit <- fitBinaryMLM(core = NULL)
  expect_true(any(as.numeric(dimnames(fit$tau)[[1L]]) == 0))
  expect_true(any(as.numeric(dimnames(fit$tau)[[2L]]) == 0))
  expect_true(all(is.finite(fit$tau)))
  expect_true(all(is.finite(fit$se.tau)))
})

test_that("treatSens.MLM fits without the offset, for a continuous and a binary U", {
  fit <- fitMLM(core = NULL, offset = FALSE)
  expect_true(all(is.finite(fit$se.spy)))
  expect_true(all(is.finite(fit$sp.y)))

  ## the one standard error per cell is the last diagonal element of the coefficients' covariance
  fit <- fitBinaryMLM(core = NULL, offset = FALSE, spy.range = c(0.3, 0.8), spz.range = c(0.3, 0.8))
  expect_true(all(is.finite(fit$tau)))
  expect_true(all(is.finite(fit$se.spy)))
})

## fit.treatSens.mlm for one cell of binMLMData, as treatSens.MLM calls it, which holds the
## treatment as doubles while the sampler returns integers
binaryCell <- function(zetaY = 0.5, zetaZ = 0.5, offset = TRUE)
{
  z <- as.numeric(binMLMData$Z)
  control.fit <- list(resp.family = gaussian, trt.family = binomial(link = "probit"), trt.level = "indiv",
                      U.model = "binomial", standardize = FALSE, weights = NULL, iter.j = 1L, offset = offset,
                      p = NULL, g = binMLMData$g)
  X <- as.matrix(binMLMData[, c("X1", "X2")])
  list(z = z, X = X, control.fit = control.fit,
       fit = function() treatSens:::fit.treatSens.mlm("coef", binMLMData$Y, z, NULL, NULL, X, NULL, zetaY, zetaZ,
                                                      1, 1, 0.5, control.fit))
}

## a mocked function that runs the scripted steps in turn: a character step is an error with that
## message, anything else is the value returned
scripted <- function(steps, counter)
{
  function(...) {
    counter$n <- counter$n + 1L
    step <- steps[[counter$n]]
    if (is.character(step)) stop(step)
    step
  }
}

test_that("treatSens.MLM without the offset reports the standard error of the confounder's coefficient, not its variance", {
  skip_if_not(packageVersion("testthat") >= "3.2.0")

  ## the model's own standard error for a given U, from the summary of the gls fit
  u <- rep(0:1, length.out = nrow(binMLMData))
  d <- data.frame(Y = binMLMData$Y, Z = as.numeric(binMLMData$Z), X1 = binMLMData$X1, X2 = binMLMData$X2,
                  U = u, g = binMLMData$g)
  fitted <- nlme::gls(Y ~ Z + X1 + X2 + U, data = d, correlation = nlme::corCompSymm(form = ~1 | g))
  se <- summary(fitted)$tTable["U", "Std.Error"]
  expect_true(se < 1)  # a variance below one would sit below its standard error: the pin tells them apart

  cell <- binaryCell(0, 0, offset = FALSE)
  out <- suppressMessages(suppressWarnings(
    treatSens:::fit.treatSens.mlm.u(binMLMData$Y, cell$z, cell$X, NULL, u, 0, 0, cell$control.fit)))
  expect_equal(unname(out$zeta.y), unname(coef(fitted)["U"]))
  expect_equal(out$zy.se, se)

  ## and the tables of print() built from the draws: the same draw in every cell and run has no
  ## spread between draws, so the printed standard error is the model's
  local_mocked_bindings(contYbinaryZU.mlm = function(...) list(U = u, p = rep(0.5, nrow(binMLMData))),
                        .package = "treatSens")
  fit <- suppressMessages(suppressWarnings(
    treatSens.MLM(Y ~ Z + X1 + X2 + (1 | g), data = binMLMData, trt.family = binomial(link = "probit"),
                  grid.dim = c(2, 2), nsim = 2, iter.j = 1, standardize = FALSE, offset = FALSE,
                  spy.range = c(0.3, 0.8), spz.range = c(0.3, 0.8), core = NULL)))
  expect_equal(as.vector(fit$se.spy), rep(se, 8L))
  shown <- capture.output(print(fit, digits = 6))
  rows <- shown[seq(grep("^Standard error of zeta.y", shown) + 2L, length.out = 2L)]
  printed <- as.numeric(unlist(lapply(strsplit(trimws(rows), " +"), `[`, -1L)))
  expect_equal(printed, rep(round(se, 6L), 4L))
})

test_that("treatSens.MLM reports the standard error of the treatment effect without confounding, as documented, not its variance", {
  ## the model's own standard error, from the summary of the gls fit, with and without covariates
  for (covariates in c(TRUE, FALSE)) {
    formula <- if (covariates) Y ~ Z + X1 + X2 + X3 else Y ~ Z
    null <- nlme::gls(formula, data = mlmData, correlation = nlme::corCompSymm(form = ~1 | g))
    fit <- suppressMessages(suppressWarnings(
      treatSens.MLM(update(formula, . ~ . + (1 | g)), data = mlmData, grid.dim = c(2, 2), nsim = 2,
                    standardize = FALSE, zero.loc = "full", core = NULL)))
    expect_equal(fit$se.tau0, summary(null)$tTable["Z", "Std.Error"])
    expect_equal(unname(fit$tau0), unname(coef(null)["Z"]))
  }
})

test_that("a degenerate draw of the binary-U sampler is drawn again", {
  skip_if_not(packageVersion("testthat") >= "3.2.0")

  cell <- binaryCell()
  z <- cell$z
  valid <- as.integer(z)
  valid[1:2] <- 1L - valid[1:2]
  expect_true(length(unique(valid)) > 1L)

  ## a U equal to the treatment or its complement, as the integers the sampler returns, or constant
  draws <- list(as.integer(z), rep(1L, nObs), as.integer(1 - z), valid)
  counter <- new.env()
  counter$n <- 0L
  fitted <- NULL
  local_mocked_bindings(contYbinaryZU.mlm = function(...) {
                          counter$n <- counter$n + 1L
                          list(U = draws[[counter$n]], p = rep(0.5, nObs))
                        },
                        fit.treatSens.mlm.u = function(Y, Z, X, W, U, zetaY, zetaZ, control.fit) {
                          fitted <<- U
                          list(sens.coef = 0)
                        },
                        .package = "treatSens")
  cell$fit()
  expect_identical(counter$n, 4L)
  expect_identical(fitted, valid)

  ## a sampler that only ever gives a constant U gives up with missing values
  counter$n <- 0L
  draws <- rep(list(rep(1L, nObs)), 5001L)
  expect_true(is.na(cell$fit()$sens.coef))
  expect_identical(counter$n, 5001L)
})

test_that("an error of the binary-U sampler or of the models fit with its draw is drawn again", {
  skip_if_not(packageVersion("testthat") >= "3.2.0")

  cell <- binaryCell()
  valid <- as.integer(cell$z)
  valid[1:2] <- 1L - valid[1:2]
  draw <- list(U = valid, p = rep(0.5, nObs))

  ## the sampler fails on a few draws, as glmer does when it does not converge
  samplerCalls <- new.env()
  samplerCalls$n <- 0L
  local_mocked_bindings(contYbinaryZU.mlm = scripted(list("a", "b", "c", draw), samplerCalls),
                        fit.treatSens.mlm.u = function(...) list(sens.coef = 0),
                        .package = "treatSens")
  expect_identical(cell$fit()$sens.coef, 0)
  expect_identical(samplerCalls$n, 4L)

  ## so do the models fit with a draw
  fitCalls <- new.env()
  fitCalls$n <- 0L
  samplerCalls$n <- 0L
  local_mocked_bindings(contYbinaryZU.mlm = function(...) { samplerCalls$n <- samplerCalls$n + 1L; draw },
                        fit.treatSens.mlm.u = scripted(list("x", "y", list(sens.coef = 1)), fitCalls),
                        .package = "treatSens")
  expect_identical(cell$fit()$sens.coef, 1)
  expect_identical(fitCalls$n, 3L)
  expect_identical(samplerCalls$n, 3L)

  ## a run of failures one short of the bound, broken by a degenerate draw, starts the count over
  nFail <- treatSens:::maxDrawFailures - 1L
  steps <- c(rep(list("a"), nFail), list(list(U = rep(1L, nObs), p = rep(0.5, nObs))), rep(list("a"), nFail), list(draw))
  samplerCalls$n <- 0L
  local_mocked_bindings(contYbinaryZU.mlm = scripted(steps, samplerCalls),
                        fit.treatSens.mlm.u = function(...) list(sens.coef = 0),
                        .package = "treatSens")
  expect_identical(cell$fit()$sens.coef, 0)
  expect_identical(samplerCalls$n, length(steps))
})

test_that("a draw that fails the bound in a row is NA, with a warning naming the cell and the last error", {
  skip_if_not(packageVersion("testthat") >= "3.2.0")

  bound <- treatSens:::maxDrawFailures
  expect_true(bound >= 20L && bound <= 50L)
  cell <- binaryCell()
  valid <- as.integer(cell$z)
  valid[1:2] <- 1L - valid[1:2]

  calls <- new.env()
  calls$n <- 0L
  local_mocked_bindings(contYbinaryZU.mlm = function(...) {
                          calls$n <- calls$n + 1L
                          stop("sampler failed")
                        },
                        .package = "treatSens")
  fit <- cell$fit()
  expect_true(is.na(fit$sens.coef))
  expect_match(fit$failure, "sampler failed")
  expect_identical(calls$n, bound)

  ## from the public function: every draw is NA, the run finishes, and one warning names the
  ## first five of the six cells with their counts, and the last error
  calls$n <- 0L
  warnings <- character()
  fit <- withCallingHandlers(
    suppressMessages(treatSens.MLM(Y ~ Z + X1 + X2 + (1 | g), data = binMLMData, trt.family = binomial(link = "probit"),
                                   grid.dim = c(2, 2), nsim = 2, iter.j = 1, standardize = FALSE, zero.loc = "full",
                                   core = NULL)),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_true(all(is.na(fit$tau)))
  nDraws <- length(fit$tau)
  expect_identical(nDraws, 12L)
  expect_identical(calls$n, bound * nDraws)
  failed <- grep("times in a row and are NA", warnings, value = TRUE)
  expect_length(failed, 1L)
  expect_match(failed, "in 6 grid cells: zeta.y = [^;]*, zeta.z = [^;]* [(]2 of 2[)]; ")
  expect_match(failed, "; and 1 more. The last error: sampler failed", fixed = TRUE)
  expect_length(gregexpr("zeta.y = ", failed, fixed = TRUE)[[1L]], 5L)

  ## the models fit with the draws, when no draw can be fit
  calls$n <- 0L
  local_mocked_bindings(contYbinaryZU.mlm = function(...) list(U = valid, p = rep(0.5, nObs)),
                        fit.treatSens.mlm.u = function(...) {
                          calls$n <- calls$n + 1L
                          stop("model failed")
                        },
                        .package = "treatSens")
  fit <- cell$fit()
  expect_true(is.na(fit$sens.coef))
  expect_match(fit$failure, "model failed")
  expect_identical(calls$n, bound)
})

test_that("failed draws are warned for once, with the cells, their counts and the last error", {
  ## cells are fit from the last (h = ngrid) to the first
  warn <- function(failures, grid.dim, nsim, zetaY, zetaZ)
    treatSens:::warnFailedDraws(failures, prod(grid.dim), grid.dim, zetaY, zetaZ, nsim)
  expect_warning(warn(list(c(NA, NA), c(NA, "boom")), c(2L, 1L), 2L, 0.25, c(1, 2)),
                 "NA in 1 grid cell: zeta.y = 0.25, zeta.z = 2 (1 of 2). The last error: boom", fixed = TRUE)
  expect_silent(warn(list(c(NA_character_, NA_character_)), c(1L, 1L), 2L, 0, 0))

  ## more than five cells: the first five, then the number left, and the error of the last cell fit
  failures <- lapply(1:7, function(i) c(NA, paste("error", i)))
  w <- tryCatch(warn(failures, c(7L, 1L), 2L, 0.5, 1:7), warning = conditionMessage)
  expect_match(w, "NA in 7 grid cells: ", fixed = TRUE)
  expect_match(w, "zeta.z = 1 (1 of 2); zeta.y = 0.5, zeta.z = 2 (1 of 2); zeta.y = 0.5, zeta.z = 3 (1 of 2); zeta.y = 0.5, zeta.z = 4 (1 of 2); zeta.y = 0.5, zeta.z = 5 (1 of 2); and 2 more. The last error: error 7",
               fixed = TRUE)
})

test_that("the treatment model failing on a draw is drawn again, with the draws it failed on", {
  skip_if_not(packageVersion("testthat") >= "3.2.0")

  ## recorded from treatSens.MLM on binMLMData without the offset over a grid of c(4, 3) (seed 8): at
  ## these Us glmer stops with "Downdated VtV is not positive definite" and "PIRLS loop resulted in NaN value"
  failing <- list("1010010001000100011100000100000101001000", "1010010001010101010101100110001110011000")
  failing <- lapply(failing, function(u) as.integer(strsplit(u, "")[[1L]]))
  draws <- c(failing, list(rep(0:1, 20L)))
  cell <- binaryCell(0, -2.214164672498927, offset = FALSE)
  calls <- new.env()
  calls$n <- 0L
  local_mocked_bindings(contYbinaryZU.mlm = function(...) {
                          calls$n <- calls$n + 1L
                          list(U = draws[[calls$n]], p = rep(0.5, nObs))
                        },
                        .package = "treatSens")
  fit <- suppressMessages(suppressWarnings(cell$fit()))
  expect_true(is.finite(fit$sens.coef))
  expect_true(is.finite(fit$zy.se))
  expect_true(calls$n <= length(draws))
})

test_that("a cell is fit where the sampler's glmer fails on a draw, at the shape of a reported failure", {
  skip_if_not(packageVersion("testthat") >= "3.2.0")

  ## 40 groups of 4 with three covariates and a binary treatment: at a treatment coefficient of -2
  ## glmer in the sampler does not converge on some of the draws (3 to 16 percent of them at 60 groups)
  nG <- 40L
  set.seed(7)
  n <- nG * 4L
  g <- rep(seq_len(nG), each = 4L)
  x <- matrix(rnorm(3L * n), n, 3L)
  u <- rbinom(n, 1L, 0.5)
  z <- as.numeric(rbinom(n, 1L, pnorm(x %*% c(.75, -.5, .25) + 0.5 * (u - .5) + rep(rnorm(nG, sd = .7), each = 4L))))
  y <- as.vector(rnorm(n, x %*% c(.5, 1, -1.5) + 0.5 * u + .25 * z, 2) + rep(rnorm(nG), each = 4L))
  control.fit <- list(resp.family = gaussian, trt.family = binomial(link = "probit"), trt.level = "indiv",
                      U.model = "binomial", standardize = FALSE, weights = NULL, iter.j = 1L, offset = TRUE,
                      p = NULL, g = g)
  ## the first draw of each of these seeds fails in this build
  for (seed in c(2L, 7L, 16L)) {
    set.seed(seed)
    fit <- suppressMessages(suppressWarnings(
      treatSens:::fit.treatSens.mlm("coef", y, z, NULL, NULL, x, NULL, 0.5, -2, 1, 1, 0.5, control.fit)))
    expect_true(is.finite(fit$sens.coef))
  }
})

test_that("treatSens with a binary U reproduces under a seed on two cores", {
  skipUnlessCluster()
  skip_if_not(packageVersion("testthat") >= "3.2.0")
  oldKind <- RNGkind()
  on.exit(restoreRNG(oldKind))

  first <- fitBinary(core = 2)
  expect_true(all(is.finite(first$tau)))
  expect_identical(fitBinary(core = 2)$tau, first$tau)
  expect_identical(fitBinary(core = 2)$se.tau, first$se.tau)
  expect_identical(withOneWorker(fitBinary(core = 2))$tau, first$tau)

  ## the streams come from the seed alone: the caller's generator neither
  ## changes them nor is left changed
  RNGkind("Wichmann-Hill")
  expect_identical(fitBinary(core = 2)$tau, first$tau)
  expect_identical(RNGkind()[1L], "Wichmann-Hill")

  expect_false(identical(fitBinary(core = 2, seed = 5)$tau, first$tau))
})

test_that("treatSens with a continuous U reproduces under a seed on two cores", {
  skipUnlessCluster()
  skip_if_not(packageVersion("testthat") >= "3.2.0")

  first <- fitContinuous(core = 2)
  expect_true(all(is.finite(first$tau)))
  expect_identical(fitContinuous(core = 2)$tau, first$tau)
  expect_identical(fitContinuous(core = 2)$sp.z, first$sp.z)
  expect_identical(withOneWorker(fitContinuous(core = 2))$tau, first$tau)
})

test_that("treatSens.MLM reproduces under a seed on two cores", {
  skipUnlessCluster()
  skip_if_not(packageVersion("testthat") >= "3.2.0")

  first <- fitMLM(core = 2)
  expect_true(all(is.finite(first$tau)))
  expect_identical(fitMLM(core = 2)$tau, first$tau)
  expect_identical(withOneWorker(fitMLM(core = 2))$tau, first$tau)
})

test_that("treatSens.MLM with a binary U reproduces under a seed on two cores", {
  skipUnlessCluster()

  first <- fitBinaryMLM(core = 2)
  expect_true(all(is.finite(first$tau)))
  expect_identical(fitBinaryMLM(core = 2)$tau, first$tau)
})

test_that("treatSens.BART gives the same grid under a seed at any thread count and on either worker route", {
  ## the bart treatment model puts the null fit's chains on threads too
  fitBART <- function(nthreads, seed = 1234)
    treatSens.BART(Y ~ Z + age, trt.model = bart(ntree = 10), data = binData, nsim = 3, nburn = 1,
                   spy.range = c(0, 2), spz.range = c(-2, 2), grid.dim = c(2, 2),
                   standardize = FALSE, nthreads = nthreads, seed = seed)
  draws <- c("tau", "se.tau", "tau0")
  first <- fitBART(1)
  expect_gte(dim(first$tau)[2L], 2L)
  expect_true(all(is.finite(first$tau)))
  expect_identical(fitBART(1)[draws], first[draws])
  expect_false(identical(fitBART(1, seed = 5)$tau, first$tau))

  ## Windows runs two workers as a socket cluster, kept out of routine CRAN checks
  if (.Platform$OS.type != "windows")
    expect_identical(fitBART(2)[draws], first[draws])

  skip_on_cran()
  skip_if_not(packageVersion("testthat") >= "3.2.0")
  local_mocked_bindings(useSocketCluster = function() TRUE, .package = "treatSens")
  expect_identical(fitBART(2)[draws], first[draws])
})

test_that("each zeta.z column of a BART grid takes the stream of its place, and the caller's generator after the call does not depend on nthreads", {
  oldKind <- RNGkind()
  on.exit(restoreRNG(oldKind))

  X <- matrix(binData$age)
  X.test <- cbind(X, 1 - binData$Z)
  control <- treatSens:::cibartControl(n.sim = 3L, n.burn.init = 2L, n.thin = 2L, n.thread = 1L)
  grid <- function(zetaZ) {
    set.seed(7)
    treatSens:::cibart(binData$Y, as.double(binData$Z), X, X.test, zetaY = c(0, 1), zetaZ = zetaZ, theta = 0.5,
                       est.type = "ATE", treatmentModel = "probitEM", control = control)$sens.coef
  }
  both <- grid(c(-1, 1))
  expect_identical(grid(c(-1, 0.5))[, , 1L], both[, , 1L])
  expect_identical(grid(c(0.25, 1))[, , 2L], both[, , 2L])
  same <- grid(c(-1, -1))
  expect_false(identical(same[, , 1L], same[, , 2L]))

  skip_on_os("windows")  # two workers there are a socket cluster, kept out of routine CRAN checks
  afterFit <- function(nthreads) {
    treatSens.BART(Y ~ Z + age, trt.model = probitEM, data = binData, nsim = 2, nburn = 1,
                   spy.range = c(0, 2), spz.range = c(-2, 2), grid.dim = c(2, 2),
                   standardize = FALSE, nthreads = nthreads)
    list(get(".Random.seed", envir = globalenv()), RNGkind())
  }
  expect_identical(afterFit(2), afterFit(1))
})

test_that("treatSens.BART reads the caller's generator state without finding it invalid", {
  oldKind <- RNGkind()
  on.exit(restoreRNG(oldKind))

  ## the sampler matches its generator to the kinds in .Random.seed[1], a code that carries the
  ## uniform and normal kinds in its low digits and, above them, the sample kind and, in R-devel, the
  ## binomial kind (R-devel's default state starts at 110403); only the first two are the sampler's
  ## to check, so no code that R itself accepts may be reported as invalid. The grid's columns run
  ## on L'Ecuyer-CMRG streams that pin the other kinds, whatever the caller's generator
  fitBART <- function()
    treatSens.BART(Y ~ Z + age, trt.model = probitEM, data = binData, nsim = 2, nburn = 1,
                   spy.range = c(0, 2), spz.range = c(-2, 2), grid.dim = c(2, 2),
                   standardize = FALSE, nthreads = 1)
  expectNoSeedWarning <- function()
  {
    seedWarnings <- character()
    fit <- withCallingHandlers(fitBART(), warning = function(w) {
      seedWarnings <<- c(seedWarnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    expect_true(all(is.finite(fit$tau)))
    expect_false(any(grepl("Random.seed", seedWarnings, fixed = TRUE)), info = RNGkind())
  }

  ## where R has a binomial kind, BTPE puts a digit above the sample kind's
  binomKinds <- if (length(RNGkind()) > 3L) c("BTPE", "Buggy BTPE") else NA
  for (binomKind in binomKinds) {
    if (!is.na(binomKind)) suppressWarnings(RNGkind(binom.kind = binomKind))
    expectNoSeedWarning()
    for (kinds in list(c("Wichmann-Hill", "Box-Muller"), c("Mersenne-Twister", "Inversion"), c("L'Ecuyer-CMRG", "Inversion"))) {
      suppressWarnings(RNGkind(kinds[1L], kinds[2L], "Rounding"))
      expectNoSeedWarning()
    }
    suppressWarnings(RNGkind("default", "default", "default"))
  }
})

## records the cluster a call starts, so a test can see whether it was stopped
recordCluster <- function(env = parent.frame())
{
  record <- new.env()
  makeCluster <- parallel::makeCluster
  local_mocked_bindings(makeCluster = function(...) {
                          record$cl <- makeCluster(...)
                          record$cl
                        },
                        .package = "parallel", .env = env)
  record
}

clusterAlive <- function(cl)
  !is.null(cl) && tryCatch({ parallel::clusterEvalQ(cl, NULL); TRUE }, error = function(e) FALSE)

expectSequentialBackend <- function()
{
  expect_identical(foreach::getDoParName(), "doSEQ")
  ## a registered but stopped cluster would fail here
  expect_identical(unlist(foreach::`%dopar%`(foreach::foreach(i = 1:2), i)), 1:2)
}

test_that("a parallel call that finishes stops its cluster and leaves a sequential foreach backend", {
  skipUnlessCluster()
  skip_if_not(packageVersion("testthat") >= "3.2.0")

  for (fit in list(fitBinary, fitMLM)) {
    record <- recordCluster()
    on.exit(if (clusterAlive(record$cl)) parallel::stopCluster(record$cl), add = TRUE)
    fit(core = 2)
    expect_s3_class(record$cl, "cluster")
    expect_false(clusterAlive(record$cl))
    expectSequentialBackend()
  }
})

test_that("a parallel call that fails after its cluster starts stops it and leaves a sequential foreach backend", {
  skipUnlessCluster()
  skip_if_not(packageVersion("testthat") >= "3.2.0")

  ## the streams are made after the cluster starts
  local_mocked_bindings(rngStreams = function(seed, n) stop("streams failed"), .package = "treatSens")
  for (fit in list(fitBinary, fitContinuous, fitMLM)) {
    record <- recordCluster()
    on.exit(if (clusterAlive(record$cl)) parallel::stopCluster(record$cl), add = TRUE)
    expect_error(fit(core = 2), "streams failed")
    expect_s3_class(record$cl, "cluster")
    expect_false(clusterAlive(record$cl))
    expectSequentialBackend()
  }
})

test_that("a parallel call whose workers fail stops its cluster and leaves a sequential foreach backend", {
  skipUnlessCluster()
  skip_if_not(packageVersion("testthat") >= "3.2.0")

  ## a stream no generator accepts: every task fails in its worker
  local_mocked_bindings(rngStreams = function(seed, n) rep(list(c(10407L, 1L)), n), .package = "treatSens")
  record <- recordCluster()
  on.exit(if (clusterAlive(record$cl)) parallel::stopCluster(record$cl), add = TRUE)
  expect_error(fitBinary(core = 2), "task 1 failed")
  expect_s3_class(record$cl, "cluster")
  expect_false(clusterAlive(record$cl))
  expectSequentialBackend()
})
