# Mehmet Taha Eser / EserPsychometrics; independent likelihood reference.
ordinal_profile_fixture <- function() {
  design <- expand.grid(x = 0:1, a = 0:1, b = 0:1)
  eta <- .6 * design$x
  sigma <- exp(.35 * design$a - .25 * design$b)
  cumulative <- cbind(0, plogis((-.8 - eta) / sigma),
                       plogis((.9 - eta) / sigma), 1)
  probabilities <- cumulative[, -1] - cumulative[, -4]
  d <- design[rep(seq_len(nrow(design)), each = 3), ]
  d$y <- ordered(rep(1:3, nrow(design)))
  counts <- round(200 * probabilities)
  counts[counts < 1] <- 1
  d$w <- as.vector(t(counts))
  rownames(d) <- NULL
  d
}
# Independent cumulative-logit likelihood, with ordered thresholds by construction.
ordinal_reference_nll <- function(q, d) {
  alpha <- c(q[1], q[1] + exp(q[2]))
  eta <- q[3] * d$x
  sigma <- exp(q[4] * d$a + q[5] * d$b)
  cuts <- c(-Inf, alpha, Inf)
  y <- as.integer(d$y)
  probability <- plogis((cuts[y + 1] - eta) / sigma) -
    plogis((cuts[y] - eta) / sigma)
  if (any(!is.finite(probability)) || any(probability <= 0)) return(1e100)
  -sum(d$w * log(probability))
}
ordinal_reference_start <- function(f) {
  c(f$alpha[1], log(diff(f$alpha)), f$beta, f$zeta)
}

ordinal_reference_gradient <- function(q, d) {
  gap <- exp(q[2])
  cuts <- c(-Inf, q[1], q[1] + gap, Inf)
  y <- as.integer(d$y)
  eta <- q[3] * d$x
  sigma <- exp(q[4] * d$a + q[5] * d$b)
  upper <- (cuts[y + 1] - eta) / sigma
  lower <- (cuts[y] - eta) / sigma
  fu <- dlogis(upper)
  fl <- dlogis(lower)
  probability <- plogis(upper) - plogis(lower)
  upper_product <- lower_product <- numeric(length(y))
  upper_product[is.finite(upper)] <-
    upper[is.finite(upper)] * fu[is.finite(upper)]
  lower_product[is.finite(lower)] <-
    lower[is.finite(lower)] * fl[is.finite(lower)]
  scale_derivative <- lower_product - upper_product
  derivative <- cbind((fu - fl) / sigma,
    gap * ((y == 2) * fu - (y == 3) * fl) / sigma,
    d$x * (fl - fu) / sigma,
    d$a * scale_derivative, d$b * scale_derivative)
  -colSums(derivative * (d$w / probability))
}

ordinal_reference_profile <- function(f, d, fixed, value) {
  q <- ordinal_reference_start(f)
  index <- 3L + fixed
  q[index] <- value
  objective <- function(free) {
    p <- q
    p[-index] <- free
    ordinal_reference_nll(p, d)
  }
  gradient_free <- function(free) {
    p <- q
    p[-index] <- free
    ordinal_reference_gradient(p, d)[-index]
  }
  opt <- optim(q[-index], objective, gradient_free, method = "BFGS",
               control = list(maxit = 1000, reltol = 1e-12))
  stopifnot(opt$convergence == 0L)
  gradient <- numDeriv::grad(objective, opt$par)
  stopifnot(max(abs(gradient)) < 2e-4)
  stopifnot(min(eigen(numDeriv::hessian(objective, opt$par),
                      symmetric = TRUE)$values) > 0)
  opt$value
}

test_that("independent likelihood recovers the unconstrained scale fit", {
  d <- ordinal_profile_fixture()
  f <- clm(y ~ x, scale = ~ a + b, data = d, weights = w)
  expect_lt(max(abs(f$gradient)), 1e-5)
  expect_gt(min(eigen(f$Hessian, symmetric = TRUE)$values), 0)
  q <- ordinal_reference_start(f)
  for (point in list(q, q + c(.02, -.03, .04, -.02, .03))) {
    expect_equal(ordinal_reference_gradient(point, d),
                 numDeriv::grad(ordinal_reference_nll, point, d = d),
                 tolerance = 1e-6)
  }
  reference_fit <- nlminb(q, ordinal_reference_nll,
                          gradient = ordinal_reference_gradient,
                          d = d, control = list(rel.tol = 1e-12))
  expect_equal(reference_fit$convergence, 0L)
  expect_equal(reference_fit$objective, -as.numeric(logLik(f)),
               tolerance = 1e-8)
})

# Separate test cases preserve reversed-order evidence if selection 2 errors.
for (selection in list(1:2, 1, 2, 2:1, "b")) {
  test_that(paste("scale profile matches independent likelihood for",
                  paste(selection, collapse = ",")), {
    d <- ordinal_profile_fixture()
    f <- clm(y ~ x, scale = ~ a + b, data = d, weights = w)
    full <- profile(f, which.beta = integer(), which.zeta = 1:2,
                    alpha = .1, nsteps = 3, max.steps = 10, step.warn = 0)
    prof <- if (identical(selection, 1:2)) full else
      profile(f, which.beta = integer(), which.zeta = selection,
              alpha = .1, nsteps = 3, max.steps = 10, step.warn = 0)
    requested <- if (is.character(selection))
      match(selection, names(f$zeta)) else selection
    expect_named(prof, paste0("sca.", names(f$zeta)[requested]))
    for (name in names(prof)) {
      expect_equal(prof[[name]], full[[name]], tolerance = 1e-8)
      index <- match(sub("^sca[.]", "", name), names(f$zeta))
      points <- prof[[name]]
      reference <- vapply(seq_len(nrow(points)), function(i) {
        ordinal_reference_profile(f, d, index, points$par.vals[i, name])
      }, numeric(1))
      expected <- 2 * (reference + as.numeric(logLik(f)))
      expect_equal(points$lroot^2, expected, tolerance = 1e-6)
      value <- points$par.vals[, name]
      expect_equal(unname(sign(points$lroot)),
                   unname(-sign(value - f$zeta[index])))
      reported <- apply(points$par.vals, 1, function(p) {
        q <- c(p[1], log(p[2] - p[1]), p[3:5])
        ordinal_reference_nll(q, d)
      })
      cat("REFERENCE", paste(selection, collapse = ","), name,
          "points", nrow(points), "max_LR_error",
          max(abs(points$lroot^2 - expected)), "max_NLL_error",
          max(abs(unname(reported) - unname(reference))), "\n")
      expect_equal(unname(reported), unname(reference), tolerance = 1e-7)
    }
  })
}
