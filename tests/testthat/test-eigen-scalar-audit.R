# Mehmet Taha Eser / EserPsychometrics; AI-assisted independent verification.
test_that("eigen covariance preserves scalar inverse information", {
  for (counts in list(c(1, 4), c(3, 3), c(1, 1))) {
    d <- data.frame(y = ordered(1:2), w = counts)
    f <- clm(y ~ 1, data = d, weights = w)
    p <- counts[1] / sum(counts)
    expected <- matrix(1 / (sum(counts) * p * (1 - p)), 1, 1,
                       dimnames = dimnames(f$Hessian))
    expect_equal(vcov(f), expected, tolerance = 1e-7)
    expect_equal(vcov(f, method = "eigen"), expected, tolerance = 1e-7)
  }
})
test_that("eigen covariance retains multivariate inverse information", {
  f <- clm(rating ~ temp + contact, data = wine)
  expect_equal(vcov(f, method = "eigen"), solve(f$Hessian),
               tolerance = 1e-10)
})
