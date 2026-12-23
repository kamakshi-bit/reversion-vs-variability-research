for (f in list.files(file.path(root, "datasets/charls"), "\\.R$", full.names = TRUE)) source(f)
cfg <- load_config(file.path(root, "config/analysis.yaml"))

test_that("wave-1 ID maps to the 12-character Harmonized ID", {
  expect_equal(charls_id_w3(c("01010410101", "09400410302")), c("010104101001", "094004103002"))
  expect_error(charls_id_w3("0101041010101"))
})

test_that("glucose must be in mg/dL", {
  expect_true(charls_check_mgdl(c(90, 100, 130)))
  expect_error(charls_check_mgdl(c(5.0, 5.6, 7.1)))   # mmol/L
})

test_that("FPG is used only when fasting and plausible", {
  expect_equal(charls_fpg_valid(c(100, 100, 39.9, 40, NA), c(TRUE, FALSE, TRUE, TRUE, TRUE), 40),
               c(100, NA, NA, 40, NA))
  expect_equal(charls_fpg_valid(100, NA, 40), NA_real_)   # unknown fasting status is not fasting
})

test_that("diabetes history: diagnosis or medication; missing codes are no", {
  expect_equal(charls_history(c(1, 0, 0, NA), c(0, 1, 0, NA)), c(TRUE, TRUE, FALSE, FALSE))
})

test_that("CHARLS FPG stages with the K-DPP cut-points; history stages measured values only", {
  dt <- data.table::data.table(test = "fpg", value = c(99.4, 99.5, 125.4, 125.5, 90, NA), on_med = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE))
  expect_equal(as.character(add_stage(dt, cfg$staging)$stage),
               c("normal", "prediabetes", "prediabetes", "diabetes", "diabetes", NA))
})

test_that("wave-specific within-person SD enters the residual covariance", {
  p <- list(tests = "fpg", sd_e = c(fpg = 0.05), phi = c(fpg = 0), cor_resid = matrix(1, 1, 1, dimnames = list("fpg", "fpg")),
            sd_e_visit = matrix(c(0.05, 0.07), 1, dimnames = list("fpg", c("2011", "2015"))))
  expect_equal(diag(resid_cov(p, 2)), c(0.05, 0.07)^2)
  p$sd_e_visit <- NULL
  expect_equal(diag(resid_cov(p, 2)), c(0.05, 0.05)^2)
})

test_that("deconvolution mixture recovers the level distribution", {
  set.seed(1)
  lev <- c(rnorm(8000, 4.6, 0.08), rnorm(2000, 4.9, 0.3)); y <- lev + rnorm(10000, 0, 0.06)
  m <- fit_level_mixture(y, 0.06, 2)
  expect_equal(m$pi, c(0.8, 0.2), tolerance = 0.05)
  expect_equal(m$sd, c(0.08, 0.3), tolerance = 0.03)
  q <- level_mixture_quantile(m, c(0.1, 0.5, 0.9))
  expect_equal(q, unname(quantile(lev - mean(lev), c(0.1, 0.5, 0.9))), tolerance = 0.02)
})
