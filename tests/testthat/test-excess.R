k <- data.table::data.table(arm = rep(c("x", "y"), each = 3), test = "fpg", interval = "0->12",
                            from = "prediabetes", to = rep(c("normal", "diabetes", "prediabetes"), 2))
obs <- cbind(k, n = c(30, 5, 65), row_n = 100, pct = c(30, 5, 65))
sims <- data.table::rbindlist(lapply(1:3, function(i) cbind(k, sim = i, n = 0, row_n = 100,
                                                           pct = c(18, 10, 72) + (i - 2))))

test_that("excess = observed - expected", {
  ex <- excess_table(obs, summarise_expected(sims))
  expect_equal(ex$excess, ex$obs_pct - ex$exp_pct)
  expect_equal(ex[to == "normal", excess], c(12, 12))
})

test_that("combined interval classifies against zero", {
  boot <- data.table::rbindlist(lapply(1:50, function(b) cbind(k, boot = b, n = 0, row_n = 100,
                                                              pct = c(30, 5, 65) + (b %% 3 - 1))))
  r <- analyse_excess(obs, boot, sims, arms = c("x", "y"))$ex
  expect_equal(r[to == "normal", vs_noise], c("above", "above"))
  expect_equal(r[to == "diabetes", vs_noise], c("below", "below"))
  expect_true(all(r$excess_lo <= r$excess & r$excess <= r$excess_hi))
})
