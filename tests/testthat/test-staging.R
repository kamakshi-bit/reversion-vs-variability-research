cfg <- load_config(file.path(root, "config/analysis.yaml"))

test_that("HbA1c float32 values are rounded before staging", {
  x <- c(5.6999998, 6.4999998, 5.6499999, 6.5000001)
  expect_equal(as.character(stage_value(x, cfg$staging$hba1c)),
               c("prediabetes", "diabetes", "normal", "diabetes"))
  # without rounding 5.6999998 would wrongly be normal
  expect_true(5.6999998 < cfg$staging$hba1c$lower)
})

test_that("glucose is staged on mg/dL, and the loader uses mg/dL columns", {
  expect_equal(as.character(stage_value(c(99, 100, 125, 126), cfg$staging$fpg)),
               c("normal", "prediabetes", "prediabetes", "diabetes"))
  # 100 mg/dL is 5.55 mmol/L: staging that against mg/dL cut-points must not happen
  expect_equal(as.character(stage_value(100 / 18.016, cfg$staging$fpg)), "normal")
  expect_true(all(grepl("mgdl$", KDPP_TEST_COLS[c("fpg", "ohpg")])))
})

test_that("medication at a visit stages every test as diabetes", {
  dt <- data.table::data.table(test = c("hba1c", "fpg"), value = c(5.0, 90), on_med = TRUE)
  expect_true(all(add_stage(dt, cfg$staging)$stage == "diabetes"))
})

test_that("medication never stages a test that was not done", {
  dt <- data.table::data.table(test = "ohpg", value = NA_real_, on_med = TRUE)
  expect_true(is.na(add_stage(dt, cfg$staging)$stage))
})
