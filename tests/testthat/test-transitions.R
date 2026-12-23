test_that("transition counting on a tiny hand-made dataset", {
  S <- function(x) factor(x, levels = STAGES)
  dt <- data.table::data.table(
    id = rep(c("a", "b", "c", "d"), each = 2), cluster = 1L, arm = "x", test = factor("fpg"),
    visit = rep(c(0, 12), 4),
    stage = S(c("prediabetes", "normal",  "prediabetes", "diabetes",
                "prediabetes", "prediabetes", "normal", NA)))
  tm <- transition_matrix(dt, 0, 12)
  expect_equal(nrow(tm), 9)                       # full 3x3, zeros included
  pre <- tm[from == "prediabetes"]
  expect_equal(pre[to == "normal", n], 1L)
  expect_equal(pre[to == "diabetes", n], 1L)
  expect_equal(pre[to == "prediabetes", n], 1L)
  expect_equal(pre$row_n[1], 3L)
  expect_equal(tm[from == "normal", sum(n)], 0L)  # d has no follow-up stage
  expect_equal(sum(pre$pct), 100)
})
