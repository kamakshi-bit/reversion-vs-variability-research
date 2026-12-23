# Donor patterns are mutually exclusive (lost at 12 only, or at 24 only, or neither),
# so a simulated person lost at both visits must have received two patterns.
mk_sim <- function(n, arm, stage, off) {
  ids <- paste0(arm, off + seq_len(n))
  data.table::data.table(id = rep(ids, each = 3), arm = arm, test = "fpg", visit = rep(c(0, 12, 24), n),
                         value = 100, stage = rep(c(stage, "normal", "normal"), n))
}
mk_donors <- function(n, arm, stage, p12, p24) {
  u <- (seq_len(n) - 0.5) / n
  data.table::data.table(id = paste0("d", arm, stage, seq_len(n)), arm = arm, base_stage = stage,
                         fpg_12 = u < p12, fpg_24 = u >= p12 & u < p12 + p24)
}

test_that("dropout: one donor pattern per simulated person, complete share matches the pool", {
  set.seed(42)
  donors <- rbind(mk_donors(500, "a", "prediabetes", 0.1, 0.2),   # pool larger than the stratum
                  mk_donors(4, "b", "prediabetes", 0.25, 0.25))   # pool smaller than the stratum
  sim <- rbind(mk_sim(2000, "a", "prediabetes", 0), mk_sim(4000, "b", "prediabetes", 0))
  out <- kdpp_apply_dropout(data.table::copy(sim), donors, c(0, 12, 24))
  expect_equal(nrow(out), nrow(sim))
  per <- out[visit > 0, .(miss = sum(is.na(value)), arm = arm[1]), by = id]
  expect_equal(per[miss == 2, .N], 0L)                             # nobody gets two patterns
  share <- per[, .(complete = mean(miss == 0), n = .N), by = arm]
  pool <- donors[, .(p = mean(!fpg_12 & !fpg_24)), by = arm]
  m <- merge(share, pool, by = "arm")
  expect_true(all(abs(m$complete - m$p) < 4 * sqrt(m$p * (1 - m$p) / m$n)))
})
