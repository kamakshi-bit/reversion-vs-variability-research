# Cluster bootstrap. General: resamples clusters within arm on the standard long table.

#' One cluster-bootstrap resample: clusters drawn with replacement within arm;
#' each drawn copy gets distinct person ids.
#' @param dt Long table with id, cluster, arm.
resample_clusters <- function(dt) {
  cl <- unique(dt[, .(cluster, arm)])
  pick <- cl[, .(cluster = cluster[sample.int(.N, .N, replace = TRUE)]), by = arm]
  pick[, copy := seq_len(.N)]
  out <- dt[pick[, .(cluster, copy)], on = "cluster", allow.cartesian = TRUE]
  out[, id := paste(id, copy, sep = "#")][, copy := NULL][]
}

#' Run a statistic over cluster-bootstrap resamples.
#' @param dt Long table. @param n_boot Resamples. @param stat_fn Function(dt) -> data.table.
#' @return rbind of stat_fn results with a boot column.
cluster_bootstrap <- function(dt, n_boot, stat_fn) {
  data.table::rbindlist(lapply(seq_len(n_boot), function(b) stat_fn(resample_clusters(dt))[, boot := b]))
}

