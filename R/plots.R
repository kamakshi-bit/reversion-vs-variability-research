# Plot helpers. One colour scheme (Okabe-Ito, colour-blind safe); every series
# also differs by shape or line type so figures read in greyscale.

PAL <- c(observed = "#000000", primary_A = "#0072B2", primary_B = "#E69F00", published_C = "#009E73",
         published_CLT_L1 = "#CC79A7", published_CLT_L2 = "#D55E00", short_term = "#56B4E9", remainder = "#999999")
SHAPES <- c(observed = 16, primary_A = 21, primary_B = 24, published_C = 22, published_CLT_L1 = 23, published_CLT_L2 = 25)
NULL_NAMES <- c(observed = "Observed", primary_A = "Null A", primary_B = "Null B", published_C = "Null C",
                published_CLT_L1 = "Null C-LT (QC level 1)", published_CLT_L2 = "Null C-LT (QC level 2)")
TEST_NAMES <- c(hba1c = "HbA1c", fpg = "FPG", ohpg = "2hPG (exploratory)")

#' Base theme for all figures.
theme_paper <- function() ggplot2::theme_bw(base_size = 10) +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "bottom",
                 strip.background = ggplot2::element_rect(fill = "grey92"))

#' Save a figure as PDF and 300-dpi PNG.
#' @param p ggplot object, or a function that draws (for grid layouts). @param name File stem.
#' @param dir Output folder. @param w,h Size in inches.
save_fig <- function(p, name, dir, w, h) {
  f <- file.path(dir, name)
  draw <- function() if (is.function(p)) p() else print(p)
  grDevices::pdf(paste0(f, ".pdf"), width = w, height = h); draw(); grDevices::dev.off()
  grDevices::png(paste0(f, ".png"), width = w, height = h, units = "in", res = 300); draw(); grDevices::dev.off()
  invisible(f)
}
