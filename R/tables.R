# Table helpers. General.

#' Render a data.frame as a Markdown table (no extra dependency).
#' @param d data.frame. @return character vector of lines.
knitr_free_md <- function(d) {
  d <- as.data.frame(d)
  c(paste("|", paste(names(d), collapse = " | "), "|"), paste0(paste(rep("|---", ncol(d)), collapse = ""), "|"),
    apply(d, 1, function(r) paste("|", paste(r, collapse = " | "), "|")))
}

#' Escape text for LaTeX.
#' @param x Character vector.
tex_escape <- function(x) {
  x <- gsub("\\\\", "\\\\textbackslash{}", x)
  x <- gsub("([&%#_$])", "\\\\\\1", x)
  x <- gsub("->", "$\\\\rightarrow$", x, fixed = TRUE)
  gsub(">=", "$\\\\geq$", gsub("<", "$<$", x), fixed = TRUE)
}

#' Write one or more tables as CSV, LaTeX (booktabs) and .docx.
#' @param tabs Named list of data.frames (one panel each). @param name File stem.
#' @param caption Caption. @param note Footnote. @param dir Output folder.
write_table <- function(tabs, name, caption, note, dir) {
  if (is.data.frame(tabs)) tabs <- list(tabs)
  for (i in seq_along(tabs)) data.table::fwrite(tabs[[i]], file.path(dir, paste0(name, if (length(tabs) > 1) paste0("_", names(tabs)[i]), ".csv")))
  tex <- c("% requires \\usepackage{booktabs}", "\\begin{table}[ht]", "\\centering\\small",
           paste0("\\caption{", tex_escape(caption), "}"))
  for (i in seq_along(tabs)) {
    d <- as.data.frame(tabs[[i]]); d[] <- lapply(d, function(x) tex_escape(as.character(x)))
    if (length(tabs) > 1) tex <- c(tex, paste0("\\par\\medskip\\textbf{", tex_escape(names(tabs)[i]), "}\\par"))
    tex <- c(tex, paste0("\\begin{tabular}{", paste(rep("l", ncol(d)), collapse = ""), "}"), "\\toprule",
             paste(paste(tex_escape(names(d)), collapse = " & "), "\\\\"), "\\midrule",
             apply(d, 1, function(r) paste(paste(r, collapse = " & "), "\\\\")), "\\bottomrule", "\\end{tabular}")
  }
  tex <- c(tex, paste0("\\par\\footnotesize ", tex_escape(note)), "\\end{table}")
  writeLines(tex, file.path(dir, paste0(name, ".tex")))
  doc <- officer::read_docx()
  doc <- officer::body_add_par(doc, caption, style = "heading 2")
  for (i in seq_along(tabs)) {
    if (length(tabs) > 1) doc <- officer::body_add_par(doc, names(tabs)[i], style = "heading 3")
    ft <- flextable::autofit(flextable::fontsize(flextable::flextable(as.data.frame(tabs[[i]])), size = 8, part = "all"))
    doc <- flextable::body_add_flextable(doc, ft)
  }
  doc <- officer::body_add_par(doc, note)
  print(doc, target = file.path(dir, paste0(name, ".docx")))
  invisible(name)
}
