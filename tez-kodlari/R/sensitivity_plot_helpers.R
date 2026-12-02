# Reusable plotting only; does not fit or modify any model.
plot_mi_diagnostic <- function(imp, specification, output_path) {
  temporary_path <- tempfile(pattern = "mi_trace_", tmpdir = dirname(output_path), fileext = ".png")
  grDevices::png(temporary_path, width = 1800, height = 1700, res = 160, type = "cairo-png")
  device_id <- grDevices::dev.cur()
  committed <- FALSE
  on.exit({
    if (grDevices::dev.cur() == device_id) grDevices::dev.off()
    if (!committed && file.exists(temporary_path)) unlink(temporary_path)
  }, add = TRUE)
  graphics::par(mfrow = c(3, 2), mar = c(4.1, 4.5, 2.5, 1.5), oma = c(.5, .5, 3.5, .5),
    xaxt = "s", yaxt = "s", ann = TRUE, bg = "white", fg = "black", col.axis = "black", col.lab = "black")
  for (v in paste0("d", 1:6)) {
    if (!anyNA(imp$data[[v]])) {
      graphics::plot.new(); graphics::title(main = paste(toupper(v), "fully observed")); next
    }
    cm <- imp$chainMean[v, , , drop = TRUE]
    if (is.factor(imp$data[[v]])) cm <- cm - 1
    graphics::matplot(seq_len(nrow(cm)), cm, type = "l", lty = 1,
      col = grDevices::adjustcolor("gray40", alpha.f = .15), xlab = "Iteration",
      ylab = "Imputed mean", main = toupper(v), ylim = c(0, 1))
    graphics::lines(seq_len(nrow(cm)), rowMeans(cm), col = "#136F8C", lwd = 2)
  }
  graphics::mtext(paste("MI diagnostic:", gsub("_", " ", specification)), outer = TRUE, line = 1.6, font = 2)
  graphics::mtext("Gray: individual imputation chains. Blue: mean across chains.", outer = TRUE, line = .3, cex = .85)
  grDevices::dev.off()
  if (!file.exists(temporary_path) || file.info(temporary_path)$size < 1000) stop("MI graphic export failed")
  if (!file.rename(temporary_path, output_path)) stop("MI graphic atomic replacement failed")
  committed <- TRUE
  invisible(output_path)
}
