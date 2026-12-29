# Draw exclusive intersection sizes and the three matching expression blocks.
plot_3K <- function(sets, blocks, z, file, labels = NULL) {
  n <- lengths(sets)
  bits <- sapply(names(sets), function(x) as.integer(strsplit(x, "")[[1]]))
  stopifnot(identical(rownames(z), unname(unlist(blocks))))
  pdf(file, width = 10, height = 10, useDingbats = FALSE)
  on.exit(dev.off())
  layout(matrix(c(1, 2), 1), widths = c(6, 4))
  par(mar = c(2, 1, 2, 1), xpd = NA)
  plot.new()
  plot.window(xlim = c(-4.8, 8.5), ylim = c(-6, 12), xaxs = "i", yaxs = "i")
  x <- seq_along(n)
  heights <- 6 * n / max(n)
  rect(x - 0.34, 0, x + 0.34, heights, border = NA,
       col = c("#FF9685", "#ED2A1A", "#F5A649", "#824478", "#276CA7", "#FA8B87", "#DBAA9A"))
  text(x, heights + 0.23, n, cex = 0.82)
  ticks <- pretty(c(0, max(n)), n = 4)
  axis(2, at = ticks * 6 / max(n), labels = ticks, pos = 0.36, las = 1, cex.axis = 0.74)
  text(-1.6, 3, "Intersection size", srt = 90)
  yy <- -seq_len(3) * 0.65
  for (i in x) {
    hit <- yy[bits[, i] == 1]
    points(rep(i, 3), yy, pch = 16, col = "grey91")
    segments(i, min(hit), i, max(hit), lwd = 1.4, col = "grey25")
    points(rep(i, length(hit)), hit, pch = 16, col = "grey25")
  }
  totals <- as.vector(bits %*% n)
  rect(-4.3 * totals / max(totals), yy - 0.18, 0, yy + 0.18, col = "grey30", border = NA)
  text(0, yy + 0.29, c("IRX2 SCENIC+ (+/+)", "IRX2 up, organoid", "HC DEGs, in vivo"),
       adj = 1, cex = 0.71)
  text(-4.3 * totals / max(totals), yy, totals, pos = 2, cex = 0.68)
  text(-2, -2.6, "Gene number", cex = 0.8)
  ix <- match(names(blocks), names(sets))
  rect(ix - 0.4, -2.27, ix + 0.4, -0.35, border = "#D22B38", lwd = 1.2)
  text(ix, -2.6, LETTERS[1:3], col = "#A51E2C", font = 2)
  par(mar = c(3, 1, 8, 1))
  plot.new()
  nr <- nrow(z)
  unit_y <- nr / 149
  plot.window(xlim = c(-1.3, 7.5), ylim = c(-12, nr + 4), xaxs = "i", yaxs = "i")
  color <- circlize::colorRamp2(c(-0.5, 0, 0.25, 0.5, 1),
                                c("#2E7EB9", "#C3D8E9", "#FCFCFD", "#E9B1B6", "#C63440"))
  b <- rep(1:3, lengths(blocks))
  y <- nr + 3 - seq_len(nr) - (b - 1) * 1.5
  for (j in 1:2) rect(j - 1, y, j, y + 1, col = color(z[, j]), border = NA)
  text(-0.45, as.numeric(tapply(y, b, mean)), LETTERS[1:3], col = "#A51E2C", font = 2)
  text(0.4, nr + 4, "ATOH1/POU4F3", srt = 45, adj = 0, cex = 0.75)
  text(1.4, nr + 4, "ATOH1/POU4F3/IRX2", srt = 45, adj = 0, cex = 0.75)
  text(1, nr + 4 + 22 * unit_y, "Organoid", font = 2)
  idx <- if (is.null(labels)) seq_len(nr) else which(rownames(z) %in% labels)
  text(2.1, y[idx] + 0.5, rownames(z)[idx], adj = 0, font = 3, cex = min(0.85, 41 / nr))
  key <- seq(-0.5, 1, length.out = 101)
  rect(seq(0, 3.96, by = 0.04), -5, seq(0.04, 4, by = 0.04), -3,
       col = color(key[-101]), border = NA)
  text(seq(0, 4, length.out = 4), -7, c("-0.5", "0", "0.5", "1"), cex = 0.7)
  text(2, -10, "Average expression", cex = 0.8)
}
