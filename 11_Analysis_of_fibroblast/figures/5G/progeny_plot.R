# Figure 5G. Run after progeny/progeny.R. Only base R is required.
work <- Sys.getenv("MESENCHYMAL_WORKDIR", unset = getwd())
out <- file.path(work, "figures", "5G")
dat <- read.csv(file.path(work, "progeny", "activity_by_age_subtype.csv"),
                check.names = FALSE)

# Verify the marker assignments against the integration results before publication.
markers <- c("SERPINE2", "CAT", "PDZRN4", "INPP4B", "NRG1",
             "GPM6A", "FOXD1", "NDST4", "GPC3")
subtypes <- paste0("Mesenchymal_", 0:8)
ages <- c("pcw10_11", "pcw14", "pcw16_17")
age_colors <- c("#FF9986", "#00C5D2", "#F884EA")
colors9 <- c("#A4C7D9", "#A30059", "#063FAC", "#71C33A", "#63FFAC",
             "#E14AEC", "#8FB0FF", "#7F7F7F", "#FFFF00")
paths <- c("Androgen", "EGFR", "PI3K", "TGFb", "TNFa", "WNT")
titles <- expression(Androgen, EGFR, PI3K, TGF*beta, TNF*alpha, WNT)
missing_cols <- setdiff(c("subtype_use", "new_age", paths), names(dat))
if (length(missing_cols)) stop("Missing columns: ", paste(missing_cols, collapse = ", "))

expected <- paste(rep(subtypes, each = 3), rep(ages, 9))
keys <- paste(dat$subtype_use, dat$new_age)
if (anyDuplicated(keys) || !setequal(expected, keys)) {
  stop("Expected one row per subtype and age. Missing: ",
       paste(setdiff(expected, keys), collapse = ", "),
       ". Unexpected: ", paste(setdiff(keys, expected), collapse = ", "))
}
mat <- as.matrix(dat[match(expected, keys), paths])
stopifnot(is.numeric(mat), all(is.finite(mat)))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

draw_panel <- function() {
  par(mar = rep(0, 4), family = "sans")
  plot.new()
  plot.window(c(0, 10), c(0, 7), xaxs = "i", yaxs = "i")
  text(0.65, 6.7, "G", font = 2, cex = 1.8)
  y <- 5.94 - (0:26) * 0.19
  cols <- rep(colors9, each = 3)
  rect(1.94, y - .095, 2.10, y + .095, col = cols, border = NA)
  rect(2.13, y - .095, 2.26, y + .095, col = rep(age_colors, 9), border = NA)
  text(1.88, y[seq(2, 26, 3)], paste0(markers, "+ Fib"),
       adj = c(1, .5), srt = -32, cex = .81)

  # Each pathway has its own horizontal scale and zero baseline.
  for (i in seq_along(paths)) {
    left <- 2.32 + (i - 1) * 1.25
    right <- left + 1.08
    values <- mat[, i]
    limits <- range(0, values)
    if (diff(limits) == 0) limits <- c(-1, 1)
    limits <- limits + c(-1, 1) * diff(limits) * .09
    xpos <- function(v) left + (v - limits[1]) / diff(limits) * (right - left)
    ticks <- pretty(limits, n = 3)
    ticks <- ticks[ticks >= limits[1] & ticks <= limits[2]]
    rect(left, .905, right, 6.035, col = "grey92", border = "grey40")
    segments(xpos(ticks), .91, xpos(ticks), 6.03, col = "white")
    segments(xpos(0), y, xpos(values), y, col = cols, lwd = 1.4)
    points(xpos(values), y, col = cols, pch = 16, cex = 1.23)
    text((left + right) / 2, 6.20, titles[i], cex = .98)
    text(xpos(ticks), .86, format(ticks, trim = TRUE), srt = 90,
         adj = c(1, .5), cex = .72)
  }
  x <- c(5.15, 6.7, 7.95)
  rect(x, .12, x + .24, .33, col = age_colors, border = NA)
  text(x + .30, .225, c("10-11 PCW", "14 PCW", "16-17 PCW"), adj = 0, cex = .85)
}

pdf(file.path(out, "Figure_5G.pdf"), width = 10, height = 7, useDingbats = FALSE)
tryCatch(draw_panel(), finally = dev.off())
png(file.path(out, "Figure_5G.png"), width = 10, height = 7, units = "in", res = 300)
tryCatch(draw_panel(), finally = dev.off())
