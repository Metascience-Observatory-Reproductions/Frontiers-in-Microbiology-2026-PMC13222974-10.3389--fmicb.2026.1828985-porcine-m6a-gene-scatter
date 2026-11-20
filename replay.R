# Regenerate the 180 "Background Genes" dots of Figure 6A with R's own generator.
# Same recipe as replay.py. Base R only; exits non-zero on any mismatch. Run: Rscript replay.R
csv <- "Frontiers-in-Microbiology-2026-PMC13222974-10.3389--fmicb.2026.1828985-porcine-m6a-gene-scatter.csv"
axes <- read.csv("axes.csv", stringsAsFactors = FALSE)
bx <- unname(coef(lm(tick_label ~ tick_pt, axes[axes$axis == "x", ]))[2])   # axis units per pt
by <- unname(coef(lm(tick_label ~ tick_pt, axes[axes$axis == "y", ]))[2])

set.seed(123)
invisible(runif(10101))                       # 10101 draws used before the first dot
xr <- list(UP = c(1.2, 3.5), NS = c(-0.9, 0.9), Down = c(-3.5, -1.2))      # mRNA log2FC
yr <- list(UP = c(0.6, 2.5), NS = c(-0.45, 0.45), Down = c(-2.5, -0.6))    # meRIP log2FC
gen <- list()
for (m in c("UP", "NS", "Down")) for (r in c("UP", "NS", "Down")) {
  x <- runif(20, xr[[m]][1], xr[[m]][2])      # 20 draws
  y <- runif(20, yr[[r]][1], yr[[r]][2])      # the next 20 draws
  gen[[paste0("meRIP_", r, "_mRNA_", m)]] <- cbind(x, y)
}

d <- read.csv(csv, stringsAsFactors = FALSE, check.names = FALSE)
d <- d[d$kind == "background", ]
tol <- ifelse(d$path_items == 4, 0.01, 0.05)  # pt: a dot cut by a neighbour has a shifted box centre
ok <- 0; worst <- 0
for (i in seq_len(nrow(d))) {
  g <- gen[[d$category[i]]][d$dot[i], ]
  dx <- (d$mRNA_log2FC[i] - g["x"]) / bx; dy <- (d$meRIP_log2FC[i] - g["y"]) / by
  ok <- ok + (abs(dx) <= tol[i] && abs(dy) <= tol[i])
  worst <- max(worst, abs(dx), abs(dy))
}
cat(sprintf("largest |published - generated| = %.4f pt (tolerance 0.01 pt, 0.05 pt for cut dots)\n", worst))
cat(sprintf("\n%d of %d background dots of Figure 6A (both coordinates) within tolerance of set.seed(123) runif() draws\n", ok, nrow(d)))
quit(status = if (ok == nrow(d) && nrow(d) == 180) 0 else 1)
