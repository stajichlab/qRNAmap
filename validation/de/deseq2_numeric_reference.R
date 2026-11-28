#!/usr/bin/env Rscript
# Reference values from R for the numeric building blocks of the DESeq2 port (phase 2 of
# docs/superpowers/specs/2026-11-27-deseq2-rust-design.md): special functions, quantile type 7, Benjamini-Hochberg,
# lowess and loess, on fixed inputs. Numbers with 17 significant digits.
#   Rscript deseq2_numeric_reference.R FIXTURE_DIR OUT_DIR
# FIXTURE_DIR: crates/qrnamap-core/tests/data/deseq (its filter.tsv and genes.tsv give real lowess and loess inputs).
# OUT_DIR (crates/qrnamap-core/tests/data/deseq_numeric) gets:
#   special.tsv   fn, a, b, c, value: lgamma(a), digamma(a), trigamma(a), pnorm_upper(a) = pnorm(a, lower = FALSE),
#                 qf(a, b, c), dnbinom_mu_log(a = x, b = size, c = mu) = dnbinom(x, size, mu = mu, log = TRUE)
#   quantile7.tsv case, probs (comma list), x (comma list), value (comma list): quantile(x, probs, type = 7)
#   bh.tsv        case, p (comma list, NA allowed), padj (comma list): p.adjust(p, "BH")
#   lowess.tsv    case, x, y, fit (comma lists): lowess(x, y, f = 1/5) (iter 3, delta 0.01 * range: R's defaults)
#   loess.tsv     case, x, y, newx, fit (comma lists): predict(loess(y ~ x, span = 0.2), newx) (degree 2, gaussian,
#                 surface "interpolate", cell 0.2: R's defaults), plus the kd tree: bounding box, vertex and cell counts, split
#                 dimension (a, 0 = leaf) and value (xi) per cell, and per vertex the fitted value and slope
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 2) stop("usage: deseq2_numeric_reference.R FIXTURE_DIR OUT_DIR")
fixdir <- a[1]; out <- a[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
f17 <- function(x) ifelse(is.na(x), "NA", sprintf("%.17g", x))
cl <- function(x) paste(f17(x), collapse = ",")

## Special functions.
rows <- list()
add <- function(fn, a, b, c, v) rows[[length(rows) + 1]] <<- c(fn, f17(a), f17(b), f17(c), f17(v))
xs <- c(1e-300, 1e-12, 1e-8, 1e-3, 0.1, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 3.7, 5, 7.3, 9.5, 9.99, 10, 10.01,
        12.5, 15, 20, 33.3, 50, 100, 1234.5, 1e5, 1e8 + 0.5, 1e15, 1e100)
for (x in xs) {
  add("lgamma", x, NA, NA, lgamma(x))
  add("digamma", x, NA, NA, digamma(x))
  add("trigamma", x, NA, NA, trigamma(x))
}
for (alpha in c(1e-8, 1e-4, 0.01, 0.1, 1, 10)) for (y in c(0, 1, 7, 150, 1e5)) add("lgamma", y + 1 / alpha, NA, NA, lgamma(y + 1 / alpha))
for (z in c(0, 1e-10, 0.1, 0.5, 1, 1.5, 1.96, 2, 2.5, 3, 4, 5, 6, 7, 8, 10, 12, 15, 20, 25, 30, 35, 37.5, -0.5, -3, -10))
  add("pnorm_upper", z, NA, NA, pnorm(z, lower.tail = FALSE))
for (d1 in 1:6) for (d2 in c(1:12, 15, 20, 30, 45, 60, 100, 1000)) add("qf", 0.99, d1, d2, qf(0.99, d1, d2))
for (x in c(0, 1, 2, 5, 10, 50, 100, 1000, 1e5)) for (alpha in c(1e-8, 1e-4, 0.01, 0.1, 1, 10))
  for (mu in c(0.5, 1, 3.3, 10, 100, 1e4, 1e6)) add("dnbinom_mu_log", x, 1 / alpha, mu, dnbinom(x, size = 1 / alpha, mu = mu, log = TRUE))
sp <- do.call(rbind, rows); colnames(sp) <- c("fn", "a", "b", "c", "value")
write.table(sp, file.path(out, "special.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## Quantile type 7 and BH.
set.seed(3)
q <- list(list("small", c(3, 1, 2)), list("ties", c(5, 5, 5, 1, 9, 9)), list("one", 4.2),
          list("rand", round(rexp(57, 0.01), 3)), list("zeros", c(0, 0, 0, 0, 2.5, 7, 100)))
qr <- t(sapply(q, function(k) {
  probs <- seq(0, 1, length = 13)
  c(k[[1]], cl(probs), cl(k[[2]]), cl(quantile(k[[2]], probs, type = 7, names = FALSE)))
}))
colnames(qr) <- c("case", "probs", "x", "value")
write.table(qr, file.path(out, "quantile7.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
b <- list(list("plain", c(0.01, 0.04, 0.03, 0.2, 0.5)), list("na", c(NA, 1e-5, 0.3, NA, 0.02, 0.02, 1)),
          list("ties", c(0.05, 0.05, 0.05, 0.001)), list("tiny", c(1e-300, 1e-200, 0.9)),
          list("rand", c(runif(200)^3, NA, NA)))
br <- t(sapply(b, function(k) c(k[[1]], cl(k[[2]]), cl(p.adjust(k[[2]], "BH")))))
colnames(br) <- c("case", "p", "padj")
write.table(br, file.path(out, "bh.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## lowess: the fixtures' independent-filtering curves (numRej ~ theta) and synthetic inputs.
lw <- list()
for (d in sort(list.dirs(fixdir, recursive = FALSE), method = "radix")) {
  f <- read.delim(file.path(d, "filter.tsv"))
  if (nrow(f) > 1) lw[[length(lw) + 1]] <- list(paste0("filter_", basename(d)), f$theta, f$numRej)
}
set.seed(4)
x <- sort(runif(80, 0, 10)); lw[[length(lw) + 1]] <- list("noisy_sine", x, sin(x) + rnorm(80, 0, 0.3) + c(rep(0, 70), 4, rep(0, 9)))
lw[[length(lw) + 1]] <- list("ties_in_x", c(1, 1, 1, 2, 2, 3, 4, 4, 5, 6, 6, 6, 7, 8, 9, 9), c(2, 3, 2.5, 4, 4.4, 5, 7, 6, 8, 7, 9, 8.5, 10, 12, 11, 30))
lw[[length(lw) + 1]] <- list("constant_y", 1:20, rep(3, 20))
lw[[length(lw) + 1]] <- list("steps", seq(0, 0.95, length = 50), c(rep(0, 10), round(400 * (1 - exp(-seq(0, 3, length = 40))))))
lr <- t(sapply(lw, function(k) { fit <- lowess(k[[2]], k[[3]], f = 1 / 5); c(k[[1]], cl(k[[2]]), cl(k[[3]]), cl(fit$y)) }))
colnames(lr) <- c("case", "x", "y", "fit")
write.table(lr, file.path(out, "lowess.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## loess(span = 0.2): the KL-divergence curves of DESeq2's m - p <= 3 prior (as check_prior_table.R computes them from
## the fixtures and src/deseq/prior_hist.tsv) and synthetic curves; predictions on DESeq2's 1000-point grid.
grid <- seq(from = 0, to = 8, length = 200); fine <- seq(from = 0, to = 8, length = 1000)
tab <- read.delim(file.path(fixdir, "..", "..", "..", "src", "deseq", "prior_hist.tsv"))
brks <- -20:20 / 2
lo <- list()
for (d in sort(list.dirs(fixdir, recursive = FALSE), method = "radix")) {
  run <- read.delim(file.path(d, "run.tsv"), header = FALSE, col.names = c("key", "value"), quote = "")
  val <- setNames(run$value, run$key)
  if (val[["dispPriorVar_path"]] != "simulation") next
  df <- as.integer(val[["m"]]) - as.integer(val[["p"]])
  g <- read.delim(file.path(d, "genes.tsv"), check.names = FALSE); g <- g[!g$allZero, ]
  obs <- (log(g$dispGeneEst) - log(g$dispFit))[g$dispGeneEst >= 1e-6]
  obs <- obs[obs > -10 & obs < 10]
  od <- hist(obs, breaks = brks, plot = FALSE)$density
  t <- tab[tab$df == df, ]
  kl <- vapply(seq_len(nrow(t)), function(i) {
    rd <- as.numeric(t[i, paste0("c", 1:40)]) / (t$n[i] * 0.5); z <- c(od, rd); small <- min(z[z > 0])
    sum(od * (log(od + small) - log(rd + small)))
  }, 0)
  lo[[length(lo) + 1]] <- list(paste0("kl_", basename(d)), grid, kl, fine)
}
set.seed(5)
lo[[length(lo) + 1]] <- list("noisy_quadratic", grid, (grid - 3)^2 / 10 + rnorm(200, 0, 0.05), fine)
xu <- sort(runif(60, -2, 5))
lo[[length(lo) + 1]] <- list("uneven_x", xu, exp(-xu^2) + rnorm(60, 0, 0.02), seq(min(xu), max(xu), length = 137))
lo[[length(lo) + 1]] <- list("linear", 1:30, 2 * (1:30) + 1, seq(1, 30, by = 0.25))
lor <- t(sapply(lo, function(k) {
  x <- k[[2]]; y <- k[[3]]
  fit <- loess(y ~ x, span = 0.2)
  kd <- fit$kd
  nv <- kd$parameter[["nv"]]; nc <- kd$parameter[["nc"]]
  vv <- matrix(kd$vval, nrow = 2) # per vertex: value, slope (vertices in creation order: the box ends, then splits)
  c(k[[1]], cl(x), cl(y), cl(k[[4]]), cl(predict(fit, k[[4]])), cl(kd$vert), nv, nc, cl(kd$a[seq_len(nc)]),
    cl(kd$xi[seq_len(nc)]), cl(vv[1, seq_len(nv)]), cl(vv[2, seq_len(nv)]))
}))
colnames(lor) <- c("case", "x", "y", "newx", "fit", "kd_box", "kd_nvert", "kd_ncell", "kd_a", "kd_xi", "kd_vval", "kd_vslope")
write.table(lor, file.path(out, "loess.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("R %s: special %d rows, lowess %d cases, loess %d cases in %s\n", getRversion(), nrow(sp), nrow(lr), nrow(lor), out))
