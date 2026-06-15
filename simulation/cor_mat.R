#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

p    <- if (length(args) >= 1L) as.integer(args[1]) else 100L
k    <- if (length(args) >= 2L) as.integer(args[2]) else 10L
uniq <- if (length(args) >= 3L) as.numeric(args[3]) else 1.0
seed <- if (length(args) >= 4L) as.integer(args[4]) else NA_integer_

if (!is.na(seed)) {
	set.seed(seed)
}

generate_factor_corr <- function(d, k, uniqueness) {
	L <- matrix(rnorm(d * k), nrow = d, ncol = k)
	S <- tcrossprod(L) + diag(uniqueness, d)
	sd_vec <- sqrt(diag(S))
	C <- S / (sd_vec %o% sd_vec)
	diag(C) <- 1
	C
}

corr <- generate_factor_corr(d = p, k = k, uniqueness = uniq)

out  <- file("cor_mat.txt", open = "w")
R <- matrix(formatC(corr, format ="f", digits =6, width =9), nrow = nrow(corr))
write.table(R, file = out, quote = FALSE, row.names = FALSE, col.names = FALSE)
close(out)

cat(sprintf("Saved %dx%d correlation matrix using factor method (k=%d, uniq=%.2f)\n", p, p, k, uniq))
# cat("Usage: Rscript cor_mat.R [p] [k] [uniq] [seed]\n")
