#!/usr/bin/env Rscript

library(clusterGeneration)

set.seed(12345)

# generate a random correlation matrix (20x20)
dim <- 20L

outf <- file("cor.txt", open = "w")
corr <- rcorrmatrix(d = dim)
# writeLines(sprintf("# %d x %d", dim, dim), outf)
corr_fmt <- matrix(formatC(corr, format = "f", digits = 4, width = 7),
                   nrow = nrow(corr))
write.table(corr_fmt, file = outf, quote = FALSE,
            row.names = FALSE, col.names = FALSE)
cat(sprintf("Saved %dx%d correlation matrix\n", dim, dim))
close(outf)
