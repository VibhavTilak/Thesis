
args <- commandArgs(trailingOnly = TRUE)

prefix <- args[1]
metadata_file <- args[2]

meta <- read.delim(metadata_file, stringsAsFactors = FALSE)

C <- as.matrix(read.table(
    paste0(prefix, ".cov"),
    header = FALSE
))

if (nrow(C) != nrow(meta) || ncol(C) != nrow(meta)) {
    stop("Covariance matrix and sample metadata do not match.")
}

C <- (C + t(C)) / 2

e <- eigen(C, symmetric = TRUE)

ord <- order(e$values, decreasing = TRUE)

values <- e$values[ord]
vectors <- e$vectors[, ord, drop = FALSE]

positive_values <- pmax(values, 0)
denom <- sum(positive_values)

if (denom <= 0 || length(values) < 2) {
    stop("Unable to calculate two meaningful PCs.")
}

df <- data.frame(
    sample = meta$sample,
    population = factor(meta$population),
    PC1 = vectors[, 1],
    PC2 = vectors[, 2]
)

write.table(
    df,
    paste0(prefix, ".eigenvectors.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

p1 <- round(100 * positive_values[1] / denom, 2)
p2 <- round(100 * positive_values[2] / denom, 2)

pop_levels <- levels(df$population)
pop_cols <- seq_along(pop_levels)
point_cols <- pop_cols[as.integer(df$population)]

pdf(
    paste0(prefix, ".PCA.pdf"),
    width = 7,
    height = 6
)

plot(
    df$PC1,
    df$PC2,
    pch = 21,
    bg = point_cols,
    col = "black",
    cex = 1.3,
    xlab = paste0("PC1 (", p1, "%)"),
    ylab = paste0("PC2 (", p2, "%)"),
    main = basename(prefix)
)

legend(
    "topright",
    legend = pop_levels,
    pt.bg = pop_cols,
    pch = 21,
    bty = "n"
)

dev.off()

cat("PCA plot saved:", paste0(prefix, ".PCA.pdf"), "\n")

