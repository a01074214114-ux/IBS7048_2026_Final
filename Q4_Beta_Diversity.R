# Question 4. Beta Diversity
# Run independently with Rscript Q4_Beta_Diversity.R
# Inputs: exam_data.rds and asv.fasta. Packages: ggplot2, Biostrings, DECIPHER, phangorn, ape, phyloseq, vegan.

# Locate the inputs when using Rscript or source().
script_file <- if (sys.nframe() > 0L) sys.frame(1)$ofile else NULL
if (is.null(script_file)) {
  arg <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(arg)) {
    script_file <- gsub("~+~", " ", sub("^--file=", "", arg[1]), fixed = TRUE)
  }
}
root <- if (is.null(script_file)) getwd() else dirname(normalizePath(script_file))
locations <- c(file.path(root, "data"), root, dirname(root))
inputs <- c("exam_data.rds", "asv.fasta")
found <- vapply(locations, function(path) all(file.exists(file.path(path, inputs))), logical(1))
if (!any(found)) {
  stop("Expected ", paste(inputs, collapse = ", "), " in data/, next to the script or one folder above it.")
}
data_dir <- locations[which(found)[1]]
results <- file.path(root, "results")
figures <- file.path(root, "figures")
dir.create(results, showWarnings = FALSE)
dir.create(figures, showWarnings = FALSE)
save_table <- function(x, name, row_names = FALSE) {
  write.csv(x, file.path(results, paste0(name, ".csv")), row.names = row_names)
}
suppressPackageStartupMessages(library(ggplot2))

# 4a. Bray-Curtis, weighted UniFrac and unweighted UniFrac ----

d <- readRDS(file.path(data_dir, "exam_data.rds"))
X <- d$counts
same_ids <- function(a, b) !anyDuplicated(a) && !anyDuplicated(b) && setequal(a, b)
stopifnot(
  same_ids(rownames(X), rownames(d$metadata)),
  same_ids(colnames(X), rownames(d$taxonomy)),
  all(is.finite(X)), all(X >= 0), all(rowSums(X) > 0)
)
dna <- Biostrings::readDNAStringSet(file.path(data_dir, "asv.fasta"))
stopifnot(same_ids(colnames(X), names(dna)))

m <- d$metadata[rownames(X), , drop = FALSE]
m$diet <- relevel(factor(m$diet), "Control")
m$batch <- relevel(factor(m$batch), "A")
tax <- d$taxonomy[colnames(X), , drop = FALSE]
dna <- dna[colnames(X)]
stopifnot(
  identical(rownames(m), rownames(X)),
  identical(rownames(tax), colnames(X)),
  identical(names(dna), colnames(X))
)

m$sample <- rownames(m)
m$depth <- rowSums(X)
m$log_depth <- log2(m$depth)
rel <- X / m$depth

# Rebuild the same tree in memory so Q4 can run without Q3 output.
aln <- DECIPHER::AlignSeqs(dna, processors = 1, verbose = FALSE)
phy <- phangorn::phyDat(as.matrix(aln), type = "DNA")
dm <- phangorn::dist.ml(phy, model = "JC69")
stopifnot(all(is.finite(dm)))
tree <- phangorn::NJ(dm)
neg <- tree$edge.length < 0
tree$edge.length[neg] <- 0
tree <- phangorn::midpoint(tree)
stopifnot(
  ape::is.rooted(tree), all(is.finite(tree$edge.length)), all(tree$edge.length >= 0),
  same_ids(tree$tip.label, colnames(X))
)

make_ps <- function(counts) {
  ps <- phyloseq::phyloseq(
    phyloseq::otu_table(counts, taxa_are_rows = FALSE),
    phyloseq::sample_data(m), phyloseq::phy_tree(tree)
  )
  stopifnot(
    phyloseq::ntaxa(ps) == ncol(X), phyloseq::nsamples(ps) == nrow(X),
    same_ids(phyloseq::taxa_names(ps), colnames(X))
  )
  ps
}
ps <- make_ps(X)
bray <- vegan::vegdist(rel, method = "bray")
weighted <- phyloseq::UniFrac(ps, weighted = TRUE, normalized = TRUE, parallel = FALSE)
unweighted <- phyloseq::UniFrac(ps, weighted = FALSE, parallel = FALSE)

distances <- list(
  Bray_Curtis = bray, Weighted_UniFrac = weighted,
  Unweighted_UniFrac = unweighted
)
for (name in names(distances)) save_table(as.matrix(distances[[name]]), paste0("distance_", name), TRUE)

# 4b. PCoA and eigenvalue summaries (Figure 4) ----

palette <- c(Control = "#245887", Fiber = "#B24C27")
base <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
combine <- function(name, plots, widths = rep(1, length(plots)), w = 10, h = 4) {
  png(file.path(figures, paste0(name, ".png")), width = w, height = h, units = "in", res = 200, bg = "white")
  grid::grid.newpage()
  layout <- grid::grid.layout(1, length(plots), widths = grid::unit(widths, "null"))
  grid::pushViewport(grid::viewport(layout = layout))
  for (i in seq_along(plots)) {
    print(plots[[i]], vp = grid::viewport(layout.pos.row = 1, layout.pos.col = i))
  }
  grDevices::dev.off()
}

ord_plot <- function(D, label) {
  fit <- cmdscale(D, k = 2, eig = TRUE, add = FALSE)
  eig <- fit$eig
  tol <- max(abs(eig)) * 1e-10
  pct <- 100 * eig[1:2] / sum(eig[eig > tol])
  coords <- data.frame(sample = rownames(fit$points), Axis1 = fit$points[, 1], Axis2 = fit$points[, 2])
  coords <- cbind(coords, m[coords$sample, c("diet", "batch"), drop = FALSE])
  save_table(coords, paste0("pcoa_", label))
  info <- data.frame(
    distance = label, PC1 = pct[1], PC2 = pct[2], negative_axes = sum(eig < -tol),
    negative_abs_share = 100 * sum(abs(eig[eig < -tol])) / sum(abs(eig[abs(eig) > tol]))
  )
  plot <- ggplot(coords, aes(Axis1, Axis2, color = diet, shape = batch)) +
    geom_point(size = 2.2) +
    scale_color_manual(values = palette) +
    guides(shape = guide_legend(order = 1), color = guide_legend(order = 2)) +
    coord_equal() +
    labs(
      title = gsub("_", " ", label), color = NULL, shape = "Batch",
      x = sprintf("PCoA 1 (%.1f%%)", pct[1]), y = sprintf("PCoA 2 (%.1f%%)", pct[2])
    ) +
    base
  list(info = info, plot = plot)
}
ords <- lapply(names(distances), function(n) ord_plot(distances[[n]], n))
save_table(do.call(rbind, lapply(ords, "[[", "info")), "pcoa_eigenvalues")
combine("Figure4", lapply(ords, "[[", "plot"), w = 11, h = 4)

# 4c. Sequential PERMANOVA with permutations restricted to each batch ----

seeds <- setNames(7049:7051, names(distances))
test_diet <- function(D, name, seed) {
  md <- m[attr(D, "Labels"), , drop = FALSE]
  stopifnot(identical(rownames(md), attr(D, "Labels")))
  set.seed(seed)
  fit <- vegan::adonis2(D ~ batch + log_depth + diet,
    data = md, by = "terms",
    permutations = 999, strata = md$batch
  )
  save_table(as.data.frame(fit), paste0("permanova_", name), TRUE)
  data.frame(
    distance = name, seed = seed, pseudo_F = fit["diet", "F"],
    R2 = fit["diet", "R2"], p = fit["diet", "Pr(>F)"]
  )
}
perm <- do.call(rbind, lapply(names(distances), function(name) {
  test_diet(distances[[name]], name, seeds[[name]])
}))
print(perm)

# 4d. Compare within-group dispersion for weighted UniFrac ----

wm <- m[attr(weighted, "Labels"), , drop = FALSE]
disp <- vegan::betadisper(weighted, wm$diet, type = "median")
set.seed(7053)
dp <- vegan::permutest(disp, permutations = 999)
save_table(as.data.frame(dp$tab), "weighted_dispersion", TRUE)
save_table(data.frame(
  diet = names(tapply(disp$distances, wm$diet, mean)),
  mean_distance = as.numeric(tapply(disp$distances, wm$diet, mean))
), "weighted_dispersion_means")

# 4e. Repeat unweighted UniFrac at equal depth using the original depth covariate ----

set.seed(7048)
rare <- vegan::rrarefy(X, sample = min(rowSums(X)))
stopifnot(identical(dimnames(rare), dimnames(X)), all(rowSums(rare) == min(m$depth)))
rare_dist <- phyloseq::UniFrac(make_ps(rare), weighted = FALSE, parallel = FALSE)

rare_name <- "Rarefied_unweighted_UniFrac"
save_table(as.matrix(rare_dist), paste0("distance_", rare_name), TRUE)
rare_perm <- test_diet(rare_dist, rare_name, 7052L)
print(rare_perm)
save_table(rbind(perm, rare_perm), "diet_permanova")

# 4f. Two-ASV example ----
# The answer uses a hand calculation, with no additional R analysis.
