# Question 1. Community Composition
# Run independently with Rscript Q1_Community_Composition.R
# Inputs: exam_data.rds and asv.fasta. Packages: Biostrings, ggplot2.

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

# 1a. Check sample and ASV identifiers, read depth and the diet-by-batch table ----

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
save_table(data.frame(samples = nrow(X), asvs = ncol(X), min_reads = min(m$depth), max_reads = max(m$depth)), "dimensions")
save_table(as.data.frame.matrix(table(m$diet, m$batch)), "diet_by_batch", TRUE)

# 1b. Compare read depth and family composition (Figure 1) ----

m$condition <- interaction(m$batch, m$diet, sep = " / ", lex.order = TRUE)
save_table(aggregate(depth ~ diet + batch, m, function(z) c(n = length(z), mean = mean(z), median = median(z), min = min(z), max = max(z))), "depth_by_group")
family <- tax$Family
family[is.na(family) | family == ""] <- "Unclassified"
F <- t(rowsum(t(X), family, reorder = TRUE))
Frel <- F / m$depth
rank <- sort(colMeans(Frel), decreasing = TRUE)
top <- names(rank)[1:6]
save_table(data.frame(family = names(rank), mean_relative_abundance = unname(rank)), "family_rank")
show <- cbind(Frel[, top, drop = FALSE], Other = 1 - rowSums(Frel[, top, drop = FALSE]))
long <- data.frame(
  sample = rep(m$sample, ncol(show)), condition = rep(m$condition, ncol(show)),
  family = factor(rep(colnames(show), each = nrow(show)), levels = colnames(show)), abundance = c(show)
)

palette <- c(Control = "#245887", Fiber = "#B24C27")
base <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
point <- geom_point(position = position_jitter(width = .14, height = 0, seed = 7061), size = 2, alpha = .84)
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

p1 <- ggplot(m, aes(diet, depth, color = diet)) +
  geom_boxplot(outlier.shape = NA) +
  point +
  facet_wrap(~batch, nrow = 1) +
  scale_color_manual(values = palette) +
  labs(x = NULL, y = "Reads per mouse", title = "A  Read depth") +
  base +
  theme(legend.position = "none")
p2 <- ggplot(long, aes(sample, abundance, fill = family)) +
  geom_col(width = .94) +
  facet_grid(~condition, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = setNames(c("#3F7290", "#C05C43", "#497C73", "#70A275", "#8C76A7", "#D2A24D", "#C5C8CC"), colnames(show))) +
  labs(x = "Each bar is one mouse", y = "Relative abundance", title = "B  Family composition", fill = NULL) +
  base +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
combine("Figure1", list(p1, p2), c(1, 2), w = 11, h = 4)
