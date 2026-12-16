# Question 5. Differential Abundance
# Run independently with Rscript Q5_Differential_Abundance.R
# Inputs: exam_data.rds. Packages: ggplot2.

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
inputs <- "exam_data.rds"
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

# 5a. Aggregate the original counts by family and compute CLR values ----

d <- readRDS(file.path(data_dir, "exam_data.rds"))
X <- d$counts
same_ids <- function(a, b) !anyDuplicated(a) && !anyDuplicated(b) && setequal(a, b)
stopifnot(
  same_ids(rownames(X), rownames(d$metadata)),
  same_ids(colnames(X), rownames(d$taxonomy)),
  all(is.finite(X)), all(X >= 0), all(rowSums(X) > 0)
)

m <- d$metadata[rownames(X), , drop = FALSE]
m$diet <- relevel(factor(m$diet), "Control")
m$batch <- relevel(factor(m$batch), "A")
tax <- d$taxonomy[colnames(X), , drop = FALSE]
stopifnot(identical(rownames(m), rownames(X)), identical(rownames(tax), colnames(X)))

m$sample <- rownames(m)
m$depth <- rowSums(X)
m$log_depth <- log2(m$depth)
family <- tax$Family
family[is.na(family) | family == ""] <- "Unclassified"
F <- t(rowsum(t(X), family, reorder = TRUE))
logF <- log(F + .5)
clr <- sweep(logF, 1, rowMeans(logF), "-")
stopifnot(all(abs(rowSums(clr)) < 1e-9))
save_table(data.frame(sample = rownames(clr), clr, check.names = FALSE), "family_clr")

# 5b. Adjusted family models and Benjamini-Hochberg correction ----

coef_table <- function(fit) {
  s <- coef(summary(fit))
  ci <- confint(fit)
  data.frame(term = rownames(s), estimate = s[, 1], lower = ci[, 1], upper = ci[, 2], p = s[, 4], row.names = NULL)
}
da <- do.call(rbind, lapply(colnames(clr), function(fm) {
  z <- m
  z$CLR <- clr[, fm]
  cbind(family = fm, subset(coef_table(lm(CLR ~ diet + batch + log_depth, data = z)), term == "dietFiber"))
}))

da$q <- p.adjust(da$p, "BH")
da <- da[order(da$q, da$p, da$family), ]
print(sum(da$q < 0.05))

# 5c. Exponentiated coefficients, volcano plot and top family (Figure 5) ----

da$exp_beta <- exp(da$estimate)
save_table(da, "family_clr_models")
best <- da$family[1]
m$top_clr <- clr[, best]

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

vplot <- ggplot(da, aes(estimate, -log10(q))) +
  geom_hline(yintercept = -log10(.05), linetype = 2) +
  geom_vline(xintercept = 0, linetype = 3) +
  geom_point(aes(color = q < .05), size = 2.2) +
  geom_text(data = da[da$q < .05, ], aes(label = family, hjust = ifelse(estimate < 0, 0, 1)), size = 3, nudge_y = .23) +
  scale_color_manual(values = c("FALSE" = "grey55", "TRUE" = "#B24C27"), guide = "none") +
  labs(title = "A  Family-level CLR models", x = "Fiber coefficient", y = expression(-log[10](q))) +
  base +
  scale_y_continuous(expand = expansion(mult = c(.05, .2)))
bplot <- ggplot(m, aes(diet, top_clr, color = batch)) +
  geom_boxplot(aes(group = diet), outlier.shape = NA, color = "grey35") +
  point +
  scale_color_manual(values = c(A = "#245887", B = "#B24C27")) +
  labs(title = paste("B ", best), x = NULL, y = "Centered log-ratio", color = "Batch") +
  base
combine("Figure5", list(vplot, bplot), c(1.2, 1), w = 9, h = 4)
