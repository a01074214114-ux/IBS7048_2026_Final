# Question 2. Alpha Diversity
# Run independently with Rscript Q2_Alpha_Diversity.R
# Inputs: exam_data.rds. Packages: ggplot2, vegan.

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

# 2a. Observed richness, Shannon diversity and group summaries (Figure 2) ----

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
m$richness <- rowSums(X > 0)
m$shannon <- vegan::diversity(X, index = "shannon", base = exp(1))
m$condition <- interaction(m$batch, m$diet, sep = " / ", lex.order = TRUE)
save_table(m, "sample_metrics")
gs <- do.call(rbind, lapply(split(m, m$diet), function(z) {
  data.frame(
    diet = as.character(z$diet[1]), n = nrow(z), reads_mean = mean(z$depth), reads_median = median(z$depth),
    richness_mean = mean(z$richness), richness_sd = sd(z$richness), shannon_mean = mean(z$shannon), shannon_sd = sd(z$shannon)
  )
}))
save_table(gs, "alpha_summary")

palette <- c(Control = "#245887", Fiber = "#B24C27")
base <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
save_plot <- function(name, p, w = 7, h = 4) ggsave(file.path(figures, paste0(name, ".png")), p, width = w, height = h, dpi = 200, bg = "white")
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

alpha_plot <- function(y, title) {
  ggplot(m, aes(diet, .data[[y]], color = diet)) +
    geom_boxplot(aes(group = diet), outlier.shape = NA, color = "grey35") +
    geom_point(aes(shape = batch), position = position_jitter(width = .14, height = 0, seed = 7061), size = 2, alpha = .84) +
    scale_color_manual(values = palette) +
    guides(shape = guide_legend(order = 1), color = guide_legend(order = 2)) +
    labs(title = title, x = NULL, y = title, color = NULL, shape = "Batch") +
    base
}
combine("Figure2", list(alpha_plot("richness", "Observed ASV richness"), alpha_plot("shannon", "Shannon diversity (ln)")), w = 8, h = 4)

# 2b. Fit the unadjusted and adjusted richness models ----

mod1 <- lm(richness ~ diet, data = m)
mod2 <- lm(richness ~ diet + batch + log_depth, data = m)

# 2c. Coefficients, 95% confidence intervals and residuals (Figure 2S) ----

coef_table <- function(fit) {
  s <- coef(summary(fit))
  ci <- confint(fit)
  data.frame(term = rownames(s), estimate = s[, 1], lower = ci[, 1], upper = ci[, 2], p = s[, 4], row.names = NULL)
}
save_table(rbind(cbind(model = "unadjusted", coef_table(mod1)), cbind(model = "adjusted", coef_table(mod2))), "richness_models")
rs <- data.frame(sample = m$sample, fitted = fitted(mod2), residual = resid(mod2))
save_table(rs, "richness_residuals")

rplot <- ggplot(rs, aes(fitted, residual)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_point(color = "#245887") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, color = "#B24C27") +
  labs(x = "Fitted richness", y = "Residual", title = "Adjusted richness model") +
  base
save_plot("Residual", rplot, 5.5, 3.0)
