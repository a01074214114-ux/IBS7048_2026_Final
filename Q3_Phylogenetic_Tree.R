# Question 3. Phylogenetic Tree
# Run independently with Rscript Q3_Phylogenetic_Tree.R
# Inputs: exam_data.rds and asv.fasta. Packages: Biostrings, DECIPHER, phangorn, ape, phyloseq.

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

# 3a. Construct the rooted ASV tree and save it in Newick format ----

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

aln <- DECIPHER::AlignSeqs(dna, processors = 1, verbose = FALSE)
phy <- phangorn::phyDat(as.matrix(aln), type = "DNA")
dm <- phangorn::dist.ml(phy, model = "JC69")
stopifnot(all(is.finite(dm)))
tree <- phangorn::NJ(dm)
neg <- tree$edge.length < 0
tree_check <- data.frame(
  alignment_width = unique(Biostrings::width(aln)), negative = sum(neg),
  minimum_pre_root = min(tree$edge.length), tip_count = length(tree$tip.label)
)
tree$edge.length[neg] <- 0
tree <- phangorn::midpoint(tree)
stopifnot(
  ape::is.rooted(tree), all(is.finite(tree$edge.length)), all(tree$edge.length >= 0),
  same_ids(tree$tip.label, colnames(X))
)
ape::write.tree(tree, file.path(results, "rooted_asv.nwk"), digits = 15)

# 3b. Check the tree, match the ASV IDs and plot the tree (Figure 3) ----

tree_check$rooted <- ape::is.rooted(tree)
tree_check$minimum_final <- min(tree$edge.length)
save_table(tree_check, "tree_check")
check_tree <- ape::read.tree(file.path(results, "rooted_asv.nwk"))
stopifnot(ape::is.rooted(check_tree), same_ids(check_tree$tip.label, colnames(X)))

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

phylum <- tax[tree$tip.label, "Phylum"]
phylum[is.na(phylum) | phylum == ""] <- "Unclassified"
phylum_color <- setNames(c("#AD2850", "#925600", "#006844", "#005DA1", "#6B348F"), sort(unique(phylum)))
png(file.path(figures, "Figure3.png"), width = 7, height = 9, units = "in", res = 200, bg = "white")
par(mar = c(2, 1, 3, 1))
ape::plot.phylo(tree, tip.color = unname(phylum_color[phylum]), cex = .62, label.offset = .002)
ape::add.scale.bar(cex = .8)
legend("top", inset = c(0, -0.061), xpd = NA, horiz = TRUE, legend = names(phylum_color), text.col = unname(phylum_color), bty = "n", cex = .72, x.intersp = .35)
dev.off()
