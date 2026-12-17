# Does a high-fiber diet change the mouse gut microbiome?

**IBS7048 · Advanced Metagenomics · Fall 2026 final exam**

This analysis compares 48 mice on standard (Control) and high-fiber (Fiber) diets across two DNA extraction batches. Each mouse contributed one fecal sample. The counts and metadata are simulated. The 64 ASV sequences and taxonomic assignments come from the course DADA2 practical.

[Input data](data/) · [Figures](figures/) · [Results tables](results/) · [Rooted Newick tree](results/rooted_asv.nwk) · [R environment](results/sessionInfo.txt)

## Reproduce the analysis

Download and extract the repository ZIP, or clone the repository. Keep the filenames and folder structure intact. Start in the folder containing this README.

### 1. Prepare R

The reference run used R 4.6.1 on macOS (arm64). If packages are missing, install them from an R console.

```r
install.packages(c("BiocManager", "ape", "phangorn", "ggplot2", "vegan"),
                 repos = "https://cloud.r-project.org")
BiocManager::install(c("Biostrings", "DECIPHER", "phyloseq"),
                     ask = FALSE, update = FALSE)
```

| Source | Direct package versions used |
| --- | --- |
| CRAN | ape 5.8-1, phangorn 2.12.1, ggplot2 4.0.3, vegan 2.7-8 |
| Bioconductor | Biostrings 2.82.0, DECIPHER 3.10.0, phyloseq 1.58.0 |

The installation commands use available releases. For the closest match, use the versions above and the dependencies recorded in [sessionInfo.txt](results/sessionInfo.txt). Fonts and image rendering can vary by platform.

### 2. Run questions 1–5

Run the following commands in a terminal from the repository root. Each command starts a clean R session.

```sh
Rscript --vanilla Q1_Community_Composition.R
Rscript --vanilla Q2_Alpha_Diversity.R
Rscript --vanilla Q3_Phylogenetic_Tree.R
Rscript --vanilla Q4_Beta_Diversity.R
Rscript --vanilla Q5_Differential_Abundance.R
```

The scripts read [exam_data.rds](data/exam_data.rds) and, where needed, [asv.fasta](data/asv.fasta). The [data dictionary](data/README.txt) describes the variables and identifiers. Q4 builds the same tree as Q3 in memory, so it can also run independently. Q6 uses the estimates from Q2 and Q4 and a hand calculation.

Each run writes the corresponding files in `figures/` and `results/`, replacing existing files of the same names. To check reproducibility, keep a copy of these directories before rerunning. The five scripts regenerate six PNGs, 26 CSV tables and one Newick tree. The session information is a separate reference record.

### 3. Locate the outputs

| Question | Plots | Selected results |
| --- | --- | --- |
| 1 · Community composition | [Figure 1](figures/Figure1.png) | [Sample dimensions](results/dimensions.csv), [diet by batch](results/diet_by_batch.csv), [family ranks](results/family_rank.csv) |
| 2 · Alpha diversity | [Figure 2](figures/Figure2.png), [residual plot](figures/Residual.png) | [Group summaries](results/alpha_summary.csv), [richness models](results/richness_models.csv), [residuals](results/richness_residuals.csv) |
| 3 · Phylogeny | [Figure 3](figures/Figure3.png) | [Rooted tree](results/rooted_asv.nwk), [branch and tip checks](results/tree_check.csv) |
| 4 · Beta diversity | [Figure 4](figures/Figure4.png) | [PCoA eigenvalues](results/pcoa_eigenvalues.csv), [diet PERMANOVA](results/diet_permanova.csv), [dispersion test](results/weighted_dispersion.csv) |
| 5 · Differential abundance | [Figure 5](figures/Figure5.png) | [Family CLR values](results/family_clr.csv), [all family tests](results/family_clr_models.csv) |

The [full results directory](results/) also includes the distance matrices, PCoA coordinates, sample metrics and complete sequential PERMANOVA tables.

## Random seeds and analysis settings

| Seed | Script | Use |
| ---: | --- | --- |
| 7048 | Q4 | One rarefaction without replacement to 2,849 reads per sample, in the original input order |
| 7049 | Q4 | Bray–Curtis PERMANOVA |
| 7050 | Q4 | Normalized weighted UniFrac PERMANOVA |
| 7051 | Q4 | Unweighted UniFrac PERMANOVA |
| 7052 | Q4 | Rarefied unweighted UniFrac PERMANOVA |
| 7053 | Q4 | Weighted UniFrac dispersion test |
| 7061 | Q1, Q2, Q5 | Horizontal point jitter in Figures 1, 2 and 5 |

- Q3 and Q4 align sequences with DECIPHER on one processor, compute JC69 distances, build a neighbor-joining tree, set negative branch lengths to zero and midpoint-root the tree.
- Q4 tests batch, log2(original read depth) and diet in that order with 999 permutations restricted within extraction batch. The dispersion test uses 999 unrestricted permutations.
- Q5 applies the Benjamini–Hochberg correction across all 17 families.

The [Week 10 course practical](https://rpubs.com/minsiksudo/IBS7048_2025_Week10) informed the relative-abundance, ordination and PERMANOVA analyses.
