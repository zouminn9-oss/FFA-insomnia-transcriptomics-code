# Run from the checkout root or set FFA_INSOMNIA_WORKSPACE to the study input directory.
# Install RedRibbon and ggplot2 before running.
# RedRibbon 1.4-1 source: d945366a9a829dc9372c8868f56415e9b61ca849.
# Upstream source: https://github.com/antpiron/RedRibbon
# On macOS/R 4.6, apply redribbon_macos_r46.patch to the dependency source before installing.
# Optional arguments are the output directory and the even rank-grid step.
root <- normalizePath(Sys.getenv('FFA_INSOMNIA_WORKSPACE', unset = getwd()))
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1L) args[1L] else file.path(root, "15_statistics/redribbon_normalization")
step <- if (length(args) >= 2L) as.integer(args[2L]) else 50L
stopifnot(length(args) <= 2L, is.finite(step), step >= 2L, step %% 2L == 0L)
suppressPackageStartupMessages({
  library(RedRibbon)
  library(ggplot2)
})

source_paths <- c(
  ffa = "14_validation/hair_strata/ranked_statistics.tsv",
  original = "15_statistics/contingency/insomnia/ranked_statistics.tsv",
  quantile = "15_statistics/insomnia_normalization_stress/full_statistics.tsv"
)
read_statistics <- function(path) {
  fields <- c("gene", "logFC", "PValue")
  table <- read.delim(file.path(root, path), check.names = FALSE)[fields]
  stopifnot(!anyDuplicated(table$gene), all(nzchar(table$gene)),
            all(is.finite(table$logFC)), all(is.finite(table$PValue)),
            all(table$PValue >= 0 & table$PValue <= 1))
  table
}
statistics <- lapply(source_paths, read_statistics)
genes <- sort(Reduce(intersect, lapply(statistics, `[[`, "gene")), method = "radix")
reported_universe <- read.delim(file.path(
  root, "05_shared_DEG/FFA_insomnia/common_gene_statistics.tsv"
))$gene
stopifnot(setequal(genes, reported_universe))
universe_size <- length(genes)

rank_tails <- function(table) {
  table <- table[match(genes, table$gene), ]
  # Order by signed -log10(P), then signed log fold change and gene for ties.
  score <- -log10(pmax(table$PValue, .Machine$double.xmin)) * sign(table$logFC)
  ascending <- order(score, table$logFC, genes, method = "radix")
  rank <- order(ascending)
  list(
    down = list(rank = rank, depth = sum(table$logFC < 0)),
    up = list(rank = universe_size + 1L - rank, depth = sum(table$logFC > 0))
  )
}
ranks <- lapply(statistics, rank_tails)
rank_grid <- function(depth) seq.int(step %/% 2L, depth, by = step)
directions <- expand.grid(ffa = c("down", "up"), insomnia = c("down", "up"),
                          stringsAsFactors = FALSE)
quadrant_names <- c("Down / down", "Up / down", "Down / up", "Up / up")
version_names <- c(original = "Deposited processing", quantile = "Additional quantile normalization")

overlap_at <- function(ffa, insomnia, ffa_depth, insomnia_depth) {
  overlap <- genes[ffa$rank <= ffa_depth & insomnia$rank <= insomnia_depth]
  expected <- ffa_depth * insomnia_depth / universe_size
  log_score <- -phyper(length(overlap) - 1L, ffa_depth, universe_size - ffa_depth,
                      insomnia_depth, lower.tail = FALSE, log.p = TRUE) / log(10)
  list(genes = overlap, expected = expected, fold = length(overlap) / expected,
       score = log_score)
}

scan_quadrant <- function(index) {
  ffa_direction <- directions$ffa[index]
  insomnia_direction <- directions$insomnia[index]
  ffa <- ranks$ffa[[ffa_direction]]
  ffa_grid <- rank_grid(ffa$depth)
  insomnia_tails <- lapply(ranks[names(version_names)], `[[`, insomnia_direction)
  # Hold the exact rank grid fixed across both preprocessing versions.
  insomnia_grid <- rank_grid(min(vapply(insomnia_tails, `[[`, integer(1), "depth")))
  maps <- lapply(insomnia_tails, function(insomnia) {
    log_scores <- rrho_rectangle(
      ffa_grid[1], insomnia_grid[1], length(ffa_grid) * step, length(insomnia_grid) * step,
      length(ffa_grid), length(insomnia_grid), ffa$rank, insomnia$rank,
      mode = "hyper", LOG = TRUE
    ) / log(10)
    peak <- arrayInd(which.max(log_scores), dim(log_scores))[1, ]
    depths <- c(ffa = ffa_grid[peak[1]], insomnia = insomnia_grid[peak[2]])
    overlap <- overlap_at(ffa, insomnia, depths["ffa"], depths["insomnia"])
    stopifnot(all(is.finite(log_scores)),
              isTRUE(all.equal(log_scores[peak[1], peak[2]], overlap$score, tolerance = 1e-7)))
    map <- expand.grid(ffa_rank = if (ffa_direction == "up") ffa_grid else -ffa_grid,
                       insomnia_rank = if (insomnia_direction == "up") insomnia_grid else -insomnia_grid)
    map$score <- as.vector(log_scores)
    list(map = map, depths = depths, overlap = overlap)
  })
  original <- maps$original
  quantile <- maps$quantile
  fixed <- overlap_at(ffa, insomnia_tails$quantile, original$depths["ffa"],
                      original$depths["insomnia"])
  both <- intersect(original$overlap$genes, quantile$overlap$genes)
  both_at_fixed_ranks <- intersect(original$overlap$genes, fixed$genes)
  all_peak_genes <- union(original$overlap$genes, quantile$overlap$genes)
  summary <- data.frame(
    quadrant = quadrant_names[index],
    original_ffa_depth = original$depths[["ffa"]],
    original_insomnia_depth = original$depths[["insomnia"]],
    original_peak_genes = length(original$overlap$genes),
    original_peak_fold_enrichment = original$overlap$fold,
    original_peak_neg_log10_raw_p = original$overlap$score,
    quantile_ffa_depth = quantile$depths[["ffa"]],
    quantile_insomnia_depth = quantile$depths[["insomnia"]],
    quantile_peak_genes = length(quantile$overlap$genes),
    quantile_peak_fold_enrichment = quantile$overlap$fold,
    quantile_peak_neg_log10_raw_p = quantile$overlap$score,
    quantile_at_original_depths_genes = length(fixed$genes),
    quantile_at_original_depths_fold_enrichment = fixed$fold,
    quantile_at_original_depths_neg_log10_raw_p = fixed$score,
    retained_genes_at_original_depths = length(both_at_fixed_ranks),
    retained_fraction_at_original_depths = length(both_at_fixed_ranks) / length(original$overlap$genes),
    genes_shared_by_both_peaks = length(both),
    peak_gene_jaccard = length(both) / length(all_peak_genes),
    grid_spearman = cor(original$map$score, quantile$map$score, method = "spearman")
  )
  data <- do.call(rbind, lapply(names(maps), function(version) {
    transform(maps[[version]]$map, preprocessing = version_names[[version]])
  }))
  list(data = data, summary = summary)
}

scans <- lapply(seq_len(nrow(directions)), scan_quadrant)
figure_data <- do.call(rbind, lapply(scans, `[[`, "data"))
figure_data$preprocessing <- factor(figure_data$preprocessing, levels = version_names)
summary <- do.call(rbind, lapply(scans, `[[`, "summary"))
peak_markers <- rbind(
  data.frame(ffa = c(-1, 1) * summary$original_ffa_depth[c(1, 4)],
             insomnia = c(-1, 1) * summary$original_insomnia_depth[c(1, 4)],
             preprocessing = version_names[["original"]]),
  data.frame(ffa = c(-1, 1) * summary$quantile_ffa_depth[c(1, 4)],
             insomnia = c(-1, 1) * summary$quantile_insomnia_depth[c(1, 4)],
             preprocessing = version_names[["quantile"]])
)
peak_markers$preprocessing <- factor(peak_markers$preprocessing, levels = version_names)
rank_labels <- function(x) ifelse(x == 0, "0", sprintf("%+gk", x / 1000))
plot <- ggplot(figure_data, aes(ffa_rank, insomnia_rank)) +
  geom_raster(aes(fill = score)) +
  geom_hline(yintercept = 0, color = "#667585", linewidth = 0.32, linetype = "dashed") +
  geom_vline(xintercept = 0, color = "#667585", linewidth = 0.32, linetype = "dashed") +
  geom_point(data = peak_markers, aes(ffa, insomnia), inherit.aes = FALSE,
             shape = 21, fill = NA, color = "white", size = 2.5, stroke = 1.1) +
  geom_point(data = peak_markers, aes(ffa, insomnia), inherit.aes = FALSE,
             shape = 21, fill = NA, color = "#152336", size = 2.5, stroke = 0.45) +
  facet_wrap(vars(preprocessing), nrow = 1) +
  scale_fill_gradientn(colours = c("#F4F7FA", "#B9DAE1", "#56A8B6", "#246081", "#152746"),
                       transform = "sqrt", name = expression(-log[10](italic(P)[raw])),
                       guide = guide_colourbar(barwidth = 12, barheight = 0.55,
                                              title.position = "left")) +
  scale_x_continuous(breaks = seq(-8000, 8000, 4000), labels = rank_labels,
                     expand = expansion(mult = 0)) +
  scale_y_continuous(breaks = seq(-8000, 8000, 4000), labels = rank_labels,
                     expand = expansion(mult = 0)) +
  coord_fixed(ratio = 1) +
  labs(title = "FFA and insomnia expression overlap",
       subtitle = sprintf("RedRibbon rank overlap across %s shared measured genes",
                          format(universe_size, big.mark = ",")),
       x = "FFA signed rank depth", y = "Insomnia signed rank depth",
       caption = paste("Negative ranks are downregulated. Circles mark the same-direction peaks.",
                       "Color shows the local, unadjusted hypergeometric score.", sep = "\n")) +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "#C0CAD4", fill = NA, linewidth = 0.45),
        panel.spacing = grid::unit(18, "pt"),
        strip.text = element_text(face = "bold", size = 11, margin = margin(b = 7)),
        plot.title.position = "plot",
        plot.title = element_text(face = "bold", size = 19),
        plot.subtitle = element_text(color = "#405369", margin = margin(b = 10)),
        plot.caption = element_text(hjust = 0, color = "#405369", size = 9),
        axis.title.x = element_text(margin = margin(t = 7)),
        axis.title.y = element_text(margin = margin(r = 7)),
        legend.position = "bottom",
        plot.margin = margin(16, 20, 13, 13))

dir.create(out, showWarnings = FALSE, recursive = TRUE)
write.table(summary, file.path(out, "quadrant_summary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
grid_connection <- gzfile(file.path(out, "rank_overlap_grid.csv.gz"), "wt")
write.csv(figure_data, grid_connection, row.names = FALSE)
close(grid_connection)
ggsave(file.path(out, "redribbon_four_quadrants.png"), plot, width = 10, height = 6.5,
       dpi = 240, bg = "white")
ggsave(file.path(out, "redribbon_four_quadrants.pdf"), plot, width = 10, height = 6.5,
       device = "pdf", bg = "white")
cat("RedRibbon", as.character(packageVersion("RedRibbon")), "|", universe_size, "genes\n")
print(summary, row.names = FALSE, digits = 4)
