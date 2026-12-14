# Cactus alignment QC, from the per-chromosome MAF parsing (maf_to_bases.py):
# guide tree, how much of each T. repens chromosome each genome covers,
# raw divergence from the T. repens reference (checked against the species
# tree's 4-fold-site distances, the same scale as the alignment's divergence), both along the chromosomes, and the reference check.
suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
})
log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "message")
sink(log_con, type = "output")

source(file.path(snakemake@scriptdir, "tree_plot_helpers.R"))

labels <- unlist(snakemake@params[["labels"]])
roles <- unlist(snakemake@params[["roles"]])
focal_of <- unlist(snakemake@params[["focal_of"]])      # subgenome -> genome
sg_of <- unlist(snakemake@params[["subgenome"]])        # chrom -> subgenome
chrom_name <- unlist(snakemake@params[["chrom_name"]])  # chrom -> Chr01_Occ ...
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank()))

read_all <- function(files) {
  map(files, \(p) read_tsv(p, show_col_types = FALSE, progress = FALSE)) |> list_rbind()
}
stats <- read_all(unlist(snakemake@input[["stats"]])) |>
  mutate(subgenome = unname(sg_of[chrom]), name = unname(chrom_name[chrom]))
win <- read_all(unlist(snakemake@input[["windows"]])) |>
  mutate(subgenome = unname(sg_of[chrom]), name = unname(chrom_name[chrom]),
         mid_mb = (start + end) / 2e6)
dist <- read_tsv(snakemake@input[["distances"]], show_col_types = FALSE)
dist <- bind_rows(dist, rename(dist, tip1 = tip2, tip2 = tip1))

# genome-wide per subgenome
og <- stats |>
  filter(metric == "outgroup") |>
  group_by(subgenome, genome) |>
  summarise(ref_acgt_aligned = sum(aligned_bases), compared = sum(compared),
            mismatches = sum(mismatches), dup_blocks = sum(dup_blocks),
            conflicts = sum(conflicts), .groups = "drop") |>
  mutate(focal = unname(focal_of[subgenome]),
         divergence = mismatches / compared) |>
  left_join(dist, by = c("focal" = "tip1", "genome" = "tip2")) |>
  rename(tree_distance = distance)
refck <- stats |>
  filter(metric == "ref_check") |>
  transmute(chrom, name, subgenome, ref_aligned_frac = frac_of_ref_acgt, compared,
            mismatches, mismatch_frac, dup_blocks, dup_masked_bases)
acgt_by_sg <- win |>
  filter(role == "reference") |>
  group_by(subgenome) |>
  summarise(ref_acgt = sum(ref_acgt), .groups = "drop")
og <- og |>
  left_join(acgt_by_sg, by = "subgenome") |>
  mutate(aligned_frac = ref_acgt_aligned / ref_acgt)
write_tsv(
  bind_rows(
    og |> transmute(level = "subgenome", subgenome, chrom = NA, genome, aligned_frac,
                    divergence, tree_distance, dup_blocks, conflicts),
    stats |> filter(metric == "outgroup") |>
      transmute(level = "chromosome", subgenome, chrom = name, genome,
                aligned_frac = frac_of_ref_acgt, divergence = mismatch_frac,
                tree_distance = NA, dup_blocks, conflicts)
  ),
  snakemake@output[["tsv"]]
)

pdf(snakemake@output[["pdf"]], width = 11, height = 8.5)

# ── Page 1: guide tree ───────────────────────────────────────────────────────
gt <- read.tree(snakemake@input[["guide_tree"]])
draw_genome_tree(gt, labels = labels, roles = roles, focal = unname(focal_of),
                 cactus = gt$tip.label,
                 main = "Cactus guide tree (species tree pruned to the aligned genomes)",
                 sub = "Branch lengths: 4-fold degenerate sites of the BUSCO genes",
                 scale_label = "substitutions / 4-fold site")

# ── Page 2: coverage and divergence per genome ───────────────────────────────
p_cov <- ggplot(og, aes(reorder(genome, tree_distance), aligned_frac, fill = subgenome)) +
  geom_col(position = "dodge") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = NULL, y = "Fraction of T. repens A/C/G/T with a base",
       title = "Alignment coverage of each subgenome by each outgroup (single-copy rows)")
print(p_cov)

p_div <- ggplot(og, aes(tree_distance, divergence, colour = subgenome, label = genome)) +
  geom_point(size = 2) +
  geom_text(vjust = -0.8, size = 3, show.legend = FALSE) +
  labs(x = "Species-tree distance to the subgenome (4-fold sites, subs/site)",
       y = "Raw divergence from T. repens at aligned sites",
       title = "Alignment divergence vs species-tree distance",
       subtitle = paste("Should increase together; a genome far off the trend suggests",
                        "paralogous or misaligned sequence (or a misplaced tree tip)"))
print(p_div)

# ── Pages 3-4: along the chromosomes ─────────────────────────────────────────
along <- function(y, ylab, title, data) {
  ggplot(data, aes(mid_mb, .data[[y]], colour = genome)) +
    geom_line(linewidth = 0.3) +
    facet_wrap(~name, ncol = 4, scales = "free_x") +
    labs(x = "Position (Mb)", y = ylab, colour = NULL, title = title) +
    theme(legend.position = "bottom")
}
print(along("aligned_frac", "Fraction of A/C/G/T with a base",
            "Coverage along chromosomes (T. repens line: fraction in blocks where it is single-copy)",
            win))
print(along("mismatch_frac", "Raw divergence from T. repens",
            "Divergence along chromosomes (spikes: duplications, misalignment)",
            filter(win, role == "outgroup")))

# ── Page 5: reference check ──────────────────────────────────────────────────
draw_table_page(
  refck |> transmute(
    chromosome = name, subgenome,
    `T. repens aligned` = sprintf("%.3f", ref_aligned_frac),
    `bases compared` = format(compared, big.mark = ","),
    `mismatches vs FASTA` = format(mismatches, big.mark = ","),
    `mismatch frac` = sprintf("%.2e", mismatch_frac),
    `duplicated blocks` = dup_blocks,
    `bases masked (T. repens duplicated)` = format(dup_masked_bases, big.mark = ",")
  ),
  title = "Reference check: T. repens rows of the alignment vs the reference FASTA",
  note = paste(
    "Mismatches should be ~0 (a coordinate shift gives ~75%). 'T. repens aligned' is the",
    "fraction of the chromosome in any alignment block; blocks where T. repens itself is",
    "duplicated give no outgroup bases."
  )
)
dev.off()
message("Done")
