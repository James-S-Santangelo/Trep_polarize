# Callable-site QC (sites.smk): how well the depth-based mask reproduces the
# panel's own filters, and how much of the genome it keeps.
#   1. P(GQ >= min_gq) by depth at panel SNPs (all-REF genotypes, as at an
#      invariant site, and genotypes with ALT reads), to choose min_depth
#   2. predicted vs the panel's own fraction of called samples at panel SNPs
#   3. callable fraction per chromosome, and what removed the rest
#   4. callable fraction along the chromosomes
suppressPackageStartupMessages(library(tidyverse))
log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "message")
sink(log_con, type = "output")

p <- snakemake@params
min_depth <- p[["min_depth"]]
min_gq <- p[["min_gq"]]
max_missing <- p[["max_missing"]]
sg_of <- unlist(p[["subgenome"]])
chrom_name <- unlist(p[["chrom_name"]])
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank()))

read_all <- function(files) {
  map(files, \(f) read_tsv(f, show_col_types = FALSE, progress = FALSE)) |> list_rbind()
}
add_names <- function(d) {
  mutate(d, subgenome = unname(sg_of[chrom]), name = unname(chrom_name[chrom]))
}

calib <- read_all(unlist(snakemake@input[["calib"]])) |> add_names()
# gq_calibration runs this with the calibration only (page 1)
full <- length(unlist(snakemake@input[["stats"]])) > 0
if (full) {
stats <- read_all(unlist(snakemake@input[["stats"]])) |> add_names()
sites <- read_all(unlist(snakemake@input[["sites"]])) |> add_names()
win <- read_all(unlist(snakemake@input[["windows"]])) |> add_names() |>
  mutate(mid_mb = (start + end) / 2e6)
chk <- map(unlist(snakemake@input[["snp_check"]]), \(f) {
  read_tsv(f, show_col_types = FALSE, progress = FALSE) |>
    mutate(chrom = sub("_missingness_check.tsv.gz$", "", basename(f)))
}) |> list_rbind() |> add_names()
}

# ── Tables ───────────────────────────────────────────────────────────────────
calib_sg <- calib |>
  group_by(subgenome, class, dp) |>
  summarise(n = sum(n), n_gq_pass = sum(n_gq_pass), .groups = "drop") |>
  mutate(frac_gq_pass = n_gq_pass / n)
calib_all <- calib |>
  group_by(class, dp) |>
  summarise(n = sum(n), n_gq_pass = sum(n_gq_pass), .groups = "drop") |>
  mutate(subgenome = "all", frac_gq_pass = n_gq_pass / n)
write_tsv(bind_rows(calib_all, calib_sg) |> arrange(subgenome, class, dp),
          snakemake@output[["calib"]])

if (full) {
per_chrom <- stats |>
  left_join(sites |> select(chrom, in_raw_variant_spans, snps_kept,
                            callable_sites, monomorphic_callable),
            by = "chrom")
by_sg <- per_chrom |>
  group_by(subgenome) |>
  summarise(across(c(length, pass_missingness, removed_max_depth, callable,
                     panel_snps, callable_sites, monomorphic_callable), sum),
            .groups = "drop") |>
  mutate(name = paste(subgenome, "subgenome"), callable_frac = callable / length)
write_tsv(bind_rows(per_chrom |> mutate(level = "chromosome"),
                    by_sg |> mutate(level = "subgenome")),
          snakemake@output[["tsv"]])
}

# ── Figures ──────────────────────────────────────────────────────────────────
pdf(snakemake@output[["pdf"]], width = 10, height = 6.5)

# 1. GQ vs depth
ref_only <- calib_all |> filter(class == "ref_only")
first_90 <- ref_only |> filter(n >= 100, frac_gq_pass >= 0.9) |> pull(dp) |> min(Inf)
at_min <- ref_only |> filter(dp == min_depth) |> pull(frac_gq_pass)
at_min <- if (length(at_min)) sprintf("%.2f", at_min) else "NA"
g <- bind_rows(calib_all, calib_sg) |>
  filter(n >= 100) |>
  mutate(class = recode(class, ref_only = "all reads REF (as at an invariant site)",
                        with_alt = "with ALT reads")) |>
  ggplot(aes(dp, frac_gq_pass, colour = subgenome)) +
  geom_vline(xintercept = min_depth, linetype = 2) +
  geom_hline(yintercept = c(0.5, 0.9), colour = "grey70") +
  geom_line() + geom_point(size = 0.8) +
  facet_wrap(~class) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Genotype depth (FORMAT/DP; 60 = 60 or more)",
       y = sprintf("Fraction of genotypes with GQ >= %s", min_gq),
       colour = "Subgenome",
       title = "Panel genotype quality against depth (raw SNPs, before filtering)",
       subtitle = sprintf(paste0(
         "Dashed: callable.min_depth = %s (all-REF genotypes reaching GQ %s there: %s). ",
         "First depth where >= 90%% of all-REF genotypes pass: %s.\n",
         "A sample counts as called at a site when its MAPQ >= %s depth is >= min_depth."),
         min_depth, min_gq, at_min, first_90, p[["min_mapq"]]))
print(g)
if (!full) {
  invisible(dev.off())
  quit(save = "no")
}

# 2. predicted vs observed missingness
agree <- chk |>
  summarise(n = n(), agreement = mean(observed_pass == predicted_pass),
            obs = mean(observed_pass), pred = mean(predicted_pass),
            bias = mean(predicted_called - observed_called),
            sens = mean(predicted_pass[observed_pass]),
            spec = mean(!predicted_pass[!observed_pass]))
g <- ggplot(chk, aes(observed_called, predicted_called)) +
  geom_bin2d(binwidth = c(0.02, 0.02)) +
  geom_abline(colour = "grey40") +
  geom_vline(xintercept = 1 - max_missing, linetype = 2) +
  geom_hline(yintercept = 1 - max_missing, linetype = 2) +
  scale_fill_viridis_c(trans = "log10") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = sprintf("Panel: fraction of samples with GQ >= %s", min_gq),
       y = sprintf("Mask: fraction of samples at depth >= %s", min_depth),
       fill = "SNPs",
       title = "Depth-based missingness against the panel's own, at panel SNPs (thinned)",
       subtitle = sprintf(paste0(
         "%s SNPs. Same pass/fail at the %.0f%% missingness cut: %.1f%%. Pass by panel: %.1f%%, by mask: %.1f%%.\n",
         "Panel-passing SNPs the mask keeps: %.1f%%; panel-failing SNPs the mask removes: %.1f%%. ",
         "Mean predicted - observed: %+.3f."),
         format(agree$n, big.mark = ","), 100 * max_missing, 100 * agree$agreement,
         100 * agree$obs, 100 * agree$pred, 100 * agree$sens, 100 * agree$spec, agree$bias))
print(g)

# 3. per chromosome
g <- per_chrom |>
  transmute(name, subgenome,
            `callable` = callable / length,
            `removed: depth above bound` = removed_max_depth / length,
            `removed: too many samples below min_depth` = 1 - pass_missingness / length) |>
  pivot_longer(-c(name, subgenome), names_to = "what", values_to = "frac") |>
  mutate(what = fct_rev(fct_inorder(what))) |>
  ggplot(aes(name, frac, fill = what)) +
  geom_col() +
  facet_grid(~subgenome, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("grey80", "#E69F00", "#0072B2")) +
  labs(x = NULL, y = "Fraction of chromosome", fill = NULL,
       title = "Callable fraction per chromosome",
       subtitle = sprintf(paste0(
         "Callable: %s of %s bp (%.1f%%). Summed-depth bound: %s x median at panel SNPs. ",
         "Panel SNPs inside the mask: %.1f%%."),
         format(sum(per_chrom$callable), big.mark = ",", scientific = FALSE),
         format(sum(per_chrom$length), big.mark = ",", scientific = FALSE),
         100 * sum(per_chrom$callable) / sum(per_chrom$length),
         p[["x_median"]] %||% "no",
         100 * weighted.mean(per_chrom$panel_snps_callable_frac, per_chrom$panel_snps))) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
print(g)

# 4. along the chromosomes
g <- win |>
  select(name, subgenome, mid_mb, callable, removed_max_depth, pass_missingness) |>
  pivot_longer(c(callable, removed_max_depth, pass_missingness),
               names_to = "what", values_to = "frac") |>
  mutate(what = recode(what, callable = "callable",
                       removed_max_depth = "removed: depth above bound",
                       pass_missingness = "passing missingness")) |>
  ggplot(aes(mid_mb, frac, colour = what)) +
  geom_line(linewidth = 0.3) +
  facet_wrap(~name, scales = "free_x") +
  scale_colour_manual(values = c("#0072B2", "grey60", "#E69F00")) +
  labs(x = "Position (Mb)", y = "Fraction of window", colour = NULL,
       title = "Callable fraction along the chromosomes") +
  theme(legend.position = "bottom")
print(g)

# 5. depth bound against the panel's
if (any(!is.na(stats$panel_median_depth))) {
  g <- stats |>
    ggplot(aes(panel_median_depth, est_depth_median_at_snps, label = name)) +
    geom_abline(colour = "grey60") +
    geom_text(size = 2.5) +
    labs(x = "Panel: median summed FORMAT/DP at SNPs (site_depth table)",
         y = "Mask: median summed MAPQ-filtered depth at panel SNPs",
         title = "Summed depth: mask estimate against the panel's",
         subtitle = "The mask's bound is relative to its own median, so a constant offset does not matter; a large spread between chromosomes would.")
  print(g)
}

invisible(dev.off())
