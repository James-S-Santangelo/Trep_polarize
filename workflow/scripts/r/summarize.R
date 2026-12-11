# Polarization diagnostics across outgroup sets (see rules/summary.smk).
suppressPackageStartupMessages({
  library(tidyverse)
})
log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "message")
sink(log_con, type = "output")

osets <- unlist(snakemake@params[["osets"]])
sg_of <- unlist(snakemake@params[["subgenome"]])
cutoff <- as.numeric(snakemake@params[["cutoff"]])
n_copies <- as.integer(snakemake@params[["n_copies"]])
theme_set(theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank()))

read_many <- function(files, f) {
  if (length(files) == 0) return(tibble())
  map(files, f) |> list_rbind()
}

# ── Per-SNP calls ────────────────────────────────────────────────────────────
calls <- read_many(unlist(snakemake@input[["calls"]]), function(p) {
  read_tsv(p, col_types = cols(.default = col_character()), progress = FALSE,
           col_select = c(`#chrom`, pos, ref, alt, ac, an, p_ref_ancestral, method, aa,
                          read_outgroup_poly)) |>
    mutate(oset = basename(dirname(p)))
}) |>
  rename(chrom = `#chrom`) |>
  mutate(across(c(pos, ac, an), as.integer),
         p_ref_ancestral = suppressWarnings(as.numeric(p_ref_ancestral)),
         read_outgroup_poly = as.integer(read_outgroup_poly),
         subgenome = unname(sg_of[chrom]),
         oset = factor(oset, levels = osets))

pol <- calls |>
  filter(aa != ".") |>
  mutate(derived = if_else(aa == ref, ac, an - ac),
         daf = derived / an,
         daf_bin = cut(daf, breaks = seq(0, 1, by = 0.05), include.lowest = TRUE))

summ <- calls |>
  group_by(oset, subgenome) |>
  summarise(snps = n(),
            resolved = sum(aa != "."),
            frac_resolved = resolved / snps,
            frac_aa_ref = mean(aa == ref),
            frac_aa_alt = mean(aa == alt),
            method_p_major = sum(method == "p_major"),
            method_node1 = sum(method == "node1"),
            method_p_fixed = sum(method == "p_fixed"),
            method_tie = sum(method == "tie"),
            .groups = "drop") |>
  left_join(pol |>
              group_by(oset, subgenome) |>
              summarise(frac_resolved_daf_gt_0.9 = mean(daf > 0.9),
                        frac_resolved_daf_eq_1 = mean(daf == 1),
                        frac_resolved_read_outgroup_poly = mean(read_outgroup_poly == 1),
                        .groups = "drop"),
            by = c("oset", "subgenome"))
write_tsv(summ, snakemake@output[["tsv"]])

# ── Agreement between outgroup sets ──────────────────────────────────────────
pairs <- if (length(osets) > 1) combn(osets, 2, simplify = FALSE) else list()
agree <- map(pairs, function(pr) {
  a <- calls |> filter(oset == pr[1]) |> select(chrom, pos, subgenome, aa1 = aa)
  b <- calls |> filter(oset == pr[2]) |> select(chrom, pos, aa2 = aa)
  inner_join(a, b, by = c("chrom", "pos")) |>
    group_by(subgenome) |>
    summarise(set1 = pr[1], set2 = pr[2], snps = n(),
              both_resolved = sum(aa1 != "." & aa2 != "."),
              agree = sum(aa1 != "." & aa1 == aa2),
              frac_agree_when_both = agree / both_resolved,
              only_set1 = sum(aa1 != "." & aa2 == "."),
              only_set2 = sum(aa1 == "." & aa2 != "."),
              .groups = "drop")
}) |> list_rbind()
write_tsv(agree, snakemake@output[["agreement"]])

# ── est-sfs unfolded SFS, rates ──────────────────────────────────────────────
sfs <- read_many(unlist(snakemake@input[["sfs"]]), function(p) {
  x <- readLines(p, warn = FALSE)
  if (length(x) == 0 || !nzchar(x[1])) return(tibble())
  v <- as.numeric(strsplit(trimws(x[1]), ",")[[1]])
  tibble(oset = basename(dirname(dirname(p))), chrom = basename(dirname(p)),
         derived = seq_along(v) - 1, count = v)
}) |>
  mutate(subgenome = unname(sg_of[chrom]), oset = factor(oset, levels = osets))

rates <- read_many(unlist(snakemake@input[["rates"]]), function(p) {
  read_tsv(p, show_col_types = FALSE, progress = FALSE) |>
    mutate(across(everything(), as.character))
}) |>
  separate_wider_delim(label, ":", names = c("oset", "chrom", "chunk")) |>
  mutate(across(-c(oset, chrom, chunk), as.numeric),
         subgenome = unname(sg_of[chrom]))
write_tsv(rates, snakemake@output[["rates"]])

# ── Input checks ─────────────────────────────────────────────────────────────
long_stats <- function(files, what) {
  read_many(files, function(p) {
    read_tsv(p, show_col_types = FALSE, progress = FALSE) |>
      mutate(across(everything(), as.character), file = p)
  }) |>
    pivot_longer(-any_of(c("chrom", "genome", "metric", "file")),
                 names_to = "stat", values_to = "value") |>
    mutate(source = what)
}
inputs <- bind_rows(
  long_stats(unlist(snakemake@input[["sites"]]), "sites"),
  long_stats(unlist(snakemake@input[["callable"]]), "callable"),
  long_stats(unlist(snakemake@input[["maf"]]), "cactus_maf"),
  long_stats(unlist(snakemake@input[["reads"]]), "read_outgroup"),
  long_stats(unlist(snakemake@input[["input_stats"]]), "est_sfs_input")
)
write_tsv(inputs, snakemake@output[["inputs"]])

# ── Figures ──────────────────────────────────────────────────────────────────
pdf(snakemake@output[["pdf"]], width = 10, height = 6.5)

if (nrow(pol) > 0) {
  daf_tab <- pol |>
    count(oset, subgenome, daf_bin, .drop = FALSE) |>
    group_by(oset, subgenome) |>
    mutate(prop = n / sum(n)) |>
    ungroup() |>
    mutate(mid = (as.integer(daf_bin) - 0.5) * 0.05)
  print(ggplot(daf_tab, aes(mid, prop, colour = oset)) +
          geom_line() + geom_point(size = 1) +
          scale_y_log10() + facet_wrap(~subgenome) +
          labs(x = "Derived allele frequency (full panel, 5% bins)",
               y = "Proportion of polarized SNPs (log scale)", colour = "Outgroup set",
               title = "Derived allele frequency spectrum of polarized SNPs",
               subtitle = paste0("An uptick at high frequency indicates misorientation; cutoff P >= ", cutoff)))
}

if (nrow(sfs) > 0) {
  sfs_tab <- sfs |>
    group_by(oset, subgenome, derived) |>
    summarise(count = sum(count), .groups = "drop") |>
    filter(derived > 0, derived < max(derived)) |>
    group_by(oset, subgenome) |>
    mutate(prop = count / sum(count)) |>
    ungroup()
  print(ggplot(sfs_tab, aes(derived, prop, colour = oset)) +
          geom_line() + scale_y_log10() + facet_wrap(~subgenome) +
          labs(x = paste0("Derived copies (of n = ", n_copies, ")"),
               y = "Proportion of polymorphic sites (log scale)", colour = "Outgroup set",
               title = "est-sfs unfolded SFS (summed over chunks)",
               subtitle = "Estimated directly by est-sfs, with misorientation accounted for probabilistically"))
}

if (nrow(summ) > 0) {
  print(ggplot(summ, aes(oset, frac_resolved, fill = subgenome)) +
          geom_col(position = "dodge") +
          labs(x = "Outgroup set", y = "Fraction of SNPs polarized",
               title = paste0("SNPs polarized at P >= ", cutoff)))
}

if (nrow(rates) > 0) {
  rate_long <- rates |>
    select(oset, subgenome, chunk, starts_with("rate_")) |>
    pivot_longer(starts_with("rate_"), names_to = "rate", values_to = "value")
  print(ggplot(rate_long, aes(oset, value, colour = subgenome)) +
          geom_boxplot(outlier.size = 0.5) + facet_wrap(~rate, scales = "free_y") +
          labs(x = "Outgroup set", y = "est-sfs estimate per chunk",
               title = "est-sfs branch rates across chunks (should be similar within a set)"))
}

cov <- inputs |>
  filter(source == "cactus_maf", stat == "frac_of_ref_acgt") |>
  mutate(value = as.numeric(value), subgenome = unname(sg_of[chrom]))
if (nrow(cov) > 0) {
  print(ggplot(cov, aes(chrom, value, fill = genome)) +
          geom_col(position = "dodge") + coord_flip() +
          labs(x = NULL, y = "Fraction of T. repens A/C/G/T positions with a base",
               title = "Alignment coverage per genome (Cactus); ref_check = T. repens rows"))
}

dev.off()
message("Done")
