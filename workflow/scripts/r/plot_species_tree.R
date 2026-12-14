# Species tree report. The reference topology (concatenated protein tree),
# rooted, with every genome's role (T. repens subgenome, aligned by Cactus for
# an outgroup set, tree only) and branch supports from two data types on the
# same BUSCO loci: codons (headline; drawn with 4-fold-site branch lengths,
# the Cactus guide tree) and amino acids. Then gene/site/quartet concordance
# per branch for both, the two wASTRAL species trees, 4-fold-site patristic
# distances and the outgroup-order check.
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
focal <- unlist(snakemake@params[["focal"]])
cactus <- unlist(snakemake@params[["cactus"]])
read_ogs <- unlist(snakemake@params[["read_outgroups"]])
root_desc <- snakemake@params[["root_desc"]]
root_tips <- as.character(unlist(snakemake@params[["root_tips"]]))

report_line <- function(path, pattern) {
  x <- readLines(path, warn = FALSE)
  str_squish(str_remove(str_subset(x, pattern)[1], "^.*?:"))
}
model_aa <- report_line(snakemake@input[["iqtree_aa"]], "^Best-fit model")
data_aa <- report_line(snakemake@input[["iqtree_aa"]], "^Input data:")
model_4f <- report_line(snakemake@input[["iqtree_4fold"]], "^Best-fit model")
sco_shared <- read_tsv(snakemake@input[["sco_stats"]], show_col_types = FALSE) |>
  filter(genome == "shared_by_all") |> pull(single_copy_buscos)
codon_loci <- read_tsv(snakemake@input[["codon_loci"]], show_col_types = FALSE)
n_codon <- sum(codon_loci$status == "kept")
n_masked <- sum(lengths(str_split(codon_loci$masked[codon_loci$status == "kept" &
                                                    !is.na(codon_loci$masked)], "; ")))
n_4fold <- sum(read_tsv(snakemake@input[["fourfold_stats"]], show_col_types = FALSE)$fourfold_sites)

sup_note <- function(what) c(
  paste0("Node labels (", what, "): UFBoot / gCF / sCF / wASTRAL local PP for the branch ",
         "leading to the node (UFBoot, gCF, sCF in %)."),
  paste("UFBoot '-': branch not in this data type's concatenated tree.",
        "Red: UFBoot < 95 or '-', or local PP < 0.95.")
)
sup_red <- function(x) {
  p <- str_split_fixed(x, "/", 4)
  ufb <- suppressWarnings(as.numeric(p[, 1]))
  lpp <- suppressWarnings(as.numeric(p[, 4]))
  p[, 1] == "-" | (!is.na(ufb) & ufb < 95) | (!is.na(lpp) & lpp < 0.95)
}

pdf(snakemake@output[["pdf"]], width = 11, height = 8.5)

# ── Page 1: codon supports, 4-fold-site branch lengths ───────────────────────
draw_genome_tree(
  read.tree(snakemake@input[["tree_nt"]]), labels = labels, roles = roles,
  focal = focal, cactus = cactus,
  main = "Species tree: codon supports, 4-fold-site branch lengths (Cactus guide tree)",
  sub = paste(c(
    paste0(n_codon, " codon loci of ", sco_shared, " single-copy BUSCOs (", n_masked,
           " genome copies masked)"),
    paste(n_4fold, "4-fold sites"),
    if (!is.na(model_4f)) paste("4-fold model", model_4f),
    "codon supermatrix partitioned by codon position",
    "topology: protein tree", paste("rooted", root_desc)
  ), collapse = "; "),
  read_ogs = read_ogs, shorten = root_tips,
  scale_label = "substitutions / 4-fold site",
  node_note = sup_note("codon data"), red_if = sup_red
)

# ── Page 2: protein supports, protein branch lengths ─────────────────────────
draw_genome_tree(
  read.tree(snakemake@input[["tree_aa"]]), labels = labels, roles = roles,
  focal = focal, cactus = cactus,
  main = "Species tree: amino-acid supports and branch lengths (reference topology)",
  sub = paste(c(
    if (length(sco_shared) && !is.na(sco_shared)) paste(sco_shared, "BUSCOs single-copy in all genomes"),
    if (!is.na(data_aa)) data_aa,
    if (!is.na(model_aa)) paste("model", model_aa),
    paste("rooted", root_desc)
  ), collapse = "; "),
  read_ogs = read_ogs, shorten = root_tips,
  scale_label = "amino-acid substitutions / site",
  node_note = sup_note("amino-acid data"), red_if = sup_red
)

# ── Page 3: concordance per branch, both data types ──────────────────────────
read_bs <- function(path, data) {
  read_tsv(path, show_col_types = FALSE, na = "NA") |> mutate(data = data)
}
bs_all <- bind_rows(read_bs(snakemake@input[["table_nt"]], "Codons"),
                    read_bs(snakemake@input[["table_aa"]], "Amino acids"))
if (nrow(bs_all) > 0) {
  cu <- bs_all |>
    group_by(clade) |>
    summarise(
      n_tips = first(n_tips),
      cu_note = paste0(data, ": ", ifelse(is.na(coalescent_units), "CU undefined",
                                          sprintf("%.2f CU", coalescent_units)),
                       ifelse(in_concat_tree, "", ", not in concat. tree"),
                       ifelse(in_astral_tree, "", ", not in wASTRAL tree"),
                       collapse = "; "),
      .groups = "drop"
    )
  bs <- bs_all |>
    left_join(select(cu, clade, cu_note), by = "clade") |>
    mutate(
      branch = paste0(str_wrap(str_replace_all(clade, ",", ", "), 70),
                      "\n(", n_tips, " tips; ", cu_note, ")"),
      branch = fct_reorder(branch, n_tips),
      data = factor(data, levels = c("Codons", "Amino acids"))
    )
  alt <- function(a, b) tibble(hi = pmax(a, b), lo = pmin(a, b))
  long <- bind_rows(
    bs |> transmute(branch, data, method = "Gene trees (gCF)", concordant = gCF,
                    alt(gDF1, gDF2), other = gDFP),
    bs |> transmute(branch, data, method = "Sites (sCF)", concordant = sCF,
                    alt(sDF1, sDF2), other = 0),
    bs |> transmute(branch, data, method = "wASTRAL quartets", concordant = 100 * q1,
                    alt(100 * q2, 100 * q3), other = 0)
  ) |>
    pivot_longer(c(concordant, hi, lo, other), names_to = "part", values_to = "pct") |>
    mutate(part = factor(recode(part, concordant = "supports the branch",
                                hi = "commoner alternative", lo = "rarer alternative",
                                other = "other topologies (gene trees)"),
                         levels = c("other topologies (gene trees)", "rarer alternative",
                                    "commoner alternative", "supports the branch")))
  print(
    ggplot(long, aes(pct, branch, fill = part)) +
      geom_col(width = 0.75) +
      geom_vline(xintercept = 100 / 3, linetype = 2, linewidth = 0.3) +
      facet_grid(cols = vars(data, method)) +
      scale_fill_manual(values = c("supports the branch" = "#2E86C1",
                                   "commoner alternative" = "#E67E22",
                                   "rarer alternative" = "#F5CBA7",
                                   "other topologies (gene trees)" = "grey80")) +
      labs(x = "% of gene trees / sites / quartets", y = NULL, fill = NULL,
           title = "Concordance of each branch of the reference species tree (clade below the branch)",
           subtitle = str_wrap(paste(
             "Under incomplete lineage sorting alone, the two alternatives are about equally",
             "common and the supporting share falls towards 1/3 (dashed) as the branch gets",
             "shorter in coalescent units (CU). A strongly unequal pair suggests introgression or",
             "systematic error. gCF is pulled down by gene-tree error on short BUSCO alignments,",
             "more so for amino acids, which carry fewer informative sites at shallow branches.",
             "Codons and amino acids disagreeing on a branch point to systematic error in one."
           ), 190)) +
      theme_bw(base_size = 7) +
      theme(legend.position = "bottom", panel.grid.minor = element_blank())
  )
}

# ── Pages 4-5: wASTRAL species trees ─────────────────────────────────────────
for (dt in c("nt", "aa")) {
  name <- c(nt = "codon", aa = "amino-acid")[[dt]]
  tab <- if (dt == "nt") filter(bs_all, data == "Codons") else filter(bs_all, data == "Amino acids")
  draw_genome_tree(
    read.tree(snakemake@input[[paste0("astral_", dt)]]), labels = labels, roles = roles,
    focal = focal, cactus = cactus,
    main = paste0("wASTRAL species tree from ", name,
                  " locus trees (weighted by aBayes support and branch length)"),
    sub = paste0(sum(tab$in_astral_tree), " of ", nrow(tab), " internal branches of the ",
                 "reference tree are also in this tree; rooted like it where possible"),
    read_ogs = character(), use_lengths = FALSE,
    node_note = paste("Node labels: local posterior probability / quartet support q1",
                      "(fraction of locus-tree quartets agreeing). Red: local PP < 0.95."),
    red_if = function(x) {
      v <- suppressWarnings(as.numeric(str_split_fixed(x, "/", 2)[, 1]))
      !is.na(v) & v < 0.95
    }
  )
}

# ── Page 6: patristic distances, 4-fold sites ────────────────────────────────
tree <- read.tree(snakemake@input[["tree_nt"]])
ord <- tree$tip.label[tree$edge[tree$edge[, 2] <= Ntip(tree), 2]]
d <- read_tsv(snakemake@input[["distances"]], show_col_types = FALSE)
d <- bind_rows(d, rename(d, tip1 = tip2, tip2 = tip1)) |>
  mutate(tip1 = factor(tip1, levels = ord), tip2 = factor(tip2, levels = rev(ord)))
in_rest <- !(d$tip1 %in% root_tips | d$tip2 %in% root_tips)
fill_max <- max(d$distance[if (any(in_rest)) in_rest else TRUE])
print(
  ggplot(d, aes(tip1, tip2, fill = distance)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.3f", distance)), size = 2.3) +
    scale_fill_gradient(low = "#F7FBFF", high = "#08519C", limits = c(0, fill_max),
                        oob = scales::squish) +
    labs(x = NULL, y = NULL, fill = "subs / 4-fold site",
         title = "Patristic distances on the species tree (4-fold degenerate sites)",
         subtitle = if (length(root_tips)) paste0(
           "Colour scale spans distances among the other genomes; pairs with ",
           paste(root_tips, collapse = ", "), " are shown at its maximum colour")) +
    theme_minimal(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
)

# ── Page 7: outgroup-order check ─────────────────────────────────────────────
chk <- read_tsv(snakemake@input[["check"]], show_col_types = FALSE,
                col_types = cols(.default = col_character()))
draw_table_page(
  chk |> select(oset, subgenome, focal, outgroups, check, unchecked, distances),
  title = "Outgroup-order check",
  note = paste(
    "est-sfs assumes the unrooted topology ((focal, o1), o2), o3: only the choice of o1",
    "(the outgroup sister to the focal subgenome among those listed) is constrained;",
    "o2 and o3 can be listed in either order. Read-based outgroups are not in the tree",
    "and are not checked. Distances: 4-fold sites."
  )
)
dev.off()
message("Done")
