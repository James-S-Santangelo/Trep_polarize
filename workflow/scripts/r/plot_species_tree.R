# Species tree report: the rooted BUSCO tree with every genome's role
# (T. repens subgenome, aligned by Cactus for an outgroup set, tree only) and
# all branch supports, gene/site/quartet concordance per branch, the wASTRAL
# species tree, patristic distances, and the outgroup-order check.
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

tree <- read.tree(snakemake@input[["tree"]])
iq <- readLines(snakemake@input[["iqtree"]], warn = FALSE)
model <- str_squish(str_remove(str_subset(iq, "^Best-fit model")[1], "^.*?:"))
data_line <- str_squish(str_remove(str_subset(iq, "^Input data:")[1], "^Input data:"))
sco_shared <- read_tsv(snakemake@input[["sco_stats"]], show_col_types = FALSE) |>
  filter(genome == "shared_by_all") |> pull(single_copy_buscos)

pdf(snakemake@output[["pdf"]], width = 11, height = 8.5)

# ── Page 1: tree ─────────────────────────────────────────────────────────────
draw_genome_tree(
  tree, labels = labels, roles = roles, focal = focal, cactus = cactus,
  main = "Species tree (single-copy BUSCOs, amino acids)",
  sub = paste(c(
    if (length(sco_shared) && !is.na(sco_shared)) paste(sco_shared, "BUSCOs single-copy in all genomes"),
    if (!is.na(data_line)) data_line,
    if (!is.na(model)) paste("model", model),
    paste("rooted", root_desc)
  ), collapse = "; "),
  read_ogs = read_ogs, shorten = root_tips,
  node_note = paste(
    "Node labels: UFBoot / gCF / sCF / wASTRAL local PP for the branch leading to the node",
    "(UFBoot, gCF, sCF in %). Red: UFBoot < 95 or local PP < 0.95."
  ),
  red_if = function(x) {
    p <- str_split_fixed(x, "/", 4)
    ufb <- suppressWarnings(as.numeric(p[, 1]))
    lpp <- suppressWarnings(as.numeric(p[, 4]))
    (!is.na(ufb) & ufb < 95) | (!is.na(lpp) & lpp < 0.95)
  }
)

# ── Page 2: concordance per branch ───────────────────────────────────────────
bs <- read_tsv(snakemake@input[["table"]], show_col_types = FALSE, na = "NA")
if (nrow(bs) > 0) {
  bs <- bs |>
    mutate(
      branch = str_wrap(str_replace_all(clade, ",", ", "), 70),
      branch = paste0(branch, "\n(", n_tips, " tips; ",
                      ifelse(is.na(coalescent_units), "CU undefined: no discordance",
                             sprintf("%.2f coalescent units", coalescent_units)),
                      ifelse(in_astral_tree, "", "; NOT in wASTRAL tree"), ")"),
      branch = fct_reorder(branch, n_tips)
    )
  alt <- function(a, b) tibble(hi = pmax(a, b), lo = pmin(a, b))
  long <- bind_rows(
    bs |> transmute(branch, method = "Gene trees (gCF)", concordant = gCF,
                    alt(gDF1, gDF2), other = gDFP),
    bs |> transmute(branch, method = "Sites (sCF)", concordant = sCF,
                    alt(sDF1, sDF2), other = 0),
    bs |> transmute(branch, method = "wASTRAL quartets", concordant = 100 * q1,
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
      facet_wrap(~method, nrow = 1) +
      scale_fill_manual(values = c("supports the branch" = "#2E86C1",
                                   "commoner alternative" = "#E67E22",
                                   "rarer alternative" = "#F5CBA7",
                                   "other topologies (gene trees)" = "grey80")) +
      labs(x = "% of gene trees / sites / quartets", y = NULL, fill = NULL,
           title = "Concordance of each branch of the species tree (clade below the branch)",
           subtitle = str_wrap(paste(
             "Under incomplete lineage sorting alone, the two alternatives are about equally",
             "common and the supporting share falls towards 1/3 (dashed) as the branch gets",
             "shorter in coalescent units. A strongly unequal pair suggests introgression or",
             "systematic error. gCF is pulled down by gene-tree error on short BUSCO alignments."
           ), 170)) +
      theme_bw(base_size = 8) +
      theme(legend.position = "bottom", panel.grid.minor = element_blank())
  )
}

# ── Page 3: wASTRAL species tree ─────────────────────────────────────────────
at <- read.tree(snakemake@input[["astral"]])
n_shared <- sum(bs$in_astral_tree)
draw_genome_tree(
  at, labels = labels, roles = roles, focal = focal, cactus = cactus,
  main = "wASTRAL species tree (locus trees weighted by aBayes support and branch length)",
  sub = paste0(n_shared, " of ", nrow(bs), " internal branches of the concatenated tree are also ",
               "in this tree; rooted like the concatenated tree where possible"),
  read_ogs = character(), use_lengths = FALSE,
  node_note = paste("Node labels: local posterior probability / quartet support q1",
                    "(fraction of locus-tree quartets agreeing). Red: local PP < 0.95."),
  red_if = function(x) {
    v <- suppressWarnings(as.numeric(str_split_fixed(x, "/", 2)[, 1]))
    !is.na(v) & v < 0.95
  }
)

# ── Page 4: patristic distances ──────────────────────────────────────────────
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
    labs(x = NULL, y = NULL, fill = "AA subs/site",
         title = "Patristic distances on the species tree",
         subtitle = if (length(root_tips)) paste0(
           "Colour scale spans distances among the other genomes; pairs with ",
           paste(root_tips, collapse = ", "), " are shown at its maximum colour")) +
    theme_minimal(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
)

# ── Page 5: outgroup-order check ─────────────────────────────────────────────
chk <- read_tsv(snakemake@input[["check"]], show_col_types = FALSE,
                col_types = cols(.default = col_character()))
draw_table_page(
  chk |> select(oset, subgenome, focal, outgroups, check, unchecked, distances),
  title = "Outgroup-order check",
  note = paste(
    "est-sfs assumes the unrooted topology ((focal, o1), o2), o3: only the choice of o1",
    "(the outgroup sister to the focal subgenome among those listed) is constrained;",
    "o2 and o3 can be listed in either order. Read-based outgroups are not in the tree",
    "and are not checked."
  )
)
dev.off()
message("Done")
