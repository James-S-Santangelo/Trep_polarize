# Species tree report: the rooted BUSCO tree with every genome's role
# (T. repens subgenome, aligned by Cactus for an outgroup set, tree only),
# patristic distances, and the outgroup-order check.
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
support_name <- snakemake@params[["support_name"]]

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
  read_ogs = read_ogs, support_name = support_name
)

# ── Page 2: patristic distances ──────────────────────────────────────────────
ord <- tree$tip.label[tree$edge[tree$edge[, 2] <= Ntip(tree), 2]]
d <- read_tsv(snakemake@input[["distances"]], show_col_types = FALSE)
d <- bind_rows(d, rename(d, tip1 = tip2, tip2 = tip1)) |>
  mutate(tip1 = factor(tip1, levels = ord), tip2 = factor(tip2, levels = rev(ord)))
print(
  ggplot(d, aes(tip1, tip2, fill = distance)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.3f", distance)), size = 2.3) +
    scale_fill_gradient(low = "#F7FBFF", high = "#08519C") +
    labs(x = NULL, y = NULL, fill = "AA subs/site",
         title = "Patristic distances on the species tree") +
    theme_minimal(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
)

# ── Page 3: outgroup-order check ─────────────────────────────────────────────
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
