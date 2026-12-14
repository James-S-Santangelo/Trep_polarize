# Shared drawing helpers for plot_species_tree.R and plot_cactus_qc.R.

ROLE_COLOURS <- c(focal = "#B03A2E", cactus = "#1F618D", tree_only = "grey45")

# Phylogram (or cladogram) with coloured tip labels ("name  species  [roles]").
# Internal node labels (tree$node.label) are drawn at their nodes; red_if(label)
# returns TRUE for labels to show in red; node_note explains them. Terminal
# branches of the `shorten` tips (a distant rooting outgroup) longer than 40%
# of the rest of the tree's depth are drawn at that length, marked "//", with
# the true length added to the tip label.
draw_genome_tree <- function(tree, labels, roles, focal, cactus, main, sub,
                             read_ogs = character(), node_note = NULL,
                             red_if = function(x) rep(FALSE, length(x)),
                             use_lengths = TRUE, shorten = character(),
                             scale_label = "substitutions / site") {
  sup <- tree$node.label
  tips <- tree$tip.label
  short_edges <- integer()
  short_len <- setNames(numeric(), character())
  shorten <- intersect(shorten, tips)
  if (use_lengths && length(shorten) && length(shorten) < Ntip(tree) - 1) {
    rest_depth <- max(node.depth.edgelength(drop.tip(tree, shorten)))
    shown <- 0.4 * rest_depth
    for (s in shorten) {
      e <- which(tree$edge[, 2] == match(s, tips))
      if (tree$edge.length[e] > shown) {
        short_len[s] <- tree$edge.length[e]
        tree$edge.length[e] <- shown
        short_edges <- c(short_edges, e)
      }
    }
    # a zero-length ingroup stem at the root would draw the ingroup crown on
    # the root's line; give it a short display length
    root_edges <- which(tree$edge[, 1] == Ntip(tree) + 1)
    stem <- setdiff(root_edges, short_edges)
    if (length(short_edges) && length(stem) == 1 && tree$edge.length[stem] == 0) {
      tree$edge.length[stem] <- 0.05 * rest_depth
    }
  }
  cat_of <- ifelse(tips %in% focal, "focal",
                   ifelse(tips %in% cactus, "cactus", "tree_only"))
  lab <- ifelse(is.na(labels[tips]), tips, paste0(tips, "  ", labels[tips]))
  r <- roles[tips]
  lab <- ifelse(is.na(r) | r == "", lab, paste0(lab, "   [", r, "]"))
  sl <- short_len[tips]
  lab <- ifelse(is.na(sl), lab, sprintf("%s   (branch shortened; length %.3f)", lab, sl))
  tree$tip.label <- lab
  leg <- c(focal = "T. repens subgenome (focal)",
           cactus = "aligned by Cactus (used by an outgroup set)",
           tree_only = "species tree only")
  present <- names(leg)[names(leg) %in% unique(cat_of)]
  # bottom margin: scale label, notes, read-based outgroups, then the colour key
  n_lines <- use_lengths + length(node_note) + (length(read_ogs) > 0) + length(present)
  op <- par(mar = c(n_lines + 1.5, 1, 4, 1))
  on.exit(par(op))
  depth <- if (use_lengths) max(node.depth.edgelength(tree)) else max(node.depth(tree))
  # y from 0: room below the lowest tip for the scale bar
  plot.phylo(tree, tip.color = ROLE_COLOURS[cat_of], cex = 0.8, underscore = TRUE,
             use.edge.length = use_lengths, show.node.label = FALSE,
             label.offset = if (use_lengths) 0.0005 else 0.2, no.margin = FALSE,
             x.lim = c(0, depth * 2.6), y.lim = c(0, Ntip(tree)))
  if (length(short_edges)) {
    edgelabels("//", edge = short_edges, frame = "none", cex = 0.9, font = 2)
  }
  if (!is.null(sup) && any(nzchar(sup) & !is.na(sup))) {
    show <- nzchar(sup) & !is.na(sup)
    nodes <- Ntip(tree) + seq_along(sup)
    nodelabels(sup[show], node = nodes[show], frame = "none", adj = c(1.08, -0.45),
               cex = 0.62, col = ifelse(red_if(sup[show]), "#C0392B", "grey20"))
  }
  line <- 1
  if (use_lengths) {
    add.scale.bar(x = 0, y = 0.3, cex = 0.7)
    mtext(scale_label, side = 1, line = line, adj = 0, cex = 0.7)
    line <- line + 1
  }
  for (nn in node_note) {     # one margin line per element
    mtext(nn, side = 1, line = line, adj = 0, cex = 0.7)
    line <- line + 1
  }
  title(main = main, cex.main = 1)
  mtext(sub, side = 3, line = 0.3, cex = 0.7)
  if (length(read_ogs)) {
    mtext(paste("Read-based outgroups (not in the tree):",
                paste(names(read_ogs), read_ogs, sep = " = ", collapse = "; ")),
          side = 1, line = line, adj = 0, cex = 0.7)
    line <- line + 1
  }
  # colour key below the notes, so it never covers a tip or a note
  for (i in seq_along(present)) {
    mtext(leg[[present[i]]], side = 1, line = line + i - 1, adj = 0, cex = 0.7,
          col = ROLE_COLOURS[[present[i]]])
  }
}

# A data frame drawn as a plain text table on its own page.
draw_table_page <- function(df, title, note = NULL) {
  df <- mutate(df, across(everything(), as.character))
  long <- df |>
    mutate(row = row_number()) |>
    pivot_longer(-row, names_to = "col", values_to = "value") |>
    mutate(col = factor(col, levels = names(df)))
  hdr <- tibble(row = 0, col = factor(names(df), levels = names(df)), value = names(df))
  p <- ggplot(bind_rows(hdr, long), aes(col, -row, label = value)) +
    geom_text(aes(fontface = ifelse(row == 0, "bold", "plain")), size = 2.6) +
    labs(title = title, caption = if (!is.null(note)) str_wrap(note, 160) else NULL) +
    scale_y_continuous(limits = c(-max(nrow(df), 30) - 1, 1)) +
    theme_void(base_size = 10) +
    theme(plot.margin = margin(20, 20, 20, 20), plot.caption = element_text(hjust = 0))
  print(p)
}
