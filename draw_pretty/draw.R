library(ape)
library(ggplot2)
library(ggtree)

# ===== USTAWIENIA =====
# ML
# PLIK_DRZEWA <- "../make_trees/tree_ML/tree.treefile"
# PLIK_WYNIK  <- "drzewo_ML.pdf"
# TITLE <- "DRZEWO ML"
# MP
PLIK_DRZEWA <- "../make_trees/tree_MP.nex"
PLIK_WYNIK  <- "drzewo_MP.pdf"
TITLE <- "DRZEWO MP"
# # NJ
# PLIK_DRZEWA <- "../make_trees/tree_NJ.nwk"
# PLIK_WYNIK  <- "drzewo_NJ.pdf"
# TITLE <- "DRZEWO NJ"

PLIK_CSV    <- "../generate_101/hemoglobin_alpha_101.csv"
OUTGROUP    <- NULL     # numer Accession grupy zewnętrznej
DLUGOSCI    <- TRUE     # FALSE = kladogram (bez długości gałęzi)
# ======================

# drzewo
tree <- if (grepl("\\.nex(us)?$", PLIK_DRZEWA, ignore.case = TRUE)) {
  read.nexus(PLIK_DRZEWA)
} else {
  read.tree(PLIK_DRZEWA)
}
if (inherits(tree, "multiPhylo")) tree <- consensus(tree, p = 0.5)
if (!is.null(OUTGROUP)) tree <- root(tree, outgroup = OUTGROUP, resolve.root = TRUE)

# taksonomia (liście drzewa to numery Accession)
meta <- read.csv(PLIK_CSV, check.names = FALSE)
meta$label <- trimws(meta$Accession)
meta <- meta[!duplicated(meta$label), ]
meta$Family[is.na(meta$Family)] <- "brak rodziny"
meta$podpis <- paste0(meta$Species, " (", meta$Family, ")")
meta <- meta[, c("label", setdiff(names(meta), "label"))]

brak <- setdiff(tree$tip.label, meta$label)
if (length(brak) > 0) message("Brak w CSV: ", paste(brak, collapse = ", "))

# osobny kolor dla każdej rodziny
rodziny <- sort(unique(meta$Family))
kolory <- setNames(
  hcl(h = (seq_along(rodziny) * 137.5) %% 360, c = 90,
      l = rep_len(c(35, 50, 65), length(rodziny))),
  rodziny)

# rysunek
p <- if (DLUGOSCI) ggtree(tree) else ggtree(tree, branch.length = "none")
p <- p %<+% meta +
  geom_tippoint(aes(color = Family), size = 2) +
  geom_tiplab(
    aes(label = podpis, color = Family),
    offset = if (DLUGOSCI) 0.015 else 0.5,
    size = 3,
    show.legend = FALSE
  ) +
  scale_color_manual(values = kolory, name = "Rodzina") +
  annotation_custom(
    grid::textGrob(
      TITLE,
      x = grid::unit(0.99, "npc"),
      y = grid::unit(0.99, "npc"),
      just = c("right", "top"),
      gp = grid::gpar(fontsize = 24, fontface = "bold")
    )
  ) +
  theme(
    legend.position = "none",
    plot.margin = ggplot2::margin(t = 5, r = 5, b = 5, l = 5)
  ) +
  hexpand(0.8)

ggsave(PLIK_WYNIK, p, width = 9.5,
       height = max(6, Ntip(tree) * 0.15), limitsize = FALSE)

# ggsave(PLIK_WYNIK, p, width = 12,
#        height = max(6, Ntip(tree) * 0.2), limitsize = FALSE)
message("Zapisano ", PLIK_WYNIK)