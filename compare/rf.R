library(ape)
library(phangorn)

# ===== STAŁE =====
PLIK_NJ <- "../make_trees/tree_NJ.nwk"
PLIK_MP <- "../make_trees/tree_MP.nex"
PLIK_ML <- "../make_trees/tree_ML/tree.treefile"
# =================

wczytaj <- function(plik) {
  t <- if (grepl("\\.nex(us)?$", plik, ignore.case = TRUE)) {
    read.nexus(plik)
  } else {
    read.tree(plik)
  }
  if (inherits(t, "multiPhylo")) t <- consensus(t, p = 0.5)
  unroot(t)
}
pliki <- c(NJ = PLIK_NJ, MP = PLIK_MP, ML = PLIK_ML)
drzewa <- lapply(pliki[file.exists(pliki)], wczytaj)
if (length(drzewa) < 2) stop("Za mało plików z drzewami (minimum: 2), sprawdź ścieżki")

# ----- odległość Robinsona-Fouldsa -----
rf <- expand.grid(A = names(drzewa), B = names(drzewa), stringsAsFactors = FALSE)
rf <- rf[match(rf$A, names(drzewa)) < match(rf$B, names(drzewa)), ]
rf$RF <- mapply(function(a, b) RF.dist(drzewa[[a]], drzewa[[b]]), rf$A, rf$B)
rf$RF_norm <- mapply(function(a, b)
  RF.dist(drzewa[[a]], drzewa[[b]], normalize = TRUE), rf$A, rf$B)
print(rf, row.names = FALSE)
write.csv(rf, "odleglosci_RF.csv", row.names = FALSE)