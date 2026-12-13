library(ape)
library(phangorn)

# ===== STAŁE =====
PLIK_MSA <- "../make_trees/alignment.fasta"   # DOPASOWANE sekwencje (MSA)
PLIK_NJ  <- "../make_trees/tree_NJ.nwk"
PLIK_MP  <- "../make_trees/tree_MP.nex"
PLIK_ML  <- "../make_trees/tree_ML/tree.treefile"
MODEL    <- "JTT"    # model aminokwasowy (ten sam, co przy budowie drzew)
POWT     <- 100      # liczba powtórzeń bootstrap
SEED     <- 42
# =================

set.seed(SEED)

# dane: nazwa sekwencji = tekst do pierwszej spacji (Accession)
aln <- read.phyDat(PLIK_MSA, format = "fasta", type = "AA")
names(aln) <- sub(" .*", "", names(aln))

wczytaj <- function(plik) {
  t <- if (grepl("\\.nex(us)?$", plik, ignore.case = TRUE)) {
    read.nexus(plik)
  } else {
    read.tree(plik)
  }
  if (inherits(t, "multiPhylo")) t <- consensus(t, p = 0.5)
  brak <- setdiff(t$tip.label, names(aln))
  if (length(brak) > 0 || length(t$tip.label) != length(names(aln)))
    stop("Nazwy w ", plik, " nie zgadzają się z alignmentem")
  t$node.label <- NULL
  unroot(t)
}
pliki <- c(NJ = PLIK_NJ, MP = PLIK_MP, ML = PLIK_ML)
drzewa <- lapply(pliki[file.exists(pliki)], wczytaj)
if (length(drzewa) < 1) stop("Za mało plików z drzewami (minimum: 1), sprawdź ścieżki")

# ----- bootstrap -----
powtorzenia <- list()

if ("NJ" %in% names(drzewa)) {
  message("Bootstrap NJ...")
  powtorzenia$NJ <- bootstrap.phyDat(aln,
    function(x) NJ(dist.ml(x, model = MODEL)), bs = POWT)
}

if ("MP" %in% names(drzewa)) {
  message("Bootstrap MP (może potrwać)...")
  powtorzenia$MP <- bootstrap.phyDat(aln, function(x)
    pratchet(x, trace = 0, minit = 10, maxit = 100, all = FALSE), bs = POWT)
}

if ("ML" %in% names(drzewa)) {
  message("Bootstrap ML (potrwa najdłużej)...")
  start <- drzewa$ML
  if (is.null(start$edge.length)) start <- nnls.phylo(start, dist.ml(aln, model = MODEL))
  fit <- pml(start, data = aln, model = MODEL, k = 4)
  fit <- optim.pml(fit, optGamma = TRUE, rearrangement = "none",
                   control = pml.control(trace = 0))
  powtorzenia$ML <- bootstrap.pml(fit, bs = POWT, optNni = TRUE,
                                  control = pml.control(trace = 0))
}

# ----- wsparcie węzłów na Twoich drzewach -----
for (m in names(drzewa)) {
  t <- addConfidences(drzewa[[m]], powtorzenia[[m]])
  w <- round(100 * as.numeric(t$node.label))
  cat(sprintf("%s: średni bootstrap %.1f%%, węzłów >= 70%%: %d z %d\n",
              m, mean(w, na.rm = TRUE), sum(w >= 70, na.rm = TRUE), sum(!is.na(w))))
  t$node.label <- ifelse(is.na(w), "", w)
  write.tree(t, paste0("tree_", m, "_bootstrap.nwk"))
}
