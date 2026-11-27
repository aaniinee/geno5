from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import (
    DistanceCalculator, DistanceTreeConstructor,
    ParsimonyScorer, NNITreeSearcher, ParsimonyTreeConstructor
)

aln = AlignIO.read("alignment.fasta", "fasta")
print(f"Wczytano: {len(aln)} sekwencji, {aln.get_alignment_length()} kolumn")

# --- NJ ---
print("Buduję drzewo NJ...")
calc = DistanceCalculator("blosum62")
dm = calc.get_distance(aln)
nj = DistanceTreeConstructor().nj(dm)
Phylo.write(nj, "tree_NJ.nwk", "newick")
print("  -> tree_NJ.nwk")

# --- MP (start od NJ) ---
print("Buduję drzewo MP...")
scorer = ParsimonyScorer()
searcher = NNITreeSearcher(scorer)
mp = ParsimonyTreeConstructor(searcher, nj).build_tree(aln)
Phylo.write(mp, "tree_MP.nwk", "newick")
print("  -> tree_MP.nwk")