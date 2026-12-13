from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import (
    DistanceCalculator, DistanceTreeConstructor,
    ParsimonyScorer, NNITreeSearcher, ParsimonyTreeConstructor
)

aln = AlignIO.read("alignment.fasta", "fasta")

print("drzewo NJ")
calc = DistanceCalculator("blosum62")
dm = calc.get_distance(aln)
nj = DistanceTreeConstructor().nj(dm)
Phylo.write(nj, "tree_NJ.nwk", "newick")
