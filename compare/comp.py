import csv, os
from Bio import Phylo
from Bio.Phylo.Consensus import majority_consensus

ML_TREE = "../make_trees/tree_ML/tree.treefile"
MP_TREE = "../make_trees/tree_MP.nex"
NJ_TREE = "../make_trees/tree_NJ.nwk"


TREES = {"ML": ML_TREE, "NJ": NJ_TREE, "MP": MP_TREE}
CSV_FILE = "../generate_101/hemoglobin_alpha_101.csv"
REPORT = "taxonomy_comparison_all.txt"

# --- Wczytaj CSV: mapowanie accession -> (species, family, order) ---
acc2tax = {}     # accession -> {species, family, order}
with open(CSV_FILE, encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        acc = row.get("Accession", "").strip()
        sp  = row.get("Species", "").strip()
        if not acc or not sp:
            continue
        acc2tax[acc] = {
            "species": sp.replace(" ", "_"),
            "family":  row.get("Family", "NA").strip(),
            "order":   row.get("Order",  "NA").strip(),
        }
print(f"CSV: {len(acc2tax)} accessionów")

def is_monophyletic(tree, species_set):
    for clade in tree.get_nonterminals():
        leaves = {t.name for t in clade.get_terminals()}
        if leaves & species_set and leaves == species_set:
            return True
    return False

def analyze_tree(path):
    if path.lower().endswith((".nex", ".nexus")):
        trees = list(Phylo.parse(path, "nexus"))
        if not trees:
            raise ValueError(f"No trees found in {path}")
        tree = majority_consensus(trees, cutoff=0.5)
    else:
        tree = Phylo.read(path, "newick")
    # Przemianuj liście: accession -> species
    renamed = 0
    for t in tree.get_terminals():
        key = t.name.strip()
        if key in acc2tax:
            t.name = acc2tax[key]["species"]
            renamed += 1
    print(f"  {path}: {renamed} / 101 liści zmapowanych")
    if renamed == 0:
        return {}, {}

    leaves_in_tree = {t.name for t in tree.get_terminals()}

    by_family, by_order = {}, {}
    for acc, tax in acc2tax.items():
        sp = tax["species"]
        if sp not in leaves_in_tree:
            continue
        by_family.setdefault(tax["family"], set()).add(sp)
        by_order.setdefault(tax["order"], set()).add(sp)

    fam_result = {f: (len(m), is_monophyletic(tree, m)) for f, m in by_family.items() if len(m) >= 2}
    order_result = {o: (len(m), is_monophyletic(tree, m)) for o, m in by_order.items() if len(m) >= 2}
    return fam_result, order_result

# --- Analiza ---
results = {}
for method, path in TREES.items():
    if not os.path.exists(path):
        print(f"⚠️  {method}: brak {path}")
        continue
    print(f"Analizuję {method}...")
    results[method] = analyze_tree(path)

if not results:
    raise SystemExit("❌ brak drzew do analizy")

# --- Raport ---
with open(REPORT, "w", encoding="utf-8") as f:
    f.write("PORÓWNANIE DRZEW ML / NJ / MP Z TAKSONOMIĄ NCBI\n" + "=" * 70 + "\n\n")
    for key, label in [("family", "RODZINY"), ("order", "RZĘDY")]:
        f.write(f"\n{label}\n" + "-" * 70 + "\n")
        f.write(f"{'Nazwa':25s} {'N':>3s}  {'ML':^4s} {'NJ':^4s} {'MP':^4s}  Zgodność\n")
        all_names = sorted(set().union(*[set(r[0 if key=="family" else 1].keys()) for r in results.values()]))
        for name in all_names:
            cells, statuses, n = [], [], 0
            for method in ["ML", "NJ", "MP"]:
                d = results.get(method, ({},{}))[0 if key=="family" else 1]
                if name in d:
                    n, mono = d[name]
                    cells.append("✅" if mono else "❌")
                    statuses.append(mono)
                else:
                    cells.append("—")
            if all(statuses): s = "wszystkie zgodne"
            elif not any(statuses): s = "wszystkie niezgodne"
            else: s = "rozbieżne między metodami"
            f.write(f"{name:25s} {n:>3d}  {cells[0]:^4s} {cells[1]:^4s} {cells[2]:^4s}  {s}\n")

print(f"\n✅ Raport: {REPORT}")