import csv
from Bio import Phylo

# --- Pliki wejściowe ---
TREES = {
    "ML": "tree_ML.treefile",
    "NJ": "tree_NJ.nwk",
    "MP": "tree_MP.nwk",
}
CSV_FILE = "hemoglobin_alpha_101.csv"
REPORT = "taxonomy_comparison_all.txt"

# --- Wczytaj taksonomię z CSV ---
taxonomy = {}
with open(CSV_FILE, encoding="utf-8") as f:
    for row in csv.DictReader(f):
        species = row["Species"].replace(" ", "_")
        taxonomy[species] = {
            "family": row["Family"],
            "order": row["Order"],
        }

# --- Funkcja: czy dany zbiór gatunków tworzy jeden klaster? ---
def is_monophyletic(tree, species_set):
    for clade in tree.get_nonterminals():
        leaves = {t.name for t in clade.get_terminals()}
        if leaves & species_set:
            if leaves == species_set:
                return True
    return False

# --- Funkcja: analiza jednego drzewa ---
def analyze_tree(tree_file):
    tree = Phylo.read(tree_file, "newick")
    leaves_in_tree = {t.name for t in tree.get_terminals()}

    by_family, by_order = {}, {}
    for sp, tax in taxonomy.items():
        if sp not in leaves_in_tree:
            continue
        by_family.setdefault(tax["family"], set()).add(sp)
        by_order.setdefault(tax["order"], set()).add(sp)

    fam_result = {}
    for fam, members in by_family.items():
        if len(members) < 2:
            continue
        fam_result[fam] = (len(members), is_monophyletic(tree, members))

    order_result = {}
    for order, members in by_order.items():
        if len(members) < 2:
            continue
        order_result[order] = (len(members), is_monophyletic(tree, members))

    return fam_result, order_result

# --- Analiza wszystkich drzew ---
results = {}
for method, path in TREES.items():
    print(f"Analizuję drzewo {method} ({path})...")
    results[method] = analyze_tree(path)

# --- Raport ---
with open(REPORT, "w", encoding="utf-8") as f:
    f.write("PORÓWNANIE DRZEW ML / NJ / MP Z TAKSONOMIĄ NCBI\n")
    f.write("=" * 70 + "\n\n")

    # --- RODZINY ---
    f.write("RODZINY (family)\n")
    f.write("-" * 70 + "\n")
    f.write(f"{'Rodzina':20s} {'N':>3s}  {'ML':^10s} {'NJ':^10s} {'MP':^10s}  Zgodność\n")
    all_fams = sorted(set().union(*[r[0].keys() for r in results.values()]))
    for fam in all_fams:
        cells = []
        statuses = []
        for method in ["ML", "NJ", "MP"]:
            if fam in results[method][0]:
                n, mono = results[method][0][fam]
                cells.append("✅" if mono else "❌")
                statuses.append(mono)
            else:
                cells.append("—")
        n = results["ML"][0].get(fam, results["NJ"][0].get(fam, (0,)))[0]
        if all(statuses):
            agree = "wszystkie zgodne"
        elif not any(statuses):
            agree = "wszystkie niezgodne"
        else:
            agree = "rozbieżne między metodami"
        f.write(f"{fam:20s} {n:>3d}  {cells[0]:^10s} {cells[1]:^10s} {cells[2]:^10s}  {agree}\n")

    # --- RZĘDY ---
    f.write("\n\nRZĘDY (order)\n")
    f.write("-" * 70 + "\n")
    f.write(f"{'Rząd':20s} {'N':>3s}  {'ML':^10s} {'NJ':^10s} {'MP':^10s}  Zgodność\n")
    all_orders = sorted(set().union(*[r[1].keys() for r in results.values()]))
    for order in all_orders:
        cells = []
        statuses = []
        for method in ["ML", "NJ", "MP"]:
            if order in results[method][1]:
                n, mono = results[method][1][order]
                cells.append("✅" if mono else "❌")
                statuses.append(mono)
            else:
                cells.append("—")
        n = results["ML"][1].get(order, results["NJ"][1].get(order, (0,)))[0]
        if all(statuses):
            agree = "wszystkie zgodne"
        elif not any(statuses):
            agree = "wszystkie niezgodne"
        else:
            agree = "rozbieżne między metodami"
        f.write(f"{order:20s} {n:>3d}  {cells[0]:^10s} {cells[1]:^10s} {cells[2]:^10s}  {agree}\n")

print(f"\n✅ Raport zapisany: {REPORT}")