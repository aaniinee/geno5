import os, csv
from Bio import Phylo

CSV_FILE = "hemoglobin_alpha_101.csv"
ML_TREE = "../make_trees/tree_ML/tree.treefile"
MP_TREE = ""
NJ_TREE = "../make_trees/tree_NJ.nwk"


TREES = {"ML": ML_TREE, "NJ": NJ_TREE, "MP": MP_TREE}
print("=== 1. Czy pliki istnieją? ===")
for f in [CSV_FILE] + list(TREES.values()):
    print(f"  {f}: {'✅' if os.path.exists(f) else '❌ BRAK'}")

print("\n=== 2. Liście w drzewach ===")
tree_leaves = {}
for name, path in TREES.items():
    if not os.path.exists(path):
        print(f"  {name}: ❌ brak pliku")
        continue
    try:
        tree = Phylo.read(path, "newick")
        leaves = [t.name for t in tree.get_terminals()]
        tree_leaves[name] = set(leaves)
        print(f"  {name}: {len(leaves)} liści, pierwsze 3: {leaves[:3]}")
    except Exception as e:
        print(f"  {name}: ❌ błąd odczytu: {e}")

print("\n=== 3. CSV ===")
csv_species = set()
if os.path.exists(CSV_FILE):
    with open(CSV_FILE, encoding="utf-8-sig") as f:   # utf-8-sig = obsługa BOM
        reader = csv.DictReader(f)
        rows = list(reader)
        print(f"  Kolumny: {reader.fieldnames}")
        print(f"  Wiersze: {len(rows)}")
        if rows:
            print(f"  Pierwszy Species: {rows[0].get('Species','BRAK')!r}")
            print(f"  Pierwszy Family:  {rows[0].get('Family','BRAK')!r}")
            print(f"  Pierwszy Order:   {rows[0].get('Order','BRAK')!r}")
        for row in rows:
            sp = row.get("Species", "").replace(" ", "_")
            csv_species.add(sp)
    print(f"  Gatunków w CSV: {len(csv_species)}, pierwsze 3: {sorted(csv_species)[:3]}")
else:
    print("  ❌ brak pliku CSV")

print("\n=== 4. Przecięcie CSV ↔ drzewa ===")
for name, leaves in tree_leaves.items():
    common = csv_species & leaves
    print(f"  {name}: {len(common)} / {len(csv_species)} wspólnych nazw")
    if len(common) < 10:
        print(f"    Przykład liści z drzewa:   {sorted(leaves)[:3]}")
        print(f"    Przykład gatunków z CSV:   {sorted(csv_species)[:3]}")