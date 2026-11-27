#!/usr/bin/env python3
"""Download vertebrate alpha-globin (HBA1) proteins from NCBI Protein and pick TARGET distinct species.

Changes vs previous version:
  * select_diverse_with_fallback(): if the strict selection yields < TARGET, it relaxes
    constraints step by step (MAX_PER_ORDER -> 10 -> 20 -> unlimited, then DEDUPE off)
    instead of silently returning 72 species;
  * GENE_BAD now also rejects 'si:ch211...' aliases (beta-globin-like in zebrafish);
  * writes review.tsv with all accepted-but-flagged records (unknown gene symbol).
"""
import csv
import os
import random
import re
import sys
import time
from collections import defaultdict
from io import StringIO

from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# =========================================================
# CONFIGURATION
# =========================================================
Entrez.email = (sys.argv[1] if len(sys.argv) > 1 else os.environ.get("NCBI_EMAIL", "your_email@example.com"))
Entrez.tool = "alpha_hemoglobin_downloader"
if os.environ.get("NCBI_API_KEY"):
    Entrez.api_key = os.environ["NCBI_API_KEY"]
PAUSE = 0.12 if getattr(Entrez, "api_key", None) else 0.4

TARGET = 101
MIN_LENGTH, MAX_LENGTH = 135, 150
MIN_IDENTITY = 0.35
MAX_PER_ORDER = 5
DEDUPE_IDENTICAL = True
SEED = 1

FASTA_FILE = "hemoglobin_alpha_101.fasta"
CSV_FILE = "hemoglobin_alpha_101.csv"
REJECTED_FILE = "rejected.tsv"
REVIEW_FILE = "review.tsv"

HUMAN_HBA1 = ("MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVN"
              "FKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR")

BASE = '"hemoglobin subunit alpha"[Protein Name] AND Vertebrata[Organism]'
QUERIES = [BASE + " AND refseq[filter]", BASE]

TITLE_OK = re.compile(r"hemoglobin subunit alpha(-1)?")
AMINO = set("ACDEFGHIKLMNPQRSTVWY")

GENE_ALPHA1_OK = re.compile(r"^(hba1?|hba-a1?|hba-t1|hbaa1|hba1a|hba1b)$", re.IGNORECASE)
GENE_BAD = re.compile(
    r"(hba2|hba-t2|hba-t3|hba-d|hba-a2|hba-a3|hbaa2|hbaa3|"
    r"hbae\d*|hbba\d*|hbb|hbd|hbg|hbz|hbm|hbq|"
    r"^loc\d+$|si:ch211)",       # NEW: reject zebrafish beta-like alias
    re.IGNORECASE,
)


# =========================================================
# HELPERS
# =========================================================
def chunks(x, n):
    for i in range(0, len(x), n):
        yield x[i:i + n]


def retry(fn, tries=5):
    for a in range(tries):
        try:
            out = fn()
            time.sleep(PAUSE)
            return out
        except Exception as e:
            wait = 2 ** a
            print(f"  Entrez error: {e}; retrying in {wait}s")
            time.sleep(wait)
    raise RuntimeError("NCBI is not responding - try again later")


def is_refseq(acc):
    return acc[:3] in ("NP_", "XP_")


def protein_name(title):
    return title.rsplit(" [", 1)[0].strip().lower()


def title_ok(title):
    return bool(TITLE_OK.fullmatch(protein_name(title)))


def gene_is_alpha1(gene):
    if not gene or gene == "NA":
        return True, "no gene symbol (accepted, sequence already validated)"
    g = gene.strip()
    if GENE_BAD.search(g):
        return False, f"gene symbol '{g}' is paralog/non-alpha-1"
    if GENE_ALPHA1_OK.match(g):
        return True, ""
    return True, f"unknown gene symbol '{g}' (accepted, sequence validated)"


def identity(ref, seq):
    gap = -2
    prev = [(j * gap, 0) for j in range(len(seq) + 1)]
    for i in range(1, len(ref) + 1):
        cur = [(i * gap, 0)]
        for j in range(1, len(seq) + 1):
            same = ref[i - 1] == seq[j - 1]
            d = (prev[j - 1][0] + (2 if same else -1), prev[j - 1][1] + same)
            u = (prev[j][0] + gap, prev[j][1])
            l = (cur[j - 1][0] + gap, cur[j - 1][1])
            cur.append(max(d, u, l))
        prev = cur
    return prev[-1][1] / len(ref)


def check_sequence(seq):
    if not set(seq) <= AMINO:
        return False, "non-standard symbols", 0.0
    if not MIN_LENGTH <= len(seq) <= MAX_LENGTH:
        return False, "length", 0.0
    if seq[0] != "M":
        return False, "no M at start", 0.0
    if not re.search(r"KTY[FY]", seq):
        return False, "no globin motif KTYF/KTYY", 0.0
    ident = identity(HUMAN_HBA1, seq)
    if ident < MIN_IDENTITY:
        return False, f"identity to human HBA1 {ident:.2f} < {MIN_IDENTITY}", ident
    return True, "", ident


def _select_diverse_once(valid, target, max_per_order, dedupe, rng):
    """One pass of the diversity selection (one species per genus, round-robin by order)."""
    by_genus = defaultdict(list)
    for v in valid:
        by_genus[v["genus"]].append(v)
    per_genus = [rng.choice(sorted(g, key=lambda v: v["species"])) for _, g in sorted(by_genus.items())]
    groups = defaultdict(list)
    for v in per_genus:
        groups[(v["class"], v["order"])].append(v)
    for g in groups.values():
        rng.shuffle(g)
    keys = sorted(groups)
    rng.shuffle(keys)
    chosen, seen, taken = [], set(), defaultdict(int)
    progress = True
    while len(chosen) < target and progress:
        progress = False
        for k in keys:
            if len(chosen) >= target:
                break
            if taken[k] >= max_per_order:
                continue
            while groups[k]:
                v = groups[k].pop()
                if dedupe and v["seq"] in seen:
                    continue
                chosen.append(v)
                seen.add(v["seq"])
                taken[k] += 1
                progress = True
                break
    return chosen


def select_diverse_with_fallback(valid, target, rng):
    """Try strict -> relaxed settings until we reach TARGET or run out of species."""
    attempts = [
        (MAX_PER_ORDER, DEDUPE_IDENTICAL, "strict (MAX_PER_ORDER=%d, dedupe=%s)" % (MAX_PER_ORDER, DEDUPE_IDENTICAL)),
        (10, True,  "relaxed 1 (MAX_PER_ORDER=10, dedupe=True)"),
        (20, True,  "relaxed 2 (MAX_PER_ORDER=20, dedupe=True)"),
        (10 ** 6, True, "relaxed 3 (no order cap, dedupe=True)"),
        (10 ** 6, False, "relaxed 4 (no order cap, dedupe=False)"),
    ]
    best = []
    for cap, dedupe, label in attempts:
        # use a fresh RNG seeded the same way for reproducibility across attempts
        r = random.Random(SEED)
        chosen = _select_diverse_once(valid, target, cap, dedupe, r)
        print(f"  selection attempt {label}: {len(chosen)} species")
        if len(chosen) > len(best):
            best = chosen
        if len(chosen) >= target:
            print(f"  -> using attempt: {label}")
            return chosen
    print(f"  -> best attempt yields {len(best)} species (target {target})")
    return best


# =========================================================
# NCBI
# =========================================================
def search_ids():
    ids, seen = [], set()
    for q in QUERIES:
        res = retry(lambda: Entrez.read(Entrez.esearch(db="protein", term=q, retmax=10000)))
        new = [i for i in res["IdList"] if i not in seen]
        seen.update(new)
        ids += new
        print(f"query: {q}\n  -> {len(res['IdList'])} records ({len(new)} new)")
    return ids


def fetch_summaries(ids):
    out = []
    for b in chunks(ids, 200):
        for s in retry(lambda: Entrez.read(Entrez.esummary(db="protein", id=",".join(b)))):
            out.append({"acc": str(s.get("AccessionVersion") or s["Caption"]), "taxid": str(s["TaxId"]),
                        "title": str(s["Title"]), "slen": int(s.get("Length", s.get("Slen", 0)))})
    return out


def fetch_taxonomy(taxids):
    tax, raw = {}, 0
    first = None
    for b in chunks(sorted(taxids), 200):
        def get():
            with Entrez.efetch(db="taxonomy", id=",".join(b), retmode="xml") as h:
                return Entrez.read(h)
        for r in retry(get):
            raw += 1
            first = first or r
            names = {str(x["ScientificName"]) for x in r["LineageEx"]}
            lin = {str(x["Rank"]): str(x["ScientificName"]) for x in r["LineageEx"]}
            if str(r["Rank"]) == "species":
                lin["species"] = str(r["ScientificName"])
            if "Chordata" not in names or "species" not in lin or "genus" not in lin:
                continue
            tax[str(r["TaxId"])] = {k: lin.get(k, "NA") for k in ("class", "order", "family", "genus", "species")}
    print(f"taxonomy: fetched {raw} records, accepted {len(tax)}")
    if raw and not tax:
        print("WARNING: no record passed the filter. First record:",
              {k: first[k] for k in first.keys() if k != "LineageEx"},
              [(str(x["Rank"]), str(x["ScientificName"])) for x in first["LineageEx"]][:12])
    return tax


def fetch_genbank(accs):
    info = {}
    for b in chunks(accs, 100):
        def get():
            with Entrez.efetch(db="protein", id=",".join(b), rettype="gb", retmode="text") as h:
                return list(SeqIO.parse(StringIO(h.read()), "genbank"))
        for rec in retry(get):
            taxid, gene = None, "NA"
            for f in rec.features:
                if f.type == "source":
                    for x in f.qualifiers.get("db_xref", []):
                        if x.startswith("taxon:"):
                            taxid = x.split(":", 1)[1]
                if gene == "NA" and "gene" in f.qualifiers:
                    gene = f.qualifiers["gene"][0]
            info[rec.id] = {"seq": str(rec.seq).upper(), "taxid": taxid, "gene": gene}
    return info


# =========================================================
# MAIN
# =========================================================
def main():
    rng = random.Random(SEED)
    rejected = []
    flagged = []

    ids = search_ids()
    summaries = fetch_summaries(ids)
    print(f"summaries: {len(summaries)}")

    cands = []
    for s in summaries:
        if not title_ok(s["title"]):
            rejected.append((s["acc"], s["title"], "protein name")); continue
        if s["slen"] and not MIN_LENGTH <= s["slen"] <= MAX_LENGTH:
            rejected.append((s["acc"], s["title"], "length")); continue
        cands.append(s)
    print(f"after name and length filter: {len(cands)}")

    info = fetch_genbank([c["acc"] for c in cands])
    with_info = []
    for c in cands:
        i = info.get(c["acc"])
        if not i or not i["taxid"]:
            rejected.append((c["acc"], c["title"], "no GenBank record / taxid")); continue
        c.update(taxid=i["taxid"], seq=i["seq"], gene=i["gene"])
        with_info.append(c)
    print(f"GenBank records with taxid: {len(with_info)} / {len(cands)}")

    filtered = []
    for c in with_info:
        ok, reason = gene_is_alpha1(c["gene"])
        if not ok:
            rejected.append((c["acc"], c["title"], reason)); continue
        if reason:
            flagged.append((c["acc"], c["title"], reason))
        filtered.append(c)
    print(f"after strict gene filter: {len(filtered)} (rejected {len(with_info) - len(filtered)})")
    with_info = filtered

    tax = fetch_taxonomy({c["taxid"] for c in with_info})
    best = {}
    for c in with_info:
        t = tax.get(c["taxid"])
        if not t:
            rejected.append((c["acc"], c["title"], "no species/genus or not Chordata")); continue
        c.update(t)
        cur = best.get(t["species"])
        if cur is None or (not is_refseq(cur["acc"]), cur["acc"]) > (not is_refseq(c["acc"]), c["acc"]):
            best[t["species"]] = c
    print(f"unique species (candidates): {len(best)}")

    valid = []
    for c in best.values():
        ok, why, ident = check_sequence(c["seq"])
        if not ok:
            rejected.append((c["acc"], c["title"], why)); continue
        c["ident"] = ident
        valid.append(c)
    print(f"species with validated sequence: {len(valid)}")

    chosen = select_diverse_with_fallback(valid, TARGET, rng)

    with open(FASTA_FILE, "w") as f:
        SeqIO.write([SeqRecord(Seq(v["seq"]), id=re.sub(r"[^A-Za-z0-9_]", "_", v["species"].replace(" ", "_")),
                               description="") for v in chosen], f, "fasta")
    with open(CSV_FILE, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["Species", "Accession", "Description", "Length", "TaxId", "Class", "Order", "Family",
                    "Genus", "Gene", "Identity_to_human_HBA1"])
        for v in chosen:
            w.writerow([v["species"], v["acc"], f'{v["acc"]} {v["title"]}', len(v["seq"]), v["taxid"],
                        v["class"], v["order"], v["family"], v["genus"], v["gene"], f'{v["ident"]:.3f}'])
    with open(REJECTED_FILE, "w", encoding="utf-8") as f:
        f.write("accession\ttitle\treason\n")
        for r in rejected:
            f.write("\t".join(r) + "\n")
    with open(REVIEW_FILE, "w", encoding="utf-8") as f:
        f.write("accession\ttitle\tnote\n")
        for r in flagged:
            f.write("\t".join(r) + "\n")

    print("\n" + "=" * 50)
    print(f"Selected {len(chosen)} species (target: {TARGET}); FASTA: {FASTA_FILE}; CSV: {CSV_FILE}")
    by_class = defaultdict(int)
    for v in chosen:
        by_class[v["class"]] += 1
    print("Class breakdown:", dict(by_class), "| orders:", len({v["order"] for v in chosen}))
    if flagged:
        print(f"NOTE: {len(flagged)} accepted records with unknown gene symbol -> see {REVIEW_FILE}")
    if len(chosen) < TARGET:
        print(f"WARNING: only {len(chosen)} species after all fallbacks "
              f"(see {REJECTED_FILE}). You may need to lower MIN_IDENTITY or add UniProt.")


if __name__ == "__main__":
    main()