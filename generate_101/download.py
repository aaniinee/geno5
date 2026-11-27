import csv
import os
import random
import re
import time
from collections import defaultdict
from io import StringIO

from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# config
Entrez.email = "ulencja7777@gmail.com"
Entrez.tool = "alpha_hemoglobin_downloader"
PAUSE = 0.4

TARGET = 101
MIN_LENGTH, MAX_LENGTH = 135, 150
SEED = 1

# file names
FASTA_FILE = "_hemoglobin_alpha_101.fasta"
CSV_FILE = "_hemoglobin_alpha_101.csv"
REJECTED_FILE = "_rejected.tsv"
REVIEW_FILE = "_review.tsv"

BASE = '"hemoglobin subunit alpha"[Protein Name] AND Vertebrata[Organism]'
QUERIES = [BASE + " AND refseq[filter]", BASE]


# regex
TITLE_OK = re.compile(r"hemoglobin subunit alpha(-1)?")
AMINO = set("ACDEFGHIKLMNPQRSTVWY")

GENE_ALPHA1_OK = re.compile(r"^(hba1?|hba-a1?|hba-t1|hbaa1|hba1a|hba1b)$", re.IGNORECASE)
GENE_BAD = re.compile(
    r"(hba2|hba-t2|hba-t3|hba-d|hba-a2|hba-a3|hbaa2|hbaa3|"
    r"hbae\d*|hbba\d*|hbb|hbd|hbg|hbz|hbm|hbq|"
    r"^loc\d+$|si:ch211)",    
    re.IGNORECASE,
)


# helper functions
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


def protein_name(title):
    return title.rsplit(" [", 1)[0].strip().lower()


def title_ok(title):
    return bool(TITLE_OK.fullmatch(protein_name(title)))


def gene_is_alpha1(gene):
    if not gene or gene == "NA":
        return True, "no gene symbol"
    g = gene.strip()
    if GENE_BAD.search(g):
        return False, f"gene symbol '{g}' is paralog/non-alpha-1"
    if GENE_ALPHA1_OK.match(g):
        return True, ""
    return True, f"unknown gene symbol '{g}'"


# first filter
def check_sequence(seq):
    if not set(seq) <= AMINO:
        return False, "non-standard symbols"
    if not MIN_LENGTH <= len(seq) <= MAX_LENGTH:
        return False, "length"
    return True, ""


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
    valid = []
    for c in with_info:
        t = tax.get(c["taxid"])
        if not t:
            rejected.append((c["acc"], c["title"], "no species/genus or not Chordata")); continue
        c.update(t)
        ok, why = check_sequence(c["seq"])
        if not ok:
            rejected.append((c["acc"], c["title"], why)); continue
        valid.append(c)
    print(f"records with validated sequence: {len(valid)}")

    by_species = defaultdict(list)
    for c in valid:
        by_species[c["species"]].append(c)
    selected_species = rng.sample(sorted(by_species), k=min(TARGET, len(by_species)))
    chosen = [rng.choice(by_species[species]) for species in selected_species]

    with open(FASTA_FILE, "w") as f:
        SeqIO.write([SeqRecord(Seq(v["seq"]), id=v["acc"], description=v["species"])
                     for v in chosen], f, "fasta")
    with open(CSV_FILE, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["Species", "Accession", "Description", "Length", "TaxId", "Class", "Order", "Family",
                    "Genus", "Gene"])
        for v in chosen:
            w.writerow([v["species"], v["acc"], f'{v["acc"]} {v["title"]}', len(v["seq"]), v["taxid"],
                        v["class"], v["order"], v["family"], v["genus"], v["gene"]])
    with open(REJECTED_FILE, "w", encoding="utf-8") as f:
        f.write("accession\ttitle\treason\n")
        for r in rejected:
            f.write("\t".join(r) + "\n")
    with open(REVIEW_FILE, "w", encoding="utf-8") as f:
        f.write("accession\ttitle\tnote\n")
        for r in flagged:
            f.write("\t".join(r) + "\n")

    print("\n" + "=" * 50)
    print(f"Selected {len(chosen)} species from {len(by_species)} with valid records "
          f"(target: {TARGET}); FASTA: {FASTA_FILE}; CSV: {CSV_FILE}")
    by_class = defaultdict(int)
    for v in chosen:
        by_class[v["class"]] += 1
    print("Class breakdown:", dict(by_class), "| orders:", len({v["order"] for v in chosen}))
    if flagged:
        print(f"NOTE: {len(flagged)} accepted records with unknown gene symbol -> see {REVIEW_FILE}")
    if len(chosen) < TARGET:
        print(f"WARNING: only {len(chosen)} species passed all filters (see {REJECTED_FILE}).")


if __name__ == "__main__":
    main()