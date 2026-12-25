"""Curate measles H and F records from GenPept.

v2, 2026-11-18. Rewritten after an adversarial audit of v1 found that the
genotype parser ignored the /isolate qualifier and the 'genotype: X' note form,
giving a recall of 0.686 (H) and 0.564 (F) against genotype labels present in
the records. v2 parses continuation lines, reads /isolate, /strain, /note and
DEFINITION, and accepts both the bracket and the explicit-note forms.
"""
import re, sys, os, json, hashlib, collections, csv, gzip

DATA, RES = sys.argv[1], sys.argv[2]
os.makedirs(RES, exist_ok=True)

VALID_GT = {"A","B1","B2","B3","C1","C2","D1","D2","D3","D4","D5","D6","D7","D8",
            "D9","D10","D11","E","F","G1","G2","G3","H1","H2"}
GT_BRACKET = re.compile(r"\[\s*(?:[Mm]easles virus genotype\s*)?([A-H]\d{0,2})\s*\]")
GT_NOTE    = re.compile(r"genotype[:\s]+([A-H]\d{0,2})\b", re.IGNORECASE)
QUAL       = re.compile(r'/(\w+)="([^"]*)"', re.DOTALL)

def _open(path):
    return open(path, "rt") if os.path.exists(path) else gzip.open(path + ".gz", "rt")

def parse_fasta(path):
    seqs, acc, buf = {}, None, []
    for line in _open(path):
        if line.startswith(">"):
            if acc: seqs[acc] = "".join(buf)
            acc = line[1:].split()[0]; buf = []
        else: buf.append(line.strip())
    if acc: seqs[acc] = "".join(buf)
    return seqs

def parse_gp(path):
    """Parse GenPept records. Continuation lines are joined before qualifiers
    are read, so multi-line values are captured whole."""
    text = _open(path).read()
    recs = {}
    for block in text.split("\n//\n"):
        if "LOCUS" not in block: continue
        m = re.search(r"VERSION\s+(\S+)", block)
        if not m: continue
        acc = m.group(1)
        joined = re.sub(r"\n\s{10,}", " ", block)          # join continuations
        d = re.search(r"DEFINITION\s+(.*?)(?:\nACCESSION|\n[A-Z]{3,})", joined, re.DOTALL)
        definition = re.sub(r"\s+", " ", d.group(1)).strip() if d else ""
        q = collections.defaultdict(list)
        for k, v in QUAL.findall(joined):
            q[k].append(re.sub(r"\s+", " ", v).strip())
        first = lambda k: (q[k][0] if q.get(k) else "")
        recs[acc] = {"accession": acc, "definition": definition,
                     "strain": first("strain"), "isolate": first("isolate"),
                     "country": first("country") or first("geo_loc_name"),
                     "collection_date": first("collection_date"),
                     "notes": " | ".join(q.get("note", []))}
    return recs

def genotype_of(meta):
    blob = " ".join([meta.get("isolate",""), meta.get("strain",""),
                     meta.get("definition",""), meta.get("notes","")])
    for rx in (GT_BRACKET, GT_NOTE):
        for cand in rx.findall(blob):
            g = cand.upper()
            if g in VALID_GT: return g
    return "unassigned"

summary = {}
for prot in ("H", "F"):
    L = {"H": 617, "F": 550}[prot]
    seqs = parse_fasta(os.path.join(DATA, prot + ".fasta"))
    meta = parse_gp(os.path.join(DATA, prot + ".gp"))
    rows, drop_len, drop_amb = [], 0, 0
    for acc, s in seqs.items():
        if len(s) != L: drop_len += 1; continue
        if re.search(r"[^ACDEFGHIKLMNPQRSTVWY]", s): drop_amb += 1; continue
        m = meta.get(acc, {})
        yr = re.search(r"\b(19\d{2}|20[0-2]\d)\b", m.get("collection_date", "") or "")
        rows.append({"accession": acc, "genotype": genotype_of(m),
                     "country": m.get("country",""), "year": yr.group(1) if yr else "",
                     "strain": m.get("strain","") or m.get("isolate",""), "seq": s})
    uniq = {}
    for r in rows: uniq.setdefault(r["seq"], []).append(r["accession"])
    with open(os.path.join(RES, "curated_%s.csv" % prot), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["accession","genotype","country","year","strain","seq_sha256"])
        for r in rows:
            w.writerow([r["accession"], r["genotype"], r["country"], r["year"], r["strain"],
                        hashlib.sha256(r["seq"].encode()).hexdigest()[:16]])
    with open(os.path.join(RES, "seqs_%s.txt" % prot), "w") as fh:
        for r in rows: fh.write("%s\t%s\t%s\n" % (r["accession"], r["genotype"], r["seq"]))
    gtc = collections.Counter(r["genotype"] for r in rows)
    yrs = sorted(int(r["year"]) for r in rows if r["year"])
    summary[prot] = {"length": L, "retrieved": len(seqs), "dropped_wrong_length": drop_len,
        "dropped_ambiguous_residues": drop_amb, "analysed": len(rows),
        "unique_sequences": len(uniq),
        "genotypes_assigned": int(sum(v for k, v in gtc.items() if k != "unassigned")),
        "genotype_counts": dict(gtc.most_common()),
        "n_countries": len(set(r["country"] for r in rows if r["country"])),
        "year_range": [yrs[0], yrs[-1]] if yrs else None, "n_with_year": len(yrs)}
json.dump(summary, open(os.path.join(RES, "01_curation_summary.json"), "w"), indent=2)
for p in ("H","F"):
    s=summary[p]
    print("%s: analysed %d, unique %d, genotype assigned %d (%.1f%%), countries %d, years %s"
          % (p, s["analysed"], s["unique_sequences"], s["genotypes_assigned"],
             100*s["genotypes_assigned"]/s["analysed"], s["n_countries"], s["year_range"]))
    print("   top genotypes:", dict(list(s["genotype_counts"].items())[:8]))
