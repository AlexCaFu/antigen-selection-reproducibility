"""Retrieve IEDB linear epitope records, keeping the assay outcome.

Why this script exists. The deposited retrieval, 42_iedb_retrieve_peptides.py,
selected parent_source_antigen_names but wrote only {structure_id: sequence} to
its cache, and applied no constraint on qualitative_measures. A record tested
and found negative therefore entered the coverage mask on the same footing as
one with a positive assay, and the source protein annotation was discarded.
This script keeps both, so the recovery analysis can be run with and without a
positive-assay restriction and, if wanted, restricted to the target protein.

It also deposits what the analysis needs to be rerun. The peptide sequences are
IEDB's; the structure identifiers and the derived coverage masks are ours, and
those are what the deposit carries.
"""
import json, os, sys, time, urllib.request, urllib.parse

BASE  = "https://query-api.iedb.org/epitope_search"
FIELD = "parent_source_antigen_source_org_name"
SEL   = "structure_id,linear_sequence,qualitative_measures,parent_source_antigen_names"
PAGE  = 500
OUT   = sys.argv[1] if len(sys.argv) > 1 else "cache_pep_assay"
os.makedirs(OUT, exist_ok=True)

ORG = {
 "InfluenzaA":"Influenza A virus",
 "InfluenzaB":"Influenza B virus (Influenza virus type B)",
 "SARSCoV2":"SARS-CoV2",
 "HBV":"Orthohepadnavirus hominoidei",
 "HPV":"Alphapapillomavirus 9",
 "Rabies":"Lyssavirus rabies (Rabies lyssavirus)",
 "EnterovirusC":"Enterovirus coxsackiepol",
 "EnterovirusA":"Enterovirus alphacoxsackie",
 "Rotavirus":"Rotavirus alphagastroenteritidis",
 "VZV":"Human herpesvirus 3 (Varicella-zoster virus)",
 "CMV":"Human herpesvirus 5 (Human cytomegalovirus)",
 "JEV":"Japanese encephalitis virus (Japanese encephalitis (JE) virus)",
 "DENV":"Dengue virus",
 "Mumps":"Mumps orthorubulavirus (Mumps virus)",
 "Ebola":"Orthoebolavirus zairense (Ebola)",
 "CHIKV":"Alphavirus chikungunya",
 "WNV":"West Nile virus",
 "RSV":"Human respiratory syncytial virus",
 "Rubella":"Rubella virus",
 "Measles":"Measles morbillivirus (Measles virus)"}

POSITIVE = {"Positive","Positive-High","Positive-Intermediate","Positive-Low"}

def fetch(org, offset, tries=4):
    u = (BASE + "?select=%s&offset=%d&limit=%d&order=structure_id"
         "&linear_sequence=not.is.null&%s=ilike.*%s*") % (
        urllib.parse.quote(SEL), offset, PAGE, FIELD, urllib.parse.quote(org))
    for i in range(tries):
        try:
            rq = urllib.request.Request(u, headers={"Accept":"application/json"})
            with urllib.request.urlopen(rq, timeout=240) as r:
                return json.loads(r.read().decode())
        except Exception:
            if i == tries-1: raise
            time.sleep(6*(i+1))

manifest = {}
for tag, org in ORG.items():
    path = os.path.join(OUT, "%s.json" % tag)
    if os.path.exists(path):
        recs = json.load(open(path))["records"]
    else:
        recs, off = [], 0
        while True:
            batch = fetch(org, off)
            if not batch: break
            recs.extend(batch); off += PAGE
            if len(batch) < PAGE: break
        json.dump({"organism": org, "retrieved": time.strftime("%Y-%m-%d"),
                   "records": recs}, open(path, "w"))
    npos = sum(1 for r in recs
               if any(m in POSITIVE for m in (r.get("qualitative_measures") or [])))
    manifest[tag] = {"organism": org, "n_records": len(recs), "n_with_positive_assay": npos,
                     "pct_without_positive": round(100.0*(len(recs)-npos)/len(recs), 1) if recs else None}
    print("%-14s %7d records  %7d with a positive assay  %5.1f%% without"
          % (tag, len(recs), npos, manifest[tag]["pct_without_positive"] or 0.0), flush=True)

json.dump(manifest, open("results/iedb_assay_manifest.json","w"), indent=2)
print("\nwritten results/iedb_assay_manifest.json")
