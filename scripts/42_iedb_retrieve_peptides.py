"""Retrieve IEDB linear epitope peptides for the panel organisms.

Design. The withdrawn analysis mapped epitopes by curated coordinates against
a reference accession that was never verified, which produced wrong-protein
references, partial frames and denominators taken from a hand-typed table.
This version retrieves the epitope's own peptide sequence and nothing else
positional, so that mapping is done later by exact substring match into each
antigen's own reference. That removes accession identity, coordinate
conventions, one-based against zero-based, and partial records in one step.

Over-retrieval is harmless by construction. A peptide curated from one dengue
serotype only counts for another if that exact sequence is present in the
second serotype's reference, which is a true statement about the sequence. The
same holds for influenza subtypes and papillomavirus types, so the organism
query does not have to resolve below the level IEDB itself uses.

Organism strings were discovered empirically on the date recorded in
results/iedb_organism_names.json and are not taken from memory.
"""
import urllib.request, urllib.parse, json, time, os, sys
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
BASE="https://query-api.iedb.org/epitope_search"
FIELD="parent_source_antigen_source_org_name"
SEL="structure_id,linear_sequence,parent_source_antigen_names"
PAGE=500
CACHE="cache_pep_manifest"; os.makedirs(CACHE,exist_ok=True)
BUDGET=float(sys.argv[1]) if len(sys.argv)>1 else 3000.0
t0=time.time()

ORG={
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

def fetch(org, offset, tries=4):
    u=(BASE+"?select=%s&offset=%d&limit=%d&order=structure_id"
       "&linear_sequence=not.is.null&%s=ilike.*%s*")%(
        urllib.parse.quote(SEL),offset,PAGE,FIELD,urllib.parse.quote(org))
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(u,headers={"Accept":"application/json"}),
                                        timeout=240) as r:
                return json.loads(r.read().decode())
        except Exception as e:
            if i==tries-1: raise
            time.sleep(6*(i+1))

for tag,org in ORG.items():
    path=os.path.join(CACHE,"%s.json"%tag)
    state=json.load(open(path)) if os.path.exists(path) else {"organism":org,"offset":0,
        "complete":False,"records":{},"retrieved":time.strftime("%Y-%m-%d")}
    if state["complete"]:
        print("%-14s cached, %d distinct peptide records"%(tag,len(state["records"]))); continue
    while not state["complete"]:
        if time.time()-t0>BUDGET:
            print("budget reached in %s at offset %d; rerun to continue"%(tag,state["offset"]))
            json.dump(state,open(path,"w")); sys.exit(0)
        d=fetch(org,state["offset"])
        for x in d:
            sid=str(x.get("structure_id"))
            seq=(x.get("linear_sequence") or "").strip().upper()
            if sid and seq and sid not in state["records"]:
                state["records"][sid]=seq
        state["offset"]+=len(d)
        if len(d)<PAGE: state["complete"]=True
        json.dump(state,open(path,"w"))
        print("  %-14s offset %7d  distinct %7d"%(tag,state["offset"],len(state["records"])))
        sys.stdout.flush()
    print("%-14s COMPLETE  %d distinct peptide records"%(tag,len(state["records"])))
print("\nall organisms retrieved")
