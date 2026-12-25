import urllib.request, urllib.parse, json, time, os, sys, hashlib, datetime
B = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)

def get(url, tries=6):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:
            if i == tries - 1: raise
            time.sleep(3 * (i + 1))
    return ""

def esearch(term, retmax=10000):
    u = B + "esearch.fcgi?db=protein&retmode=json&retmax=%d&term=%s" % (retmax, urllib.parse.quote(term))
    d = json.loads(get(u))["esearchresult"]
    return d["idlist"], int(d["count"])

def efetch(ids, rettype, batch=200):
    chunks = []
    for i in range(0, len(ids), batch):
        sub = ids[i:i+batch]
        u = B + "efetch.fcgi?db=protein&rettype=%s&retmode=text&id=%s" % (rettype, ",".join(sub))
        chunks.append(get(u))
        time.sleep(0.8)
        sys.stderr.write("  %s %d/%d\n" % (rettype, min(i+batch, len(ids)), len(ids))); sys.stderr.flush()
    return "".join(chunks)

PROV = {"retrieved_utc": datetime.datetime.now(datetime.UTC).isoformat(), "queries": {}}
SETS = {
  "H": '"Measles morbillivirus"[Organism] AND (hemagglutinin[Title] OR haemagglutinin[Title]) AND 617[SLEN]',
  "F": '"Measles morbillivirus"[Organism] AND fusion[Title] AND 550[SLEN]',
}
for name, term in SETS.items():
    ids, n = esearch(term)
    sys.stderr.write("%s: %d uids (count=%d)\n" % (name, len(ids), n))
    fa = efetch(ids, "fasta")
    gp = efetch(ids, "gp")
    open(os.path.join(OUT, name + ".fasta"), "w").write(fa)
    open(os.path.join(OUT, name + ".gp"), "w").write(gp)
    PROV["queries"][name] = {"term": term, "count_reported": n, "uids_retrieved": len(ids),
        "fasta_sha256": hashlib.sha256(fa.encode()).hexdigest(),
        "gp_sha256": hashlib.sha256(gp.encode()).hexdigest()}
    time.sleep(1)
json.dump(PROV, open(os.path.join(OUT, "provenance.json"), "w"), indent=2)
print(json.dumps(PROV["queries"], indent=2))
