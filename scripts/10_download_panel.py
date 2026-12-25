import urllib.request, urllib.parse, json, time, os, sys, hashlib, datetime, random
B="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
OUT=sys.argv[1]; os.makedirs(OUT, exist_ok=True)
CAP=20000; random.seed(42)
PANEL={
 "InfluenzaA_H3_HA":('"Influenza A virus"[Organism] AND hemagglutinin[Title] AND H3N2[All Fields] AND 566[SLEN]',566),
 "RSV_F":           ('"Human orthopneumovirus"[Organism] AND fusion[Title] AND 574[SLEN]',574),
 "DENV2_E":         ('"Dengue virus 2"[Organism] AND (envelope[Title] OR polyprotein[Title]) AND 495[SLEN]',495),
 "Mumps_HN":        ('"Mumps orthorubulavirus"[Organism] AND (hemagglutinin[Title] OR HN[Title]) AND 582[SLEN]',582),
 "Rubella_E1":      ('"Rubella virus"[Organism] AND E1[Title] AND 481[SLEN]',481),
}
def get(u,data=None,tries=6):
    for i in range(tries):
        try:
            req=urllib.request.Request(u, data=data.encode() if data else None)
            with urllib.request.urlopen(req,timeout=240) as r: return r.read().decode("utf-8","replace")
        except Exception:
            if i==tries-1: raise
            time.sleep(4*(i+1))
PROV={"retrieved_utc":datetime.datetime.now(datetime.UTC).isoformat(),"cap":CAP,"seed":42,"targets":{}}
for name,(term,L) in PANEL.items():
    u=B+"esearch.fcgi?db=protein&retmode=json&retmax=100000&term="+urllib.parse.quote(term)
    d=json.loads(get(u))["esearchresult"]; ids=d["idlist"]; total=int(d["count"])
    capped=False
    if len(ids)>CAP:
        ids=sorted(random.sample(ids,CAP)); capped=True
    sys.stderr.write("%s: total=%d retrieving=%d\n"%(name,total,len(ids))); sys.stderr.flush()
    chunks=[]
    for i in range(0,len(ids),500):
        sub=ids[i:i+500]
        chunks.append(get(B+"efetch.fcgi",
            data="db=protein&rettype=fasta&retmode=text&id="+",".join(sub)))
        time.sleep(0.9)
        if (i//500)%10==0: sys.stderr.write("   %d/%d\n"%(min(i+500,len(ids)),len(ids))); sys.stderr.flush()
    fa="".join(chunks)
    open(os.path.join(OUT,name+".fasta"),"w").write(fa)
    PROV["targets"][name]={"term":term,"expected_length":L,"total_in_ncbi":total,
        "retrieved":len(ids),"capped_at":CAP if capped else None,
        "fasta_sha256":hashlib.sha256(fa.encode()).hexdigest()}
    time.sleep(1)
json.dump(PROV,open(os.path.join(OUT,"provenance_panel.json"),"w"),indent=2)
for k,v in PROV["targets"].items():
    print("%-18s total=%7d retrieved=%6d capped=%s"%(k,v["total_in_ncbi"],v["retrieved"],bool(v["capped_at"])))
