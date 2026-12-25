import urllib.request, urllib.parse, json, time, os, sys, hashlib, datetime, random, gzip
B="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"; OUT=sys.argv[1]; os.makedirs(OUT,exist_ok=True)
CAP=6000; SEED=42
def get(u,data=None,tries=6):
    for i in range(tries):
        try:
            req=urllib.request.Request(u,data=data.encode() if data else None)
            with urllib.request.urlopen(req,timeout=240) as r: return r.read().decode("utf-8","replace")
        except Exception:
            if i==tries-1: raise
            time.sleep(4*(i+1))
def esearch(term,retmax=60000):
    u=B+"esearch.fcgi?db=protein&retmode=json&retmax=%d&term=%s"%(retmax,urllib.parse.quote(term))
    d=json.loads(get(u))["esearchresult"]; return d.get("idlist",[]),int(d["count"])
SETS={
 "RSV_F":   ('"Human orthopneumovirus"[Organism] AND fusion glycoprotein[Title] AND 574[SLEN]',574),
 "MUMPS_HN":('"Mumps orthorubulavirus"[Organism] AND hemagglutinin-neuraminidase[Title] AND 582[SLEN]',582),
 "MUMPS_F": ('"Mumps orthorubulavirus"[Organism] AND fusion protein[Title] AND 538[SLEN]',538),
 "DENV_E":  ('"Dengue virus"[Organism] AND envelope protein[Title] AND 495[SLEN]',495),
 "RUBV_E1": ('"Rubella virus"[Organism] AND E1[Title] AND 481[SLEN]',481),
}
PROV={"retrieved_utc":datetime.datetime.now(datetime.UTC).isoformat(),"cap":CAP,"seed":SEED,"sets":{}}
for name,(term,L) in SETS.items():
    ids,n=esearch(term); time.sleep(0.6)
    sel=ids
    if len(ids)>CAP:
        rnd=random.Random(SEED); sel=sorted(rnd.sample(ids,CAP))
    chunks=[]
    for i in range(0,len(sel),200):
        chunks.append(get(B+"efetch.fcgi",data="db=protein&rettype=fasta&retmode=text&id="+",".join(sel[i:i+200])))
        time.sleep(0.8)
    fa="".join(chunks)
    with gzip.open(os.path.join(OUT,name+".fasta.gz"),"wt") as fh: fh.write(fa)
    PROV["sets"][name]={"term":term,"expected_length":L,"count_reported":n,
        "uids_selected":len(sel),"subsampled":len(ids)>CAP,
        "fasta_sha256":hashlib.sha256(fa.encode()).hexdigest()}
    sys.stderr.write("%s: reported %d, downloaded %d\n"%(name,n,len(sel))); sys.stderr.flush()
json.dump(PROV,open(os.path.join(OUT,"provenance_multi.json"),"w"),indent=2)
print(json.dumps({k:{"count":v["count_reported"],"downloaded":v["uids_selected"],"subsampled":v["subsampled"]} for k,v in PROV["sets"].items()},indent=2))
