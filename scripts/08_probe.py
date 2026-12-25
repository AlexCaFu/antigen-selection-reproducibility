import urllib.request, urllib.parse, json, time, sys, collections
B="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(u,data=None,tries=5):
    for i in range(tries):
        try:
            req=urllib.request.Request(u, data=data.encode() if data else None)
            with urllib.request.urlopen(req,timeout=180) as r: return r.read().decode("utf-8","replace")
        except Exception:
            if i==tries-1: raise
            time.sleep(3*(i+1))
def esearch(term,retmax=0):
    u=B+"esearch.fcgi?db=protein&retmode=json&retmax=%d&term=%s"%(retmax,urllib.parse.quote(term))
    d=json.loads(get(u))["esearchresult"]; return d.get("idlist",[]), int(d["count"])
CAND={
 "RSV_F":'"Human orthopneumovirus"[Organism] AND fusion glycoprotein[Title]',
 "RSV_F2":'"Human respiratory syncytial virus"[Organism] AND fusion glycoprotein[Title]',
 "RUBV_E1":'"Rubella virus"[Organism] AND E1[Title]',
 "MUMPS_HN":'"Mumps orthorubulavirus"[Organism] AND hemagglutinin-neuraminidase[Title]',
 "DENV_E":'"Dengue virus"[Organism] AND envelope protein[Title]',
 "HBV_S":'"Hepatitis B virus"[Organism] AND surface antigen[Title]',
 "MUMPS_F":'"Mumps orthorubulavirus"[Organism] AND fusion protein[Title]',
}
for k,t in CAND.items():
    ids,n=esearch(t,retmax=3000); time.sleep(0.5)
    if n==0: print("%-10s count=0"%k); continue
    fa=get(B+"efetch.fcgi", data="db=protein&rettype=fasta&retmode=text&id="+",".join(ids[:1500])); time.sleep(0.6)
    L=[]; cur=0
    for line in fa.split("\n"):
        if line.startswith(">"):
            if cur: L.append(cur)
            cur=0
        else: cur+=len(line.strip())
    if cur: L.append(cur)
    c=collections.Counter(L)
    print("%-10s total=%-7d sampled=%-5d modal lengths: %s"%(k,n,len(L),c.most_common(4)))
