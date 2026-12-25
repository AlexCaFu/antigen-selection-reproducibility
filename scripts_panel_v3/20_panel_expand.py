"""Download an expanded panel of viral vaccine antigens.
Resumable: targets whose .fasta already exists are skipped.
Modal full length is detected from the retrieved records rather than guessed."""
import urllib.request, urllib.parse, json, time, os, sys, hashlib, collections, random, re, datetime
B="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
OUT=sys.argv[1]; CAP=int(sys.argv[2]) if len(sys.argv)>2 else 5000
BUDGET=float(sys.argv[3]) if len(sys.argv)>3 else 500.0
os.makedirs(OUT,exist_ok=True); random.seed(42); t0=time.time()
T={
"InfluenzaA_H1_HA":'"Influenza A virus"[Organism] AND hemagglutinin[Title] AND H1N1[All Fields]',
"InfluenzaA_H5_HA":'"Influenza A virus"[Organism] AND hemagglutinin[Title] AND H5N1[All Fields]',
"InfluenzaB_HA":'"Influenza B virus"[Organism] AND hemagglutinin[Title]',
"InfluenzaA_N2_NA":'"Influenza A virus"[Organism] AND neuraminidase[Title] AND H3N2[All Fields]',
"SARSCoV2_S":'"Severe acute respiratory syndrome coronavirus 2"[Organism] AND surface glycoprotein[Title]',
"SARSCoV2_N":'"Severe acute respiratory syndrome coronavirus 2"[Organism] AND nucleocapsid[Title]',
"HBV_HBsAg":'"Hepatitis B virus"[Organism] AND (surface antigen[Title] OR "S protein"[Title])',
"HPV16_L1":'"Human papillomavirus type 16"[Organism] AND L1[Title]',
"HPV18_L1":'"Alphapapillomavirus 7"[Organism] AND L1[Title] AND "type 18"[All Fields]',
"Rabies_G":'"Rabies lyssavirus"[Organism] AND glycoprotein[Title]',
"Polio_VP1":'"Enterovirus C"[Organism] AND VP1[Title] AND poliovirus[All Fields]',
"Rotavirus_VP7":'"Rotavirus A"[Organism] AND VP7[Title]',
"Rotavirus_VP4":'"Rotavirus A"[Organism] AND VP4[Title]',
"VZV_gE":'"Human alphaherpesvirus 3"[Organism] AND (glycoprotein E[Title] OR gE[Title])',
"HIV1_gp120":'"Human immunodeficiency virus 1"[Organism] AND envelope glycoprotein[Title]',
"HAV_VP1":'"Hepatovirus A"[Organism] AND VP1[Title]',
"JEV_E":'"Japanese encephalitis virus"[Organism] AND envelope[Title]',
"YFV_E":'"Yellow fever virus"[Organism] AND envelope[Title]',
"Zika_E":'"Zika virus"[Organism] AND envelope[Title]',
"DENV1_E":'"Dengue virus 1"[Organism] AND envelope[Title]',
"DENV3_E":'"Dengue virus 3"[Organism] AND envelope[Title]',
"DENV4_E":'"Dengue virus 4"[Organism] AND envelope[Title]',
"Mumps_F":'"Mumps orthorubulavirus"[Organism] AND fusion[Title]',
"Measles_N":'"Measles morbillivirus"[Organism] AND nucleoprotein[Title]',
"Ebola_GP":'"Zaire ebolavirus"[Organism] AND glycoprotein[Title]',
"CMV_gB":'"Human betaherpesvirus 5"[Organism] AND (glycoprotein B[Title] OR gB[Title])',
"Norovirus_VP1":'"Norwalk virus"[Organism] AND (VP1[Title] OR capsid[Title])',
"CHIKV_E1":'"Chikungunya virus"[Organism] AND E1[Title]',
"WNV_E":'"West Nile virus"[Organism] AND envelope[Title]',
"EV71_VP1":'"Enterovirus A71"[Organism] AND VP1[Title]',
"RSV_G":'"Human orthopneumovirus"[Organism] AND (attachment[Title] OR "G protein"[Title] OR glycoprotein G[Title])',
"HEV_ORF2":'"Orthohepevirus A"[Organism] AND (ORF2[Title] OR capsid[Title])',
}
def get(u,data=None,tries=5):
    for i in range(tries):
        try:
            req=urllib.request.Request(u,data=data.encode() if data else None)
            with urllib.request.urlopen(req,timeout=240) as r: return r.read().decode("utf-8","replace")
        except Exception:
            if i==tries-1: raise
            time.sleep(3*(i+1))
def parse(fa):
    s={};a=None;b=[]
    for ln in fa.split("\n"):
        if ln.startswith(">"):
            if a: s[a]="".join(b)
            a=ln[1:].split()[0]; b=[]
        elif ln.strip(): b.append(ln.strip())
    if a: s[a]="".join(b)
    return s
prov_path=os.path.join(OUT,"provenance_expanded.json")
PROV=json.load(open(prov_path)) if os.path.exists(prov_path) else {}
done=skipped=0
for name,term in T.items():
    fp=os.path.join(OUT,name+".fasta")
    if os.path.exists(fp): skipped+=1; continue
    if time.time()-t0>BUDGET:
        sys.stderr.write("time budget reached; rerun to continue\n"); break
    try:
        d=json.loads(get(B+"esearch.fcgi?db=protein&retmode=json&retmax=100000&term="+urllib.parse.quote(term)))["esearchresult"]
    except Exception as e:
        sys.stderr.write("%s esearch failed: %s\n"%(name,str(e)[:60])); continue
    ids=d.get("idlist",[]); total=int(d.get("count",0))
    if total==0: sys.stderr.write("%s: zero hits\n"%name); continue
    if len(ids)>CAP: ids=sorted(random.sample(ids,CAP))
    chunks=[]
    for i in range(0,len(ids),400):
        chunks.append(get(B+"efetch.fcgi",data="db=protein&rettype=fasta&retmode=text&id="+",".join(ids[i:i+400])))
        time.sleep(0.7)
    seqs=parse("".join(chunks))
    lens=collections.Counter(len(s) for s in seqs.values())
    if not lens: continue
    L,cnt=lens.most_common(1)[0]
    kept={k:v for k,v in seqs.items() if len(v)==L and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",v)}
    fa="".join(">%s\n%s\n"%(k,v) for k,v in kept.items())
    open(fp,"w").write(fa)
    PROV[name]={"term":term,"total_in_ncbi":total,"retrieved":len(ids),"modal_length":L,
                "n_at_modal_length":len(kept),"sha256":hashlib.sha256(fa.encode()).hexdigest(),
                "retrieved_utc":datetime.datetime.now(datetime.UTC).isoformat()}
    json.dump(PROV,open(prov_path,"w"),indent=2)
    done+=1
    print("%-18s total=%7d modal_len=%4d kept=%5d"%(name,total,L,len(kept))); sys.stdout.flush()
print("\ndownloaded %d, already present %d, remaining %d"%(done,skipped,len(T)-done-skipped))
