"""Epitope-database coverage across the antigen panel.
Records are cached per source organism and reused across antigens of that
organism. Where the per-organism cap is reached, coverage is reported as a
lower bound rather than as an exact value. Resumable."""
import urllib.request, urllib.parse, json, time, os, sys, collections
BASE="https://query-api.iedb.org/epitope_search"
CACHE,RES = sys.argv[1],sys.argv[2]
CAP=int(sys.argv[3]) if len(sys.argv)>3 else 6000
BUDGET=float(sys.argv[4]) if len(sys.argv)>4 else 480.0
os.makedirs(CACHE,exist_ok=True); os.makedirs(RES,exist_ok=True); t0=time.time()
ORG={ # antigen -> (iedb organism substring, antigen name keywords, reference length)
"InfluenzaA_H1_HA":("Influenza A","hemagglutinin",566),
"InfluenzaA_H3_HA":("Influenza A","hemagglutinin",566),
"InfluenzaA_H5_HA":("Influenza A","hemagglutinin",567),
"InfluenzaA_N2_NA":("Influenza A","neuraminidase",469),
"InfluenzaB_HA":("Influenza B","hemagglutinin",582),
"SARSCoV2_S":("coronavirus 2","spike|surface glycoprotein",1269),
"SARSCoV2_N":("coronavirus 2","nucleoprotein|nucleocapsid",416),
"HBV_HBsAg":("Hepatitis B","surface|envelope",226),
"HPV16_L1":("papillomavirus","L1|major capsid",531),
"Rabies_G":("Rabies","glycoprotein",524),
"Polio_VP1":("poliovirus","VP1|capsid|polyprotein",302),
"Rotavirus_VP7":("Rotavirus","VP7|outer capsid",326),
"Rotavirus_VP4":("Rotavirus","VP4|outer capsid",775),
"VZV_gE":("herpesvirus 3","glycoprotein E|gE",623),
"JEV_E":("Japanese encephalitis","envelope|polyprotein",500),
"DENV1_E":("Dengue","envelope|polyprotein",495),
"DENV2_E":("Dengue","envelope|polyprotein",495),
"DENV3_E":("Dengue","envelope|polyprotein",493),
"DENV4_E":("Dengue","envelope|polyprotein",495),
"Mumps_F":("Mumps","fusion",538),
"Mumps_HN":("Mumps","hemagglutinin|HN",582),
"Ebola_GP":("ebolavirus","glycoprotein",676),
"CMV_gB":("herpesvirus 5","glycoprotein B|gB",907),
"CHIKV_E1":("Chikungunya","E1|structural polyprotein",439),
"WNV_E":("West Nile","envelope|polyprotein",472),
"EV71_VP1":("Enterovirus A","VP1|capsid|polyprotein",297),
"RSV_F":("respiratory syncytial","fusion",574),
"RSV_G":("respiratory syncytial","attachment|glycoprotein G|G protein",321),
"Rubella_E1":("Rubella","E1|structural polyprotein|spike",481),
"Measles_H":("Measles","hemagglutinin",617),
"Measles_F":("Measles","fusion",550),
}
def get(u,tries=4):
    for i in range(tries):
        try:
            req=urllib.request.Request(u,headers={"Accept":"application/json"})
            with urllib.request.urlopen(req,timeout=240) as r: return json.loads(r.read().decode())
        except Exception:
            if i==tries-1: raise
            time.sleep(4*(i+1))
def org_records(org):
    fp=os.path.join(CACHE,"iedb_"+org.replace(" ","_")+".json")
    if os.path.exists(fp):
        d=json.load(open(fp)); return d["records"],d["capped"]
    recs=[];off=0;capped=False
    while True:
        if time.time()-t0>BUDGET: return None,None
        page=get("%s?offset=%d&limit=500&order=structure_id&parent_source_antigen_source_org_name=like.*%s*"
                 %(BASE,off,urllib.parse.quote(org)))
        recs.extend(page); off+=500
        if len(page)<500: break
        if off>=CAP: capped=True; break
        time.sleep(0.2)
    slim=[]
    for x in recs:
        if x.get("structure_type")!="Linear peptide": continue
        slim.append({"id":x["structure_id"],
            "pos":"Positive" in (x.get("qualitative_measures") or []),
            "ag":[(a.get("accession"),a.get("name"),a.get("starting_position"),a.get("ending_position"))
                  for a in (x.get("curated_source_antigens") or [])]})
    json.dump({"records":slim,"capped":capped},open(fp,"w"))
    return slim,capped
store=os.path.join(RES,"panel_saturation.json")
OUT=json.load(open(store)) if os.path.exists(store) else {}
for name,(org,kw,L) in ORG.items():
    if name in OUT: continue
    if time.time()-t0>BUDGET: print("time budget reached; rerun to continue"); break
    recs,capped=org_records(org)
    if recs is None: print("time budget reached mid-organism; rerun"); break
    kws=[k.lower() for k in kw.split("|")]
    byacc=collections.defaultdict(list)
    for x in recs:
        for acc,nm,s,e in x["ag"]:
            if not acc or not s or not e or s<1 or e<s: continue
            if not any(k in (nm or "").lower() for k in kws): continue
            byacc[acc].append((s,e,x["id"],x["pos"]))
    cand=[(len({r[2] for r in v}),acc,v) for acc,v in byacc.items() if max(r[1] for r in v)<=L]
    if not cand:
        OUT[name]={"usable_accession":None,"records_scanned":len(recs),"capped":capped}
        print("%-18s no reference accession fits L=%d"%(name,L))
    else:
        cand.sort(reverse=True); _,acc,v=cand[0]
        cov=[0]*(L+1); covp=[0]*(L+1); seen=set()
        for s,e,sid,pos in v:
            if sid in seen: continue
            seen.add(sid)
            for p in range(s,e+1):
                cov[p]+=1
                if pos: covp[p]+=1
        c=sum(1 for p in range(1,L+1) if cov[p]>0); cp=sum(1 for p in range(1,L+1) if covp[p]>0)
        OUT[name]={"usable_accession":acc,"reference_length":L,"epitope_records":len(seen),
            "coverage_pct":round(100*c/L,1),"coverage_positive_pct":round(100*cp/L,1),
            "mean_density":round(sum(cov[1:])/L,2),"max_density":max(cov[1:]),
            "capped":capped,"is_lower_bound":bool(capped)}
        print("%-18s acc=%-13s recs=%4d coverage=%5.1f%%%s"%(name,acc,len(seen),
              OUT[name]["coverage_pct"]," (lower bound)" if capped else ""))
    json.dump(OUT,open(store,"w"),indent=2); sys.stdout.flush()
print("\nstored %d of %d"%(len(OUT),len(ORG)))
