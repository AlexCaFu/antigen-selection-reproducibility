"""Is epitope-database coverage saturated for other vaccine antigens too?"""
import urllib.request, urllib.parse, json, time, sys, os, collections
OUT=sys.argv[1]
BASE="https://query-api.iedb.org/epitope_search"
TARGETS={
 "InfluenzaA_H3_HA":("Influenza A","hemagglutinin",566),
 "RSV_F":("respiratory syncytial","fusion",574),
 "DENV2_E":("Dengue","envelope|polyprotein|genome polyprotein",495),
 "Mumps_HN":("Mumps","hemagglutinin|HN",582),
 "Rubella_E1":("Rubella","E1|structural polyprotein|spike",481),
}
def get(u,tries=5):
    for i in range(tries):
        try:
            req=urllib.request.Request(u,headers={"Accept":"application/json"})
            with urllib.request.urlopen(req,timeout=180) as r: return json.loads(r.read().decode())
        except Exception:
            if i==tries-1: raise
            time.sleep(3*(i+1))
def fetch(org,cap=12000):
    recs=[];off=0
    while off<cap:
        u=("%s?offset=%d&limit=100&order=structure_id"
           "&parent_source_antigen_source_org_name=like.*%s*"%(BASE,off,urllib.parse.quote(org)))
        page=get(u)
        if not page: break
        recs.extend(page); off+=100
        if len(page)<100: break
        time.sleep(0.25)
    return recs
RESULT={}
for name,(org,kw,L) in TARGETS.items():
    recs=fetch(org)
    kws=[k.lower() for k in kw.split("|")]
    byacc=collections.defaultdict(list)
    for x in recs:
        if x.get("structure_type")!="Linear peptide": continue
        for a in (x.get("curated_source_antigens") or []):
            nm=(a.get("name") or "").lower()
            if not any(k in nm for k in kws): continue
            s,e=a.get("starting_position"),a.get("ending_position")
            if not s or not e or s<1 or e<s: continue
            byacc[a.get("accession")].append((s,e,x["structure_id"],
                "Positive" in (x.get("qualitative_measures") or [])))
    # choose the accession whose span fits L and has most records
    cand=[(len({r[2] for r in v}),acc,v) for acc,v in byacc.items() if max(r[1] for r in v)<=L]
    if not cand:
        RESULT[name]={"records_scanned":len(recs),"usable_accession":None,
                      "note":"no accession with all epitope spans inside the analysed length"}
        print("%-18s no usable reference accession (%d records scanned)"%(name,len(recs))); continue
    cand.sort(reverse=True); nrec,acc,v=cand[0]
    cov=[0]*(L+1); covp=[0]*(L+1)
    seen=set()
    for s,e,sid,pos in v:
        if (sid,acc) in seen: continue
        seen.add((sid,acc))
        for p in range(s,e+1):
            cov[p]+=1
            if pos: covp[p]+=1
    c=sum(1 for p in range(1,L+1) if cov[p]>0); cp=sum(1 for p in range(1,L+1) if covp[p]>0)
    RESULT[name]={"records_scanned":len(recs),"usable_accession":acc,"reference_length":L,
        "distinct_epitope_records":len(seen),
        "positions_covered_pct":round(100*c/L,1),
        "positions_covered_positive_pct":round(100*cp/L,1),
        "mean_density":round(sum(cov[1:])/L,2),"max_density":max(cov[1:])}
    print("%-18s acc=%-14s records=%4d coverage=%5.1f%% (positive %5.1f%%) density mean %.2f max %d"%(
        name,acc,len(seen),RESULT[name]["positions_covered_pct"],
        RESULT[name]["positions_covered_positive_pct"],RESULT[name]["mean_density"],RESULT[name]["max_density"]))
    sys.stdout.flush()
json.dump(RESULT,open(os.path.join(OUT,"panel_iedb_saturation.json"),"w"),indent=2)
