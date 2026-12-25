"""Discover the organism strings IEDB actually uses, rather than assuming them.

The withdrawn analysis queried IEDB with colloquial virus names against a field
that holds current taxonomic binomials, so several queries returned nothing and
the affected antigens were recorded as lacking data when the query had failed.
This script probes the field with short distinctive fragments, collects the
organism strings that come back, and deposits the mapping with the date of
retrieval. Nothing is taken from memory.
"""
import urllib.request, urllib.parse, json, time, collections, sys, os
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
BASE="https://query-api.iedb.org/epitope_search"
FIELD="parent_source_antigen_source_org_name"
OUT="results/iedb_organism_names.json"
def q(params, tries=3, timeout=180):
    for i in range(tries):
        try:
            req=urllib.request.Request(BASE+"?"+params,headers={"Accept":"application/json"})
            with urllib.request.urlopen(req,timeout=timeout) as r:
                return json.loads(r.read().decode())
        except Exception as e:
            if i==tries-1: return {"__err":type(e).__name__+" "+str(e)[:70]}
            time.sleep(5*(i+1))
# short fragments chosen to be distinctive and to survive renaming
FRAG={
 "InfluenzaA":["influenza"],"InfluenzaB":["influenza"],
 "SARSCoV2":["sars","corona"],"HBV":["hepad","hepatitis b"],
 "HPV16":["papilloma"],"Rabies":["lyssa","rabies"],
 "Polio":["coxsackiepol","poliovirus","enterovirus"],
 "Rotavirus":["rotavirus"],"VZV":["varicell"],"CMV":["cytomegalo"],
 "JEV":["japanic","japonic","japanese"],"DENV":["dengue"],
 "Mumps":["rubula","mumps","parotitid"],"Ebola":["ebola"],
 "CHIKV":["chikungunya"],"WNV":["nilense","west nile","nile"],
 "EV71":["enterovirus"],"RSV":["pneumovirus","syncytial"],
 "Rubella":["rubivirus","rubell"],"Measles":["morbilli","measles"]}
store=json.load(open(OUT)) if os.path.exists(OUT) else {"retrieved":None,"fragments":{}}
seen=store["fragments"]
for tag,frags in FRAG.items():
    for f in frags:
        key="%s::%s"%(tag,f)
        if key in seen: continue
        d=q("offset=0&limit=120&order=structure_id&%s=ilike.*%s*"%(FIELD,urllib.parse.quote(f)))
        if isinstance(d,dict) and "__err" in d:
            print("%-28s FAIL %s"%(key,d["__err"])); continue
        names=collections.Counter()
        for x in d:
            v=x.get("parent_source_antigen_source_org_names")
            if isinstance(v,list):
                for n in v: names[n]+=1
            elif v: names[str(v)]+=1
        seen[key]={"n_records_sampled":len(d),"names":names.most_common(12)}
        print("%-28s n=%4d  %s"%(key,len(d),[n for n,_ in names.most_common(5)]))
        sys.stdout.flush()
        store["retrieved"]=time.strftime("%Y-%m-%d")
        json.dump(store,open(OUT,"w"),indent=2)
        time.sleep(0.4)
print("\nstored %d fragment probes"%len(seen))
