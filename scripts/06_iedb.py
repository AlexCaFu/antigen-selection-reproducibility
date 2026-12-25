import urllib.request, json, time, sys, os, hashlib, datetime
OUT = sys.argv[1]
BASE = "https://query-api.iedb.org/epitope_search"
def get(url, tries=5):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"Accept":"application/json"})
            with urllib.request.urlopen(req, timeout=120) as r: return json.loads(r.read().decode())
        except Exception as e:
            if i == tries-1: raise
            time.sleep(3*(i+1))
recs, offset, LIM = [], 0, 100
while True:
    u = ("%s?offset=%d&limit=%d&order=structure_id"
         "&parent_source_antigen_source_org_name=like.*Measles*" % (BASE, offset, LIM))
    page = get(u)
    if not page: break
    recs.extend(page); offset += LIM
    sys.stderr.write("fetched %d\n" % len(recs)); sys.stderr.flush()
    if len(page) < LIM: break
    time.sleep(0.4)
    if offset > 20000: break
raw = json.dumps(recs)
open(os.path.join(OUT, "iedb_measles_raw.json"), "w").write(raw)
print("records:", len(recs))
print("sha256:", hashlib.sha256(raw.encode()).hexdigest())
print("retrieved_utc:", datetime.datetime.now(datetime.UTC).isoformat())
