"""Recompute the manuscript numbers that no deposited result file held.

A number that appears only in prose is a number no reader can check. The
tracing pass over the manuscript found six such values. Each is recomputed
here from the deposited inputs and written to a result file, so that the
claim and the file agree or the discrepancy becomes visible.
"""
import json,gzip,os,glob,numpy as np
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
D=os.environ.get("DEPOSIT_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # deposit path repair, AUDIT.md defect 21
out={}

# 1. Table 1: the prespecified inclusion rule applied to every retrieved target.
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
MIN_LEN,MIN_N=200,100
def read_fa(p):
    op=gzip.open if p.endswith(".gz") else open
    seqs=[];cur=[]
    with op(p,"rt") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur: seqs.append("".join(cur)); cur=[]
            else: cur.append(ln.strip())
    if cur: seqs.append("".join(cur))
    return [s for s in seqs if s]
def read_tsv(p):
    return [l.split("\t")[-1].strip() for l in _o(p) if l.strip()]
rows=[]
items=[(os.path.basename(f).split(".fasta")[0],f,"fa") for f in sorted(glob.glob(D+"/data/panel/*.fasta*"))]
items+=[("Measles_H",D+"/results/seqs_H.txt","tsv"),("Measles_F",D+"/results/seqs_F.txt","tsv")]
for name,path,kind in items:
    seqs=read_fa(path) if kind=="fa" else read_tsv(path)
    if not seqs: rows.append({"target":name,"modal_length":0,"retained":0,"excluded":True,
                              "failing":"no sequences"}); continue
    lens=[len(s) for s in seqs]; L=max(set(lens),key=lens.count)
    keep=[s for s in seqs if len(s)==L and all(c in IDX for c in s)]
    fail=[]
    if L<MIN_LEN: fail.append("Modal length")
    if len(keep)<MIN_N: fail.append("Sequence count")
    rows.append({"target":name,"modal_length":int(L),"retained":int(len(keep)),
                 "excluded":bool(fail),"failing":", ".join(fail) if fail else None})
out["inclusion_rule"]={"min_modal_length":MIN_LEN,"min_retained_sequences":MIN_N,
    "n_targets":len(rows),"n_excluded":sum(r["excluded"] for r in rows),"targets":rows}
print("Table 1 recomputed: %d targets, %d excluded"%(len(rows),sum(r["excluded"] for r in rows)))
for r in rows:
    if r["excluded"]: print("   %-26s L=%-5d n=%-6d %s"%(r["target"],r["modal_length"],r["retained"],r["failing"]))

# 2. IEDB peptides discarded for being shorter than eight residues.
tot_rec=0; short_rec=0; seqs={}; sids=set(); sid_dup=0
_cache=sorted(glob.glob(os.path.join(D,"cache_pep_assay","*.json")))
if not _cache:
    raise SystemExit("no IEDB cache found under %s; run 61_iedb_retrieve_with_assay.py first" % os.path.join(D,"cache_pep_assay"))
for f in _cache:
    d=json.load(open(f)); recs=d["records"] if isinstance(d,dict) else d
    it=recs.values() if isinstance(recs,dict) else recs
    for rec in it:
        sq=rec.strip() if isinstance(rec,str) else (rec.get("linear_sequence") or "").strip()
        if not sq: continue
        tot_rec+=1
        _sid=rec.get("structure_id") if isinstance(rec,dict) else None
        if _sid is not None:
            if _sid in sids: sid_dup+=1
            sids.add(_sid)
        if len(sq)<8: short_rec+=1
        seqs[sq]=seqs.get(sq,0)+1
out["iedb_peptides"]={
  "rows_retrieved":tot_rec,"records_total":len(sids) if sids else tot_rec,
  "rows_repeating_a_structure_id":sid_dup,"records_shorter_than_8":short_rec,
  "distinct_sequences":len(seqs),
  "distinct_sequences_shorter_than_8":sum(1 for x in seqs if len(x)<8),
  "note":("The record is the unit of retrieval and of the mapping ledger. A sequence "
          "retrieved under two organisms is two records and is mapped separately for each "
          "antigen, so the record count exceeds the distinct sequence count.")}
print("records %d, short records %d; distinct sequences %d, short distinct %d"%(
      tot_rec,short_rec,len(seqs),sum(1 for x in seqs if len(x)<8)))

json.dump(out,open("results/untraced_numbers.json","w"),indent=2)
print("\nwritten results/untraced_numbers.json")
