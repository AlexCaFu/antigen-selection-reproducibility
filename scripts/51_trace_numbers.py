"""Every number in the manuscript must be readable from a deposited result file.

Numbers are extracted from the manuscript source, then matched against the
values held in the deposited JSON result files, at the precision printed. A
number that does not match is not necessarily wrong: counts, parameters and
round figures legitimately appear in prose. The script separates matched from
unmatched so the unmatched list can be checked one by one rather than assumed.
"""
import re,json,glob,os,sys
MS=os.environ.get("MS_SRC","manuscript/content_v10.js")   # deposit path repair, AUDIT.md defect 19
RES=sorted(glob.glob("results/*.json"))+sorted(glob.glob("results/*.json"))
vals=set()
def harvest(o):
    if isinstance(o,dict):
        for v in o.values(): harvest(v)
    elif isinstance(o,(list,tuple)):
        for v in o: harvest(v)
    elif isinstance(o,bool): pass
    elif isinstance(o,(int,float)):
        vals.add(round(float(o),6))
        for d in (0,1,2,3,4):
            vals.add(round(float(o),d))
            vals.add(round(100*float(o),d))
for f in RES:
    try: harvest(json.load(open(f)))
    except Exception as e: print("skip",os.path.basename(f),type(e).__name__)
print("distinct values available from %d result files: %d"%(len(RES),len(vals)))
txt=open(MS).read()
# numbers as printed in prose and tables, commas stripped
toks=re.findall(r"(?<![A-Za-z0-9_.])(-?\d{1,3}(?:,\d{3})*(?:\.\d+)?|-?\d+\.\d+)(?![0-9])",txt)
seen=[]; 
for t in toks:
    x=float(t.replace(",",""))
    seen.append((t,x))
matched=[];unmatched=[]
for t,x in seen:
    if round(x,6) in vals or round(x,4) in vals or round(x,3) in vals or round(x,2) in vals:
        matched.append(t)
    else: unmatched.append(t)
print("numeric tokens in manuscript: %d"%len(seen))
print("matched to a result file:     %d"%len(matched))
print("not matched:                  %d"%len(unmatched))
from collections import Counter
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
print("\nunmatched tokens by frequency:")
for t,c in Counter(unmatched).most_common(60):
    print("   %-12s x%d"%(t,c))
