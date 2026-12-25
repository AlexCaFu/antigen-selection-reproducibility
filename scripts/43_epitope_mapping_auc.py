"""Map IEDB peptides into each antigen's own reference and ask which score
recovers epitope-supported windows.

Mapping. Each retrieved peptide is searched for as an exact substring of the
antigen's reference sequence, which is the modal-length consensus used
throughout this analysis. A peptide that occurs is recorded once per record,
whatever the number of occurrences, and the positions it spans are marked.
Peptides shorter than 8 residues are discarded: an exact 8-mer match in a
600-residue protein arises by chance with probability near 2e-8, so spurious
matches are negligible above that length, while shorter peptides are not safe
to place.

Support. A window's epitope support is the fraction of its positions covered
by at least one mapped peptide. A window is called supported when every
position is covered, which is the strict reading, and the analysis is repeated
with a threshold of half the positions as a sensitivity check.

Evaluation. For each antigen and score the question is whether supported
windows rank above unsupported ones. The statistic is the probability that a
randomly chosen supported window outranks a randomly chosen unsupported one
under uniform tie-breaking, which is the tie-corrected Mann-Whitney statistic,
equal to the area under the receiver operating characteristic. A value of 0.5
is no recovery. Ties contribute one half, which is exactly the tie-aware
treatment used elsewhere in this work, so the statistic does not reward a
score for being degenerate.
"""
import numpy as np, json, os, re, sys, importlib.util
import gzip as _gz                      # deposit path repair, AUDIT.md defect 19
def _isfa(fn): return fn.endswith((".fasta",".fasta.gz")) or fn.endswith(".fasta.gz")
def _stem(fn): return fn[:-9] if fn.endswith(".fasta.gz") else fn[:-6]
def _o(p): return _gz.open(p,"rt") if str(p).endswith(".gz") else open(p)
spec=importlib.util.spec_from_file_location("ms","scripts/35_multiscore.py")
sys.argv=["x","data/panel","results","results","1","0"]   # deposit path repair, AUDIT.md defect 19
MS=importlib.util.module_from_spec(spec); spec.loader.exec_module(MS)
AA="ACDEFGHIKLMNPQRSTVWY"; IDX={a:i for i,a in enumerate(AA)}
MEAS="results"
bg=np.array(json.load(open("results/panel_background.json"))["frequencies"])
MIN_PEP=8
# which organism caches may contain peptides for each antigen
SRC={"InfluenzaA_H1_HA":["InfluenzaA"],"InfluenzaA_H3_HA":["InfluenzaA"],
 "InfluenzaA_H5_HA":["InfluenzaA"],"InfluenzaA_N2_NA":["InfluenzaA"],
 "InfluenzaB_HA":["InfluenzaB"],"SARSCoV2_S":["SARSCoV2"],"SARSCoV2_N":["SARSCoV2"],
 "HBV_HBsAg":["HBV"],"HPV16_L1":["HPV"],"Rabies_G":["Rabies"],
 "Polio_VP1":["EnterovirusC"],"EV71_VP1":["EnterovirusA"],
 "Rotavirus_VP7":["Rotavirus"],"Rotavirus_VP4":["Rotavirus"],
 "VZV_gE":["VZV"],"CMV_gB":["CMV"],"JEV_E":["JEV"],
 "DENV1_E":["DENV"],"DENV2_E":["DENV"],"DENV3_E":["DENV"],"DENV4_E":["DENV"],
 "Mumps_F":["Mumps"],"Mumps_HN":["Mumps"],"Ebola_GP":["Ebola"],
 "CHIKV_E1":["CHIKV"],"WNV_E":["WNV"],"RSV_F":["RSV"],"RSV_G":["RSV"],
 "Rubella_E1":["Rubella"],"Measles_H":["Measles"],"Measles_F":["Measles"]}

def load_pep(tags):
    out={}
    for t in tags:
        p=os.path.join("cache_pep_manifest","%s.json"%t)
        if not os.path.exists(p): continue
        d=json.load(open(p))
        if not d.get("complete"): print("  warning: %s cache incomplete"%t)
        for sid,seq in d["records"].items():
            if len(seq)>=MIN_PEP and re.fullmatch(r"[%s]+"%AA,seq): out[sid]=seq
    return out

def consensus(X):
    """Modal residue per position: the reference frame used throughout."""
    L=X.shape[1]; s=[]
    for j in range(L):
        s.append(AA[int(np.bincount(X[:,j],minlength=20).argmax())])
    return "".join(s)

def auc_tie_aware(score, label):
    """P(supported outranks unsupported) with ties counting one half."""
    pos=score[label]; neg=score[~label]
    if len(pos)==0 or len(neg)==0: return None
    order=np.argsort(np.concatenate([pos,neg]),kind="stable")
    allv=np.concatenate([pos,neg]); n1=len(pos)
    r=np.empty(len(allv)); sv=allv[order]
    i=0
    while i<len(sv):
        j=i
        while j+1<len(sv) and sv[j+1]==sv[i]: j+=1
        r[order[i:j+1]]=(i+j)/2.0+1.0
        i=j+1
    R1=r[:n1].sum()
    U=R1-n1*(n1+1)/2.0
    return float(U/(n1*len(neg)))

T=[(_stem(fn),os.path.join("data/panel",fn),"fasta") for fn in sorted(os.listdir("data/panel")) if _isfa(fn)]
T+=[("Measles_H",os.path.join(MEAS,"seqs_H.txt"),"tsv"),("Measles_F",os.path.join(MEAS,"seqs_F.txt"),"tsv")]
M=json.load(open("results/multiscore.json"))
OUT={}
print("%-18s %7s %9s %9s %8s  %s"%("antigen","peptides","mapped","covered%","supported","AUC by score"))
for name,path,kind in T:
    if M.get(name,{}).get("excluded",True): continue
    if name not in SRC: continue
    S=MS.rf(path) if kind=="fasta" else MS.rt(path)
    L=len(S[0]); S=[s for s in S if len(s)==L and not re.search(r"[^ACDEFGHIKLMNPQRSTVWY]",s)]
    X=np.array([[IDX[c] for c in s] for s in S],dtype=np.uint8)
    ref=consensus(X)
    peps=load_pep(SRC[name])
    cov=np.zeros(L,dtype=bool); mapped=0; spans=[]
    for sid,seq in peps.items():
        k=ref.find(seq); hit=False
        while k>=0:                      # every occurrence, not only the first
            cov[k:k+len(seq)]=True; spans.append((k,k+len(seq))); hit=True
            k=ref.find(seq,k+1)
        if hit: mapped+=1                # the record still counts once
    rec={"n_peptides_considered":len(peps),"n_mapped":mapped,
         "L":L,"positions_covered":int(cov.sum()),
         "fraction_covered":round(float(cov.mean()),4),"scores":{}}
    V=MS.pos_values(MS.counts(X),bg)
    line=""
    for w in (9,15):
        csum=np.concatenate([[0],np.cumsum(cov.astype(np.int64))])
        wcov=(csum[w:]-csum[:-w])/w
        for thr,tag in ((1.0,"strict"),(0.5,"half")):
            lab=wcov>=thr-1e-12
            if lab.sum()==0 or (~lab).sum()==0:
                for sc in MS.SCORES:
                    rec["scores"].setdefault(sc,{})["w%d_%s"%(w,tag)]=None
                continue
            for sc in MS.SCORES:
                N=MS.canon(MS.winsum(V[sc],w)).astype(float)
                a=auc_tie_aware(N,lab)
                rec["scores"].setdefault(sc,{})["w%d_%s"%(w,tag)]=round(a,4) if a is not None else None
        if w==9:
            line=" ".join("%s=%s"%(sc[:4],rec["scores"][sc].get("w9_strict")) for sc in MS.SCORES)
            nsup=int((wcov>=1.0-1e-12).sum())
    OUT[name]=rec
    print("%-18s %7d %9d %9.3f %8d  %s"%(name,len(peps),mapped,rec["fraction_covered"],nsup,line))
    sys.stdout.flush()
json.dump(OUT,open("results/epitope_recovery.json","w"),indent=2)
print("\nwritten results/epitope_recovery.json")
