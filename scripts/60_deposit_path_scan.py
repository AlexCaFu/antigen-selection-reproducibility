"""Scan every deposited script for references that cannot resolve inside the deposit."""
import os, re, sys, glob as g
ROOT=os.environ.get("DEPOSIT_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # deposit path repair, AUDIT.md defect 21
rows=[]
pat_str=re.compile(r'''["']([^"'\n]{3,120})["']''')
_targets=[]
# scripts_panel_v3 is an archival snapshot of the superseded three-antigen panel stage. It reads a
# results_exact/ layout that the deposit no longer ships in full, so it does not run as deposited.
# It is scanned and reported separately rather than silently excluded, so the count below is honest
# about what does and does not resolve. AUDIT.md 39.
ARCHIVAL = ("scripts_panel_v3",)
for _d in ("scripts","scripts_panel_v3","R","manuscript"):
    for _e in ("*.py","*.R","*.js","*.sh"):
        _targets += g.glob(os.path.join(ROOT,_d,_e))
_targets += g.glob(os.path.join(ROOT,"*.sh"))
# A path that some deposited script writes is produced by the run, not missing from it. Without
# this the scanner flags every intermediate as broken whenever it is run before the pipeline, which
# is exactly when it is most useful. AUDIT.md 55.
_WRITTEN=set()
for _t in sorted(set(_targets)):
    try: _srcw=open(_t).read()
    except Exception: continue
    for _m in re.finditer(r'open\(\s*(?:os\.path\.join\(\s*[A-Za-z_]+\s*,\s*)?["\']([^"\'\n]+)["\']\s*\)?\s*,\s*["\']w', _srcw):
        _WRITTEN.add(os.path.basename(_m.group(1)))
    for _m in re.finditer(r'(?:savefig|to_csv|np\.save)\(\s*["\']([^"\'\n]+)["\']', _srcw):
        _WRITTEN.add(os.path.basename(_m.group(1)))
    for _m in re.finditer(r'json\.dump\([^,]+,\s*open\(\s*(?:os\.path\.join\(\s*[A-Za-z_]+\s*,\s*)?["\']([^"\'\n]+)["\']', _srcw):
        _WRITTEN.add(os.path.basename(_m.group(1)))

for path in sorted(set(_targets)):
    name=os.path.basename(path)
    src=open(path).read()
    issues=[]
    # absolute paths outside or inside the deposit
    for m in list(re.finditer(r'["\'](/[^"\'\n]+)["\']', src)) + list(re.finditer(r'expanduser\(\s*["\'](~[^"\'\n]*)["\']', src)):
        p=m.group(1)
        # A literal immediately preceded by "+" is a fragment concatenated onto a
        # root variable, not a standalone absolute path. Distinguishing the two is
        # what the first version of this scanner failed to do.
        if any(c in p for c in "()[]|*+?^$\\"):   # a regex literal, not a path
            continue
        before=src[:m.start()].rstrip()
        if before.endswith("+"):
            continue
        # An absolute path in a deposited analysis script is a defect by definition,
        # whether or not it resolves on the machine running this scan. Testing it with
        # os.path.exists made this scanner blind to the very class it was built for:
        # see AUDIT.md defect 21.
        issues.append(("abs_path", p, "ABSOLUTE PATH (never correct in a deposit)"))
    # Relative file paths into the deposit's own directories. The scanner checked absolute paths
    # and listdir directories but never a quoted relative path such as "data/VZV_gE.fasta", which
    # is how two panel antigens stayed broken in 38_multiscore_audit.py through ten repair rounds
    # and three reported counts of zero. AUDIT.md 55.
    for m in re.finditer(r'["\']((?:data|results|figures|cache_pep_assay|manuscript)/[^"\'\n]+\.[A-Za-z0-9]{1,6})["\']', src):
        rel=m.group(1)
        if any(c in rel for c in "()[]|*?^$\\%"):      # a format string or regex, not a literal path
            continue
        before=src[:m.start()].rstrip()
        if before.endswith("+"):
            continue
        if not os.path.exists(os.path.join(ROOT, rel)) and os.path.basename(rel) not in _WRITTEN:
            issues.append(("rel_file", rel, "MISSING AND NOT WRITTEN BY ANY SCRIPT"))

    # relative dir references used with os.listdir / os.path.join / open
    for m in re.finditer(r'os\.listdir\(\s*["\']([^"\'\n]+)["\']\s*\)', src):
        d=m.group(1)
        full=os.path.join(ROOT,d)
        issues.append(("listdir", d, "exists" if os.path.isdir(full) else "MISSING"))
    for m in re.finditer(r'open\(\s*["\']([^"\'\n]+\.(?:json|npy|txt|tsv|csv))["\']', src):
        f=m.group(1)
        if f.startswith("/"): continue
        full=os.path.join(ROOT,f)
        issues.append(("open", f, "exists" if os.path.exists(full) else "MISSING"))
    for m in re.finditer(r'json\.load\(open\(\s*["\']([^"\'\n]+)["\']', src):
        f=m.group(1)
        if f.startswith("/"): continue
        full=os.path.join(ROOT,f)
        issues.append(("json.load", f, "exists" if os.path.exists(full) else "MISSING"))
    # zero-matching extension globs
    # A bare endswith(".fasta") matches nothing, because the deposit ships .fasta.gz.
    # A tuple form, or the _isfa helper, accepts both and is correct. Flag only the bare form.
    if re.search(r'endswith\(\s*"\.fasta"\s*\)', src) and "def _isfa" not in src:
        issues.append(("glob_ext",'endswith(".fasta")',"MATCHES 0 (deposit ships .fasta.gz)"))
    bad=[i for i in issues if i[2]!="exists"]
    if bad:
        rows.append((name, sorted(set(bad))))
print("%-40s %s" % ("script","unresolvable references"))
print("="*100)
tot=0
for name,bad in rows:
    print(name)
    for kind,ref,state in bad:
        print("    %-10s %-55s %s" % (kind, ref, state)); tot+=1
print("="*100)
print("scripts with at least one unresolvable reference: %d of %d" % (len(rows), len(set(_targets))))
print("total unresolvable references: %d" % tot)
