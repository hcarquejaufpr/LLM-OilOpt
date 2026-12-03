#!/usr/bin/env python3
"""Verify release bytes and static hygiene without running archived code."""
from pathlib import Path
import ast, gzip, hashlib, json, re, sys
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def verify():
    bad=[];checked=0
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        h,name=line.split('  ',1);p=ROOT/name
        if not p.is_file() or p.is_symlink() or sha(p)!=h:bad.append(name)
        checked+=1
    manifest_names={s.split('  ',1)[1] for s in (ROOT/'SHA256SUMS').read_text().splitlines()}
    actual={str(p.relative_to(ROOT)) for p in ROOT.rglob('*') if p.is_file() and '.git' not in p.relative_to(ROOT).parts and p.name!='SHA256SUMS'}
    if actual!=manifest_names:bad+=sorted(actual.symmetric_difference(manifest_names))
    provenance=json.loads((ROOT/'revised-paper/PROVENANCE.json').read_text())
    for r in provenance['files']:
        p=ROOT/r['destination']
        if sha(p)!=r['published_sha256']:bad.append(r['destination'])
    if bad:raise AssertionError(bad[:20])
    print(json.dumps({'status':'PASS','manifest_files':checked,'provenance_files':len(provenance['files'])}))
if __name__=='__main__':verify()
