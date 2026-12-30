#!/usr/bin/env python3
"""Check the revised package and replay supplied summary results without external inputs."""
import argparse, ast, hashlib, json, os, subprocess, sys, tempfile
from pathlib import Path
root=Path(__file__).resolve().parent
def check(ok,msg):
    if not ok: raise SystemExit(msg)
def verify():
    lines=(root/'MANIFEST.sha256').read_text(encoding='utf-8').splitlines()
    expected={}
    for line in lines:
        digest,name=line.split('  ',1)
        check(name not in expected and len(digest)==64,'Invalid manifest')
        expected[name]=digest
    seen=set()
    for path in root.rglob('*'):
        check(not path.is_symlink(),'Unexpected symbolic link')
        if path.is_dir(): continue
        name=path.relative_to(root).as_posix()
        if name=='MANIFEST.sha256': continue
        check(name in expected,'Unexpected file: '+name)
        check(hashlib.sha256(path.read_bytes()).hexdigest()==expected[name],'Mismatch: '+name)
        seen.add(name)
    check(seen==set(expected),'Missing: '+str(set(expected)-seen))
    print(f'PASS: {len(seen)} SHA-256 entries, no extra files',flush=True)
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--integrity-only',action='store_true')
    cfg=ap.parse_args()
    verify()
    if cfg.integrity_only: return
    check(sys.version_info >= (3,11) and __debug__,'Use Python 3.11+ without optimization')
    os.environ.update(PYTHONDONTWRITEBYTECODE='1',LC_ALL='C',PYTHONUTF8='1')
    counts={}
    for p in sorted(root.rglob('*')):
        if not p.is_file(): continue
        if p.suffix=='.py': ast.parse(p.read_bytes(),filename=p.name)
        elif p.suffix=='.json': json.loads(p.read_bytes())
        elif p.suffix=='.sh': subprocess.run(['bash','-n',str(p)],check=True)
        else: continue
        counts[p.suffix]=counts.get(p.suffix,0)+1
    print('PASS: source/JSON syntax',counts,flush=True)
    scripts=['Original_support/check_support.py','R2.1/verify.py','R2.2/verify.py',
             'R2.2/code/matched_trim.py','R2.3/code/reproduce.py','R2.4/check_guards.py','Design/test_panels.py']
    scripts += [f'R2.{i}/verify.py' for i in range(4,9)]
    scripts += ['Display_tables/check.py','Display_tables/audit_late.py',
                'Supplement_checks/check.py','Supplement_checks/rounding.py',
                'External_inputs/test_add_ds_from_gp.py','External_inputs/prepare_resources.py']
    with tempfile.TemporaryDirectory() as temp:
        for script in scripts:
            print('\nChecking '+script,flush=True)
            subprocess.run([sys.executable,'-B',str(root/script)],cwd=temp,check=True)
    verify()
    print('PASS: offline replay. No external-input workflows run.')
if __name__=='__main__': main()
