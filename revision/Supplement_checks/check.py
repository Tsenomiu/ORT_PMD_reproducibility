"""Reconstruct printed S4 and S10 from local archived inputs; standard library only."""
import csv
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE.parent

def require(ok, context):
    if not ok:
        raise ValueError(context)

def records(path, sep='\t'):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter=sep))

def printed(suffix):
    path, = (ROOT/'Display_tables').glob('si_*_'+suffix+'.tsv')
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.reader(f, delimiter='\t'))[1:]

people = ('ORT15', 'ORT16')
methods = ('bamrefine5','rescale5')
chroms = range(1,23)
keys = {(p,m,c) for p in people for m in methods for c in chroms}
calls = {}
for line in (HERE/'perchr_gcsv_rows.txt').read_text(encoding='utf-8').splitlines():
    lhs,rhs = line.split('|')
    p,m,c = lhs.split()
    k = p,m,int(c)
    cols = rhs.split()
    require(k not in calls and cols[0]=='GCsV' and cols[2]==p, k)
    ok = list(map(int,cols[7:10]))
    err = list(map(int,cols[10:13]))
    require([x+y for x,y in zip(ok,err)] == list(map(int,cols[3:6])),k)
    calls[k] = sum(err), sum(err)+sum(ok[1:])
require(set(calls)==keys,'GCsV key set')
counts = records(HERE/'perchr_nrd_counts.csv', ',')
require(len(counts)==88,'per-chromosome count rows')
for r in counts:
    k = r['individual'],r['treatment'],int(r['chr'])
    keys.remove(k)
    n,d = calls[k]
    require((n,d)==(int(r['nrd_numerator']),int(r['nrd_denominator'])) and
            f'{100*n/d:.4f}'==r['nrd_pct'],k)

def nrd(p,m,omit=0):
    n,d = [sum(calls[p,m,c][j] for c in chroms if c!=omit) for j in (0,1)]
    if not omit:
        r, = [z for z in records(ROOT/'R2.1/data/all10/common_nrd.tsv')
              if (z['person'],z['state'])==(p,m)]
        for prefix in ('original_', ''):
            require((n,d)==(int(r[prefix+'errors']),int(r[prefix+'denom'])),(p,m,prefix))
    return 100*n/d

s4 = printed('S4')
require(len(s4)==2,'S4 rows')
for p in people:
    a,b = [nrd(p,m) for m in methods]
    obs = a-b
    pseudo = [22*obs - 21*(nrd(p,methods[0],c)-nrd(p,methods[1],c)) for c in chroms]
    center = sum(pseudo)/22
    se = math.sqrt(sum((v-center)**2 for v in pseudo)/(22*21))
    row, = [x for x in s4 if x[0]==p]
    nums = row[1:-1] + row[-1].split(' to ')
    calc = a,b,obs,center,se,center-2.080*se,center+2.080*se
    require([float(v.replace('−','-')) for v in nums] == [round(v,4) for v in calc], (row,calc))
    print(f'{p} bamRefine-5 minus Rescale-5 (pp): observed {obs:+.4f}, centre {center:+.4f}, '
          f'SE {se:.4f}, 95% CI {calc[-2]:+.4f} to {calc[-1]:+.4f}')

depths = records(HERE/'titration_depth.tsv')
depth = {r['dataset']:float(r['depth']) for r in depths}
require(len(depths)==len(depth)==24, 'titration depth inputs')
s10 = printed('S10')
require(len(s10)==10,'S10 rows')
seen = set()
for p,lib,states,x in s10:
    require(lib.lower() in ('full-udg','non-udg'),lib)
    for method in states.replace(' and ', ', ').split(', '):
        state = method.lower().replace('-','').replace('uncorrected','raw').replace('rescale12','rescaled')
        k = '_'.join((p,lib.lower()=='full-udg' and 'fu' or 'nu',state))
        require(k not in seen and round(depth[k],3)==float(x),(k,x))
        seen.add(k)
require(seen==set(depth),'S10 state coverage')
sources = records(ROOT/'R2.2/data/sources.tsv')
require(len(sources)==4 and len({r['source'] for r in sources})==4,'raw source rows')
for r in sources:
    require(float(r['depth'])==depth[r['source']+'_raw'],r['source'])
expected = {k+'__cfull__r01' for k in depth}
for k,v in depth.items():
    for col in ('0.01','0.02','0.04','0.06','0.08','0.1','0.2'):
        if float(col)<=v:
            expected.update(f'{k}__c{col}__r{j:02d}' for j in range(1,11))
points = [r['iid'] for r in records(ROOT/'R2.7/titration.tsv')]
require(len(points)==len(expected) and set(points)==expected,'PCA depth/replicate coverage')
print(f'PASS: S4 (88 chromosome count records, two intervals); S10 (24 depth values, '
      f'10 grouped rows, {len(points)} PCA point IDs).')
