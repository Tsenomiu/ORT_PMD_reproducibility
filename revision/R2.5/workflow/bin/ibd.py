"""R2.5: reuse the original R2.2 v62 ancIBD 0.7 chromosome driver."""
import argparse, csv, hashlib, json, os, subprocess as sp, tempfile
from concurrent.futures import ThreadPoolExecutor
from importlib.metadata import version
from pathlib import Path

for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS',
            'BLIS_NUM_THREADS','NUMBA_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[var] = '1'
os.environ.update(PYTHONDONTWRITEBYTECODE='1',
                  MPLCONFIGDIR=str(Path.cwd()/'.mpl'), XDG_CACHE_HOME=str(Path.cwd()/'.cache'))
import h5py
import numpy as np

ROOT = Path(os.environ['ORT_INPUT_ROOT']).resolve()
BASE = ROOT/'ancIBD'
RES = BASE/'resources'
OLD = BASE/'controls'
RESOURCE_SHA = '358187c97cfa39d108bc1e7766a469f09009db1c39f739f422bfa1919456b1eb'
ANC = os.environ.get('ANCIBD_EXECUTABLE', 'ancIBD-run')
BC = os.environ.get('BCFTOOLS_EXECUTABLE', 'bcftools')
IDX = ('ORT15','ORT16')
IDS, PAIRS = [], []
BASELINE = ('ORT15_fu_raw','ORT16_fu_raw')

def check(test, msg):
    if not test:
        raise ValueError(msg)

def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1048576),b''):
            h.update(chunk)
    return h.hexdigest()

def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f,delimiter='\t')

def write(path, data):
    with path.open('x') as f:
        w = csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(data)

def bc(*args):
    return sp.check_output([BC,*args],text=True).strip()

def audit(h5, marker, af, mapfile, c, n):
    mp = np.loadtxt(mapfile,ndmin=2)
    marks = np.loadtxt(marker,dtype=np.int64,ndmin=2)
    freq = list(rows(af))
    check(len(mp)==len(marks)==len(freq)==n and np.all(marks[:,0]==c), f'panel count chr{c}')
    check(all(int(r['chr'])==c for r in freq), 'AF contig')
    with h5py.File(h5,'r') as h:
        v=h['variants']
        p=v['POS'][:]
        m=v['MAP'][:]
        check(list(h['samples'][:].astype(str))==IDS,'HDF5 sample order')
        check(np.all(v['CHROM'][:].astype(str)==str(c)), 'wrong chromosome')
        check(np.all(np.diff(p.astype(np.int64))>0) and np.array_equal(p,marks[:,1])
              and np.array_equal(p,mp[:,0]) and np.array_equal(p,[int(r['pos']) for r in freq]),
              f'position loss or change chr{c}')
        for key in ('REF','ALT'):
            a=v[key][:].astype(str).reshape(n,-1)
            check(np.array_equal(a[:,0],[r[key.lower()] for r in freq]), f'{key} mismatch chr{c}')
        check(np.allclose(m,mp[:,1],rtol=0,atol=1e-6) and np.all(np.diff(m)>=-1e-7)
              and -.02<m.min()<m.max()<4., 'genetic map (M)')
        check(np.allclose(v['AF_ALL'][:],[float(r['af']) for r in freq],rtol=0,atol=1e-7),
              'reference AF')
        gt=h['calldata/GT'][:]
        gp=h['calldata/GP'][:]
        check(gt.shape==(n,len(IDS),2) and np.all((gt==0)|(gt==1)), 'invalid GT')
        check(gp.shape==(n,len(IDS),3) and np.all((gp>=0)&(gp<=1))
              and np.all(np.abs(gp.sum(axis=2)-1)<=.0011), 'invalid GP')
    return dict(chromosome=c,expected=n,observed=len(p),lost=n-len(p),samples=len(IDS),
                phased_GT_GP='PASS',REF_ALT_map_AF='PASS',map_span_cM=100*float(mp[-1,1]-mp[0,1]))

def chromosome(c, out, src, ref):
    info=ref['chromosomes'][str(c)]
    marker,af,mp=[Path(info[s+'_path']) for s in ('marker','af','map_positions')]
    for s,path in zip(('marker','af','map_positions'),(marker,af,mp)):
        check(sha(path)==info[s+'_sha256'],f'changed {path}')
    n=info['exact_join_markers']
    with tempfile.TemporaryDirectory(prefix=f'chr{c}_',dir='.') as tmp:
        tmp=Path(tmp).absolute()
        inputs=[]
        for iid,path in src.items():
            raw=tmp/'raw.bcf'
            dest=tmp/(iid+'.bcf')
            name=tmp/'name'
            name.write_text(iid+'\n')
            # One contiguous read per chromosome; filter to the same target positions as -R.
            bc('view','-r',str(c),'-T',marker,'-Ob','-o',raw,path)
            bc('reheader','-s',name,'-o',dest,raw)
            raw.unlink()
            bc('index',dest)
            check(int(bc('index','-n',dest))==n, f'{iid} chr{c} marker loss or excess')
            inputs.append(dest)
        cohort=tmp/'merged.bcf'
        bc('merge','-m','none','-Ob','-o',cohort,*inputs)
        bc('index',cohort)
        check(int(bc('index','-n',cohort))==n, f'chr{c} merged count')
        calls=bc('query','-f','[%GT\\n]',cohort).splitlines()
        check(len(calls)==n*len(IDS) and set(calls)<={'0|0','0|1','1|0','1|1'}, 'unphased GT')
        del calls
        with (out/f'ch{c}.log').open('x') as log:
            sp.run([ANC,'--vcf',cohort,'--ch',str(c),'--marker_path',marker,'--map_path',ref['map_output'],
                    '--af_path',af,'--af_column','variants/AF_ALL','--iid',out/'iids.txt',
                    '--pair',out/'pairs.txt','--out',out,'--prefix','p','--min','8',
                    '--ibd-in','1','--ibd-out','10','-v'],stdout=log,stderr=sp.STDOUT,check=True)
        qc=audit(out/f'p.ch{c}.h5',marker,af,mp,c,n)
        for r in rows(out/f'p.ch{c}.tsv'):
            check(int(r['ch'])==c and (r['iid1'],r['iid2']) in PAIRS,'unexpected pair/chromosome')
        print('ancIBD PASS',qc,flush=True)
        return qc

def select(rs, pairs):
    G={p:[] for p in pairs}
    for r in rs:
        pair=r['iid1'],r['iid2']
        if pair not in G:
            continue
        length=100*float(r['lengthM'])
        check(length>0 and 1<=int(r['ch'])<=22,'invalid segment')
        density=int(float(r['length']))/length
        if length>12 and density>220:
            G[pair].append(dict(iid1=pair[0],iid2=pair[1],ch=int(r['ch']),start_cM=100*float(r['StartM']),
                                 end_cM=100*float(r['EndM']),length_cM=length,SNP_per_cM=density,
                                 start_bp=int(r['StartBP']),end_bp=int(r['EndBP'])))
    return G

def total(segs):
    return sum(s['length_cM'] for s in segs)

def spans(segs):
    # Union only for interval overlap; native calls, counts and summed lengths remain unmerged.
    pieces=[]
    for c,a,b in sorted((s['ch'],s['start_cM'],s['end_cM']) for s in segs):
        check(a<b, 'nonpositive interval')
        if pieces and pieces[-1][0]==c and pieces[-1][2]>=a:
            pieces[-1][2]=max(b,pieces[-1][2])
        else:
            pieces.append([c,a,b])
    return pieces
