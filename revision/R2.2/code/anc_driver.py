"""Serial portable entry point for the two ancIBD 0.7 sensitivity panels. External inputs required."""
import argparse, csv, hashlib, json, os, subprocess as sp, tempfile
from importlib.metadata import version
from pathlib import Path
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS',
            'BLIS_NUM_THREADS','NUMBA_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[var]='1'
ANC='ancIBD-run'
BC='bcftools'

def check(test, msg):
    if not test:
        raise ValueError(msg)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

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

def main():
    global IDS,PAIRS,h5py,np
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('arm',choices=['depth','thin'])
    parser.add_argument('draw',choices=['r01','r02','r03'])
    parser.add_argument('vcfs',type=Path,help='TSV columns iid,source_vcf')
    parser.add_argument('resources',type=Path,help='local resource manifest')
    parser.add_argument('out',type=Path)
    args=parser.parse_args()
    import h5py
    import numpy as np
    check(version('ancIBD')=='0.7' and bc('--version').splitlines()[0]=='bcftools 1.16','version mismatch')
    resources=json.loads(args.resources.read_text())
    check(sha(Path(resources['map_output']))==resources['map_output_sha256'],'map mismatch')
    depth=args.arm=='depth'
    states=([f'fu_matched_{args.draw}','nu_raw','nu_trim5','nu_rescale5','nu_bamrefine5'] if depth else
            ['fu_raw',f'nu_thin5_{args.draw}'])
    IDS=[p+'_'+t for p in ('ORT15','ORT16') for t in states]
    src={r['iid']:Path(r['source_vcf']).resolve(strict=True) for r in rows(args.vcfs)}
    check(list(src)==IDS and len(set(src.values()))==len(IDS),'VCF order or duplication')
    for iid,vcf in src.items(): check(bc('query','-l',vcf)==iid.split('_')[0],iid)
    path=Path(__file__).resolve().parent.parent/'data'/args.arm/args.draw
    PAIRS=[(r['iid1'],r['iid2']) for r in rows(path/(args.arm+'_comparisons.tsv'))]
    out=args.out.absolute()
    check(all(ch.isalnum() or ch in '/._-' for ch in str(out)),'ancIBD requires simple output path')
    out.mkdir(parents=True,exist_ok=False)
    (out/'iids.txt').write_text(''.join(i+'\n' for i in IDS))
    (out/'pairs.txt').write_text(''.join(a+' '+b+'\n' for a,b in PAIRS))
    qc=[chromosome(c,out,src,resources) for c in [22]+list(range(1,22))]
    qc.sort(key=lambda x:x['chromosome'])
    check(sum(r['observed'] for r in qc)==1100313,'marker loss')
    check(abs(sum(r['map_span_cM'] for r in qc)-3538.8511)<.001,'span mismatch')
    write(out/'panel_qc.tsv',qc)
    sets=select((r for c in range(1,23) for r in rows(out/f'p.ch{c}.tsv')),PAIRS)
    records=[r for k in PAIRS for r in sets[k]]
    file='matched_strict_segments.tsv' if depth else 'thin_strict_segments.tsv'
    write(out/file,records)
    def key(r): return (r['iid1'],r['iid2'],int(r['ch']),int(r['start_bp']),int(r['end_bp']))
    archived=sorted(rows(path/file),key=key)
    check(len(archived)==len(records),'segment count')
    for a,b in zip(archived,sorted(records,key=key)):
        check(key(a)==key(b) and all(abs(float(a[j])-float(b[j]))<1e-6 for j in ('length_cM','start_cM','end_cM')),key(a))
    print('PASS: reproduced',len(records),'strict IBD segments')
if __name__=='__main__': main()
