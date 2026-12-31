"""Portable shared-key and concordance driver. Needs external phased / imputed VCFs."""
import argparse,csv,gzip,os,runpy,subprocess as sp,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
CTRL=ROOT.parent/'R2.2'
CH=range(1,23)
DUP={8:(89329148,'G\tA'),12:(8400000,'T\tG'),14:(21649957,'C\tT'),17:(1144632,'C\tT')}
IDS = ('ORT15', 'ORT16')
STATES = ('raw', 'trim5', 'trim10', 'trim3p5', 'trim3p10', 'bamrefine5', 'rescale5',
          'rescale10', 'rescaled', 'bamrefine10')
TRIMS = ('trim3p10', 'trim5')
CONTROLS = ('bamrefine5', 'rescale5')
LABELS = ('RR_match', 'RA_match', 'AA_match', 'RR_error', 'RA_error', 'AA_error')
BINS = '0 0.001 0.01 0.02 0.05 0.1 0.2 0.3 0.4 0.5'
def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def gcsv(path, person, n):
    with gzip.open(path, 'rt') as h:
        row, = [x.split() for x in h if x.startswith('GCsV ')]
    require(row[:3] == ['GCsV', '0', person] and int(row[6]) == 0, path)
    x = tuple(map(int, row[7:13]))
    require(len(x) == 6 and min(x) >= 0 and sum(x) == n, path)
    require([x[i] + x[i+3] for i in range(3)] == list(map(int, row[3:6])), path)
    return x


def nrd(x):
    num, den = sum(x[3:]), sum(x) - x[0]
    require(0 <= num <= den and den > 0, x)
    return num, den, 100.0*num/den



def rows(p):
    with p.open() as h: return list(csv.DictReader(h,delimiter='\t'))

def out_to(path,*cmd):
    with path.open('xb') as f: sp.run(cmd,stdout=f,check=True)

def sample(path,person):
    require(sp.check_output(['bcftools','query','-l',path],text=True).splitlines()==[person],path)

def audit(panel,c):
    for x in rows(ROOT/'data'/'panel_phase.tsv'):
        if int(x['chr'])!=c: continue
        pos=x['pos']
        sig=[]
        for line in sp.check_output(['tabix',panel,f'{c}:{pos}-{pos}'],text=True).splitlines():
            v=line.split('\t')
            if v[3:5]!=[x['ref'],x['alt']]: continue
            af,=[t[3:] for t in v[7].split(';') if t.startswith('AF=')]
            require(v[8]=='GT' and len(v)==2513 and all(g in ('0|0','0|1','1|0','1|1') for g in v[9:]),pos)
            sig.append((af,v[9:]))
        require(len(sig)==2 and sig[0][0]==sig[1][0] and float(sig[0][0])==float(x['AF']),pos)
        pairs=list(zip(sig[0][1],sig[1][1]))
        require(all(a.count('1')==b.count('1') for a,b in pairs) and
                sum(a!=b for a,b in pairs)==int(x['phase_only_changes']),pos)

def shared_index(i,j):
    # Keep common0..17 as used by R2.2, append three new targets per person.
    return 9*i+j if j<9 else 18+3*i+(j-9)

def panel(inputs,exe,folder,elig):
    stride=2+len(STATES)
    markers={(r['person'],r['state'],int(r['chr'])):r for r in rows(ROOT/'data/all10/marker_keys.tsv')}
    src=[inputs/'panel.vcf.gz']+[inputs/f'{p}_{s}.vcf.gz' for p in IDS for s in ('fu_raw',)+STATES]
    for f in src[1:]: sample(f,f.name.split('_')[0])
    for c in CH:
        audit(src[0],c)
        dest=folder/str(c); dest.mkdir()
        with tempfile.TemporaryDirectory(dir=folder) as stage:
            d=Path(stage)
            for j,f in enumerate(src):
                cmd=(['bcftools','view','-G','-I','--no-version','-r',str(c),f] if not j else ['tabix','-h',f,str(c)])
                out_to(d/f'raw{j}.vcf',*cmd)
            sp.run([exe,str(c)],cwd=d,check=True)
            stats=[list(map(int,line.split())) for line in (d/'stats.tsv').read_text().splitlines()]
            require(len(stats)==2,c)
            datasets=[list(map(int,line.split())) for line in (d/'datasets.tsv').read_text().splitlines()]
            require(len(datasets)==len(src),c)
            for i,p in enumerate(IDS):
                e=elig[p,c]
                require(stats[i]==[i,int(e['union_all']),0,0,int(e['shared_repeated_keys']),
                                   int(e['shared_unique']),int(e['eligible'])],(c,stats[i]))
                for j in range(stride):
                    if j>=9:
                        r=markers[p,STATES[j-2],c]
                        k=i*(stride-1)+j
                        require(datasets[k]==[k,int(r['rows']),int(r['unique']),int(r['duplicates'])],(p,c,k))
                    f=dest/f'common{shared_index(i,j)}.vcf.gz'
                    out_to(f,'bgzip','-c',d/f'common{stride*i+j}.vcf')
                    sp.run(['tabix','-p','vcf',f],check=True)
                    require(int(sp.check_output(['bcftools','index','-n',f]))==stats[i][5],f)
            for line in (d/'exceptions.tsv').read_text().splitlines():
                v=line.split('\t')
                require(not v[-1] and int(v[5])==2 and int(v[1]) in
                        {int(z['pos']) for z in rows(ROOT/'data/panel_phase.tsv') if int(z['chr'])==c},v[:5])

def control(src,exe,dest,keyfile,n,c):
    pos,key=DUP.get(c,(0,'-'))
    with dest.open('xb') as out:
        with sp.Popen(['tabix','-h',src,str(c)],stdout=sp.PIPE) as t:
            with sp.Popen([exe,str(c),keyfile,str(n),str(pos),key],stdin=t.stdout,stdout=sp.PIPE) as f:
                t.stdout.close()
                sp.run(['bgzip','-c'],stdin=f.stdout,stdout=out,check=True)
                f.stdout.close()
                require(f.wait()==0,'key mismatch')
            require(t.wait()==0,'tabix failed')
    sp.run(['tabix','-p','vcf',dest],check=True)
    require(int(sp.check_output(['bcftools','index','-n',dest]))==n,dest)

def concord(person,triples,folder,expected):
    folder.mkdir()
    job=folder/'list.txt'
    job.write_text(''.join(' '.join(map(str,r))+'\n' for r in triples))
    out_to(folder/'driver.log','GLIMPSE2_concordance','--input',job,'--gt-val','--af-tag','AF',
           '--bins',*BINS.split(),'--thread','1','--output',folder/'conc')
    obs=gcsv(folder/'conc.error.spl.txt.gz',person,int(expected['eligible']))
    require(obs==tuple(int(expected[k]) for k in LABELS),('count discrepancy',person,folder))
    print(person,folder.name, *nrd(obs),flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('arm',choices=['native','depth','thin'])
    ap.add_argument('inputs',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('exe',type=Path,help='compiled common (native), check (depth) or thin_keys (thin)')
    ap.add_argument('--shared',type=Path,help='shared directory from earlier native run')
    ap.add_argument('--draw',choices=['r01','r02','r03'])
    ap.add_argument('--matched-trim',action='store_true',
                    help='depth only: check trim3p10 and trim5 by chromosome for Table S12B')
    args=ap.parse_args()
    if args.matched_trim and (args.arm!='depth' or not args.draw or not args.shared):
        ap.error('--matched-trim requires depth, --shared and --draw')
    os.umask(0o077)
    inputs=args.inputs.resolve(strict=True); out=args.out.absolute(); exe=args.exe.resolve(strict=True)
    require(not any(x.isspace() for x in str(out)),'GLIMPSE: avoid whitespace in output path')
    e={(r['person'],int(r['chr'])):r for r in rows(ROOT/'data/common_eligibility.tsv')}
    native=args.arm=='native'; thin=args.arm=='thin'
    out.mkdir(parents=True,exist_ok=False)
    if native:
        shared=out/'shared'
        shared.mkdir()
        panel(inputs,exe,shared,e)
        chrom=rows(ROOT/'data/all10/chromosomes.tsv')
        states=STATES
    else:
        require(args.draw and args.shared,'supply --shared and --draw')
        shared=args.shared.resolve(strict=True)
        require(not any(x.isspace() for x in str(shared)),'GLIMPSE: avoid whitespace in shared path')
        tables=CTRL/'data'/args.arm/args.draw
        if thin:
            chrom=rows(tables/'thin_chromosomes.tsv')
            states=('raw',)
        elif args.matched_trim:
            chrom=[dict(r,chr=r['chrom']) for r in rows(CTRL/'data/matched_trim/chromosomes.tsv')
                   if r['draw']==args.draw]
            states=TRIMS
            require(len(chrom)==len(IDS)*len(states)*len(CH),'unexpected S12B row count')
        else:
            full=rows(tables/'depth_nrd.tsv')
            states=('raw','trim5','rescale5','bamrefine5')
    for person in IDS:
        def site(c,j): return shared/str(c)/f'common{shared_index(IDS.index(person),j)}.vcf.gz'
        if not native:
            stem=person+('_nu_thin5_' if thin else '_fu_matched_')+args.draw
            src=inputs/(stem+'.imputed.allchr.vcf.gz')
            sample(src,person)
            for c in CH:
                control(src,exe,out/f'{person}.{c}.vcf.gz',site(c,0),int(e[person,c]['shared_unique']),c)
        for state in states:
            triples=[]
            for c in CH:
                a=site(c,1) if native or thin else out/f'{person}.{c}.vcf.gz'
                b=out/f'{person}.{c}.vcf.gz' if thin else site(c,2+STATES.index(state))
                triples.append((c,site(c,0),a,b))
            tag=person+'_'+('thin' if thin else state)
            if native or thin or args.matched_trim:
                for t in triples:
                    ref,=[r for r in chrom if r['person']==person and int(r['chr'])==t[0] and
                          (thin or r['state']==state)]
                    concord(person,[t],out/f'{tag}_{t[0]}',ref)
            else:
                ref,=[r for r in full if r['person']==person and r['state']==state]
                concord(person,triples,out/tag,ref)
    if native:
        runpy.run_path(str(ROOT/'verify.py'),run_name='__main__')
    print('PASS: all six genotype cells recovered for every comparison.')
if __name__=='__main__': main()
