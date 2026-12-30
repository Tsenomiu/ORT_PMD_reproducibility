"""Portable version of study drawing and marker-counting steps. External data required."""
import argparse, csv, json, os, subprocess as sp, hashlib
from pathlib import Path
SAM='samtools'
BCF='bcftools'
C=range(1,23)
D=Path(__file__).resolve().parent.parent/'data'

def require(condition,msg):
    if not condition: raise ValueError(msg)
check=require
def capture(*args): return sp.check_output(args,text=True)
def run(*args): sp.run(args,check=True)
def sha(file):
    with open(file,'rb') as h: return hashlib.file_digest(h,'sha256').hexdigest()
def verify(path,h): check(sha(path)==h,('checksum',path))
def read(file):
    with file.open() as f: return list(csv.DictReader(f,delimiter='\t'))

def indexed_counts(bam):
    rows=[x.split('\t') for x in capture(SAM,'idxstats',bam).splitlines()]
    return sum(int(x[2]) for x in rows),sum(int(x[3]) for x in rows)
def measure(p,base):
    run(SAM,'quickcheck','-v',p)
    cov=capture(SAM,'coverage',p)
    (base/'coverage.tsv').write_text(cov)
    rows=[x.split('\t') for x in cov.splitlines() if x.split('\t')[0] in {str(i) for i in C}]
    require([x[0] for x in rows]==list(map(str,C)), 'autosome mismatch')
    # Reproduce S10 by construction, including the end-minus-start weights.
    weights=[int(x[2])-int(x[1]) for x in rows]
    require(all(w>0 for w in weights) and all(float(x[6])>0 for x in rows),'invalid coverage')
    dp=sum(float(x[6])*w for x,w in zip(rows,weights))/sum(weights)
    m,u=indexed_counts(p)
    return {'depth':float('%.6f'%dp),'mapped':m,'unmapped':u,'sha256':sha(p),'index_sha256':sha(str(p)+'.bai')}
def targets(ch, info):
    for key in ('marker','af'):
        verify(info[key+'_path'],info[key+'_sha256'])
    with open(info['marker_path']) as f:
        keys = [tuple(line.split()) for line in f]
    with open(info['af_path']) as f:
        af = list(csv.DictReader(f,delimiter='\t'))
    check(keys == [(r['chr'],r['pos']) for r in af], ch)
    alleles = {int(r['pos']):r['ref'] for r in af}
    check(len(alleles)==len(af)==info['exact_join_markers'] and
          all(c==ch for c,p in keys) and list(alleles)==sorted(alleles),ch)
    return alleles


def count(name, bam, ch, info, refs, out):
    tag = name+'.chr'+ch
    cmd = [BCF,'mpileup','-f',str(REF),'--ignore-RG','-I','-E','-a','FORMAT/DP',
           '-T',info['marker_path'],'-r',ch,'-q','30','-Q','20','-d','250',
           '--threads','0','-Ov',str(bam)]
    last = emitted = covered = three = bases = 0
    with (out/'logs'/(tag+'.log')).open('x') as log:
        print(' '.join(cmd),file=log,flush=True)
        with sp.Popen(cmd,stdout=sp.PIPE,stderr=log,text=True) as proc:
            try:
                for line in proc.stdout:
                    if line.startswith('#'):
                        continue
                    c, pos, _, ref, _, _, _, _, fmt, value = line.rstrip().split('\t')
                    p = int(pos)
                    check(c==ch and p>last and refs.get(p)==ref, (tag,c,p,ref))
                    last = p
                    dp = int(value.split(':')[fmt.split(':').index('DP')])
                    check(0<=dp<=250,(tag,p,dp))
                    emitted += 1
                    bases += dp
                    covered += int(dp>=1)
                    three += int(dp>=3)
            except BaseException:
                proc.kill()
                raise
            check(proc.wait()==0,tag+' mpileup failed')
    check(0 < covered <= emitted <= len(refs),tag)
    return dict(dataset=name,chrom=ch,targets=len(refs),emitted=emitted,
                dp0=len(refs)-covered,dp_ge1=covered,dp_ge3=three,bases=bases)



def main():
    global REF
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('arm',choices=['depth','thin'])
    ap.add_argument('draw',choices=['r01','r02','r03'])
    ap.add_argument('person',choices=['ORT15','ORT16'])
    ap.add_argument('sources',type=Path,help='folder of original deduplicated .1.bam files')
    ap.add_argument('out',type=Path,help='new folder')
    ap.add_argument('--panel',type=Path,help='resource manifest in local coordinates; required for thinning')
    ap.add_argument('--reference',type=Path,help='hs37d5 FASTA; required for thinning')
    ap.add_argument('--plan',action='store_true',help='print sampling argument without opening BAMs or writing files')
    args=ap.parse_args()
    match=args.arm=='depth'
    stem=args.person+('_fu' if match else '_nu')
    name=stem+('_matched_' if match else '_thin5_')+args.draw
    sources={r['source']:r for r in read(D/'sources.tsv')}
    r,=[r for r in read(D/args.arm/args.draw/'draws.tsv') if r['individual']==args.person]
    src=args.sources/sources[stem]['path']
    if match:
        prob=float(sources[args.person+'_nu']['depth'])/float(sources[stem]['depth'])
    else:
        old={r['dataset']:int(r['bases']) for r in read(D/'depth/r01/marker_depth.tsv')}
        prob=old[stem+'_trim5']/old[stem+'_raw']
    frac=f'{prob:.12f}'
    require(frac==r['retained_probability'] and 0<prob<1,(name,prob))
    arg=r['seed']+frac[1:]
    out=args.out
    bam=out/(name+'.bam')
    print(name,'-s',arg)
    if args.plan: return
    require(capture(SAM,'--version').splitlines()[0]=='samtools 1.13','samtools 1.13 required')
    if not match:
        require(args.reference and args.panel and capture(BCF,'--version').splitlines()[0]=='bcftools 1.16','reference, manifest and bcftools 1.16 required')
        REF=args.reference
        verify(REF,'65add55817fc9a5de8221caf36e84bf8670f94bef9cff7889093692b271a765d')
        manifest=json.loads(args.panel.read_text())
        require(manifest['totals']['exact']==1100313 and len(manifest['chromosomes'])==22,'wrong panel')
    verify(src,sources[stem]['sha256'])
    verify(str(src)+'.bai',sources[stem]['index_sha256'])
    require(indexed_counts(src)[0]==int(sources[stem]['mapped']),'source count')
    run(SAM,'quickcheck','-v',src)
    out.mkdir(parents=True,exist_ok=False)
    run(SAM,'view','-b','-s',arg,'-o',bam,src)
    run(SAM,'index',bam)
    run(SAM,'quickcheck','-v',bam)
    require(indexed_counts(bam)==(int(r['mapped']),int(r['unmapped'])),'draw counts')
    require(abs(indexed_counts(bam)[0]/int(sources[stem]['mapped'])/prob-1)<=.01,'mapped fraction')
    require(int(capture(SAM,'view','-c','-f','1',bam))==0,'unexpected paired reads')
    if match:
        obs=measure(bam,out)['depth']
        require(obs==float(r['depth']),'autosomal depth')
    else:
        (out/'logs').mkdir()
        per_chr=[]
        for ch,info in sorted(manifest['chromosomes'].items(),key=lambda v:int(v[0])):
            per_chr.append(count(name,bam,ch,info,targets(ch,info),out))
        for key in ('targets','dp0','dp_ge1','dp_ge3','bases'):
            require(sum(t[key] for t in per_chr)==int(r[key]),key)
        obs=int(r['bases'])/1100313
    require(abs(obs/float(r['target_depth'])-1)<=.01,'draw outside 1%')
    print('PASS:',name,'depth',obs)
if __name__=='__main__': main()
