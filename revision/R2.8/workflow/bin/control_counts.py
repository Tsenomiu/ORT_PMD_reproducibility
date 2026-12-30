"""Four MiSeq controls: raw pairs -> whole collapsed molecules -> per-library markdup."""
import collections, csv, gzip, hashlib, json, os, pathlib, re, subprocess as sp, sys
import pysam
P = pathlib.Path
import shutil
AR, BWA, SAM = (shutil.which(k) for k in ('AdapterRemoval','bwa','samtools'))
if not all((AR, BWA, SAM)):
    raise RuntimeError('AdapterRemoval, bwa and samtools must be on PATH')
def check(ok, msg):
    if not ok:
        raise RuntimeError(msg)
def run(*args, output=None):
    if output:
        with open(output,'xb') as out:
            sp.run(args,stdout=out,check=True)
    else:
        sp.run(args,check=True)
def digest(path):
    with open(path,'rb') as f:
        h=hashlib.sha256()
        for block in iter(lambda:f.read(1048576),b''):
            h.update(block)
        return h.hexdigest()
def names(path, collapsed=False):
    with gzip.open(path,'rb') as f:
        while True:
            header=f.readline()
            if not header: return
            seq,plus,bq=f.readline().strip(),f.readline(),f.readline().strip()
            check(header.startswith(b'@') and plus.startswith(b'+') and len(seq)==len(bq)>0, 'Invalid FASTQ')
            if collapsed: check(len(seq)>=30,'Read below minimum')
            yield re.sub(b'/[12]$',b'',header.split()[0])
def inspect(path, historical=False):
    counts=collections.Counter()
    saved=collections.Counter()
    with pysam.AlignmentFile(str(path),'rb') as bam:
        check(bam.get_reference_length('1')==249250621 and 'hs37d5' in bam.references and 'NC_007605' in bam.references,'Not hs37d5')
        for a in bam.fetch(until_eof=True):
            if a.is_secondary or a.is_supplementary: continue
            check(not a.is_paired and not a.is_qcfail and not a.is_duplicate, 'Unexpected flag')
            counts['total']+=1
            if not historical: check(a.query_length>=30,'Short sequence in new BAM')
            if a.is_unmapped or (historical and a.query_length<30): continue
            ref=a.reference_name
            if ref in ('hs37d5','NC_007605'): group='decoy' if ref=='hs37d5' else 'ebv'
            elif ref.startswith('GL'): group='unplaced'
            elif ref in {'X','Y','MT'} or (ref.isdigit() and 1<=int(ref)<=22): group='canonical'
            else: raise RuntimeError('Unexpected contig')
            counts['mapped']+=1
            counts[group]+=1
            if a.mapping_quality>=30:
                counts['q30']+=1
                counts[group+'_q30']+=1
                saved[(a.get_forward_sequence(),a.reference_id,a.reference_start,a.is_reverse,a.cigarstring)]+=1
    for suffix in ('','_q30'):
        counts['human'+suffix]=counts['canonical'+suffix]+counts['unplaced'+suffix]
    return counts,saved
def one(s,reference):
    ident=s['id']
    r1,r2=s['reads']
    pre=ident+'_'+s['lane_id']+'_L001_R'
    check(all(P(path).name==pre+str(i)+'_001.fastq.gz' for i,path in enumerate([r1,r2],1)),'FASTQ ID mismatch')
    check(P(s['archive']).name==ident+'.sorted.bam','Archive mismatch')
    for path in [r1,r2,s['archive']]:
        h=digest(path)
        check(h==data['checksums'][P(path).name],'source checksum mismatch')
        hashes.append([path,h])
    pairs=0
    for left,right in zip(names(r1),names(r2),strict=True):
        check(left==right,'Mate ID mismatch')
        pairs+=1
    check(pairs==s['pairs'],'Unexpected pair count')
    hist,old=inspect(s['archive'],True)
    check(hist['q30']==s['archived_q30_l30'],'Archived control mismatch')
    run(AR,'--file1',r1,'--file2',r2,'--basename',ident,'--trimns','--trimqualities','--minlength','30','--minquality','25','--collapse','--gzip','--threads','2')
    reads=ident+'.collapsed.gz'
    n=sum(1 for _ in names(reads,True))
    check(0<n<=pairs,'Invalid collapsed count')
    run(BWA,'aln','-t','2','-l','16500','-n','0.01','-o','2',reference,reads,output=ident+'.sai')
    run(BWA,'samse',reference,ident+'.sai',reads,output=ident+'.sam')
    run(SAM,'view','-b','-o',ident+'.bam',ident+'.sam')
    run(SAM,'sort','-@','1','-o',ident+'.pos.bam',ident+'.bam')
    dedup=ident+'.dedup.bam'
    run(SAM,'markdup','-s','-r',ident+'.pos.bam',dedup)
    run(SAM,'quickcheck',ident+'.pos.bam',dedup)
    run(SAM,'index',dedup)
    before,prior=inspect(ident+'.pos.bam')
    after,kept=inspect(dedup)
    check(n==before['total'] and before['mapped']-after['mapped']==n-after['total'],'Dedup balance error')
    check(not (kept-prior),'Novel record in retained set')
    check(not (after-before),'Dedup count increased')
    canonical=[str(i) for i in range(1,23)]+['X','Y','MT']
    for threshold,suffix in [(0,''),(30,'_q30')]:
        def samcount(*chrom):
            return int(sp.check_output([SAM,'view','-c','-F','3844','-q',str(threshold),dedup,*chrom]))
        check(samcount(*canonical)==after['canonical'+suffix] and samcount('hs37d5','NC_007605')==after['decoy'+suffix]+after['ebv'+suffix], 'Reference recount failed')
        total=samcount()
        check(total==after['human'+suffix]+after['decoy'+suffix]+after['ebv'+suffix] and total==after['q30' if threshold else 'mapped'],'Count mismatch')
    check(int(sp.check_output([SAM,'view','-c','-f','1024',dedup]))==0,'Residual duplicate flags')
    run(SAM,'markdup','-s','-r',dedup,ident+'.check.bam')
    check(inspect(ident+'.check.bam')==(after,kept),'Second markdup removed records')
    result=dict(control=ident, sample=s['lane_id'],pairs=pairs,collapsed=n,
                pre_mapped=before['mapped'],pre_q30=before['q30'],pre_human_q30=before['human_q30'],
                removed=before['mapped']-after['mapped'],removed_human_q30=before['human_q30']-after['human_q30'])
    for k in ['total','mapped','human','canonical','unplaced','decoy','ebv','q30','human_q30','canonical_q30','unplaced_q30','decoy_q30','ebv_q30']:
        result['post_'+k]=after[k]
    result.update(archive_q30_len30=hist['q30'],new_pre_vs_archive=sum((prior-old).values()),new_post_vs_archive=sum((kept-old).values()))
    hashes.append([dedup,digest(dedup)])
    print(ident,'counts verified',flush=True)
    return result

data=json.loads(P(sys.argv[1]).read_text())
rows=data['controls']
check([(r['id'],r['lane_id']) for r in rows]==[('NC_1st_extract_PCR10','S176'),('NC_fu_a_PCR10','S184'),('NC_fu_b_PCR10','S40'),('NC_fu_c_PCR11','S68')],'Expected four controls')
check(len({os.path.realpath(f) for r in rows for f in r['reads']})==8,'Repeated FASTQ')
ref=data['reference']
hashes=[[f,digest(f)] for f in (AR,BWA,SAM,ref+'.ann',ref+'.amb')]
for path,h in hashes: check(h==data['checksums'][P(path).name], 'Executable or reference metadata differ')
versions=[sp.run(cmd,stdout=sp.PIPE,stderr=sp.STDOUT,text=True,errors="replace").stdout.strip().splitlines() for cmd in [[AR,'--version'],[BWA],[SAM,'--version']]]
software=[versions[0][0],versions[1][1],versions[2][0],'pysam '+pysam.__version__]
check(all(v in value for v,value in zip(['2.2.2','0.7.17-r1188','1.7','0.24.0'],software)),'software versions differ')
out=[one(row,ref) for row in rows]
P('counts').mkdir()
with open('counts/control_counts.tsv','x') as f:
    w=csv.DictWriter(f,fieldnames=out[0].keys(),delimiter='\t',lineterminator='\n')
    w.writeheader()
    w.writerows(out)
P('counts/versions.txt').write_text('\n'.join(software)+'\n')
P('counts/provenance.sha256').write_text(''.join(h+'  '+name+'\n' for name,h in hashes))
P('counts/SHA256SUMS').write_text(''.join(digest('counts/'+name)+'  '+name+'\n' for name in ['control_counts.tsv','versions.txt','provenance.sha256']))
