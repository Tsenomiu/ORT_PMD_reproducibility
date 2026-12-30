"""Native full/full sentinel, six 3-prime queries and seven original-depth controls."""
import os, json, sys, shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from importlib.metadata import version
import ibd as b
from ibd import check, sha, write, rows, spans, total

DIRECTIONS = ('fu_nu','nu_fu','nu_nu')
NEW = ('trim3p5','trim3p10')
ARCHIVE = ('raw','trim5')

def pair(d, state):
    return tuple(sample+('_fu_raw' if lib=='fu' else '_nu_'+state)
                 for sample,lib in zip(b.IDX,d.split('_')))

def measure(ref, q):
    a, z = spans(ref), spans(q)
    x = sum(e-s for _,s,e in a)
    y = sum(e-s for _,s,e in z)
    h = sum(max(0, min(v,w)-max(t,u)) for c,t,v in a for k,u,w in z if c==k)
    union=x+y-h
    check(0<=h<=min(x,y)+1e-6 and abs(x-total(ref))<.0001 and abs(y-total(q))<.0001,
          'overlapping calls or bad endpoints')
    return dict(n=len(q),sum_cM=total(q),shared_cM=h,ref_only_cM=x-h,query_only_cM=y-h,
                recovery_pct=100*h/x if x else 'NA',jaccard_pct=100*h/union if union else 'NA',
                spans_multiple_ref=sum(sum(k==c and t<w and u<v for c,t,v in a)>1 for k,u,w in z))

def control(ledger):
    anchors={(a,c):(n,s,h) for a,c,n,s,h in ledger['anchors']}
    check(set(anchors)=={b.BASELINE}|{pair(d,t) for d in DIRECTIONS for t in ARCHIVE},'bad design')
    old=b.select(rows(b.OLD/'native_summary_0/ch_all.tsv'),anchors)
    table={(r['iid1'],r['iid2']):r for r in rows(b.OLD/'CROSS64_PAIR_SUMMARY.tsv')}
    for p,(n,s,h) in anchors.items():
        row=table[p]
        check(len(old[p])==int(row['density220_n_gt12'])==n and abs(total(old[p])-s)<1e-4
              and abs(float(row['density220_sum_gt12_cM'])-s)<1e-4
              and abs(measure(old[b.BASELINE],old[p])['shared_cM']-h)<1e-4, 'archive: '+str(p))
    return old

def sources(ledger,review):
    src,meta={},[]
    for name in b.IDX:
        full=name+'_fu_raw'
        src[full]=b.ROOT/'GLIMPSE/imp_out'/(name+'_fu.1.imputed.allchr.vcf.gz')
        for state in NEW:
            src[name+'_nu_'+state]=b.ROOT/'imputation'/(
                name+'_nu.1.'+state+'.imputed.allchr.vcf.gz')
    check(len({p.resolve(strict=True) for p in src.values()})==6,'duplicate source')
    for iid,p in src.items():
        idx=next((Path(str(p)+ext) for ext in ('.tbi','.csi') if Path(str(p)+ext).is_file()),None)
        check(idx is not None and b.bc('query','-l',p)==iid.split('_')[0], 'VCF identity or index '+iid)
        check(set(r.split()[0] for r in b.bc('index','-s',p).splitlines())==set(map(str,range(1,23))),
              'autosome list '+iid)
        h=sha(p)
        hi=sha(idx)
        check(h==ledger['sha256'][str(p)] and hi==ledger['sha256'][str(idx)],'source hash '+iid)
        meta.append(dict(iid=iid,path=str(p),size=p.stat().st_size,sha256=h,index=str(idx),index_sha256=hi))
    write(review/'sources.tsv',meta)
    return src

def main():
    os.umask(0o077)
    check(shutil.disk_usage('.').free>32*1024**3, 'insufficient workspace')
    out,review=Path('ibd').absolute(),Path('review')
    out.mkdir(mode=0o700)
    review.mkdir(mode=0o700)
    ledger=json.loads(Path(sys.argv[1]).read_text())
    check(version('ancIBD')=='0.7' and b.bc('--version').splitlines()[0]=='bcftools 1.16','versions')
    path=Path(__file__).resolve().parents[1]/'resource.template.json'
    check(sha(path)==b.RESOURCE_SHA,'resource template')
    panel=json.loads(path.read_text().replace('${ROOT}',json.dumps(str(b.ROOT))[1:-1]))
    check(panel['original_manifest_sha256']==ledger['resource_sha256'],'original reference manifest')
    check(sha(Path(panel['map_output']))==panel['map_output_sha256'],'map')
    orig=json.loads((b.OLD/'POSTHOC_QC.json').read_text())
    check(orig['status']=='PASS' and orig['resource_manifest_sha256']==ledger['resource_sha256'],'baseline QC')
    old=control(ledger)
    src=sources(ledger,review)
    b.IDS=list(src)
    design={pair(d,t):(d,t) for d in DIRECTIONS for t in NEW}
    b.PAIRS=[b.BASELINE]+list(design)
    check(len(design)==6 and all(a in src and c in src for a,c in b.PAIRS),'pair mismatch')
    (out/'iids.txt').write_text(''.join(i+'\n' for i in src))
    (out/'pairs.txt').write_text(''.join(a+' '+c+'\n' for a,c in b.PAIRS))
    print('Controls, inputs and versions passed. Pilot chromosome 22.',flush=True)
    qc=[b.chromosome(22,out,src,panel)]
    with ThreadPoolExecutor(max_workers=3) as pool:
        qc.extend(pool.map(lambda c:b.chromosome(c,out,src,panel),range(1,22)))
    qc.sort(key=lambda r:r['chromosome'])
    write(review/'panel_qc.tsv',qc)
    n=sum(r['observed'] for r in qc)
    span=sum(r['map_span_cM'] for r in qc)
    check([r['chromosome'] for r in qc]==list(range(1,23)) and n==1100313
          and abs(span-3538.8511)<.001,'incomplete marker or map coverage')
    raw=[r for c in range(1,23) for r in rows(out/f'p.ch{c}.tsv')]
    check({(r['iid1'],r['iid2']) for r in raw}==set(b.PAIRS),'missing pair output')
    calls=b.select(raw,b.PAIRS)
    ref=old[b.BASELINE]
    check(len(calls[b.BASELINE])==len(ref)==43 and
          abs(measure(ref,calls[b.BASELINE])['shared_cM']-total(ref))<1e-4
          and abs(total(calls[b.BASELINE])-total(ref))<1e-4,'control reproduction')
    summary,chroms,contrasts=[],[],[]
    for d in DIRECTIONS:
        metrics={}
        for state in ARCHIVE+NEW:
            p=pair(d,state)
            q=old[p] if state in ARCHIVE else calls[p]
            info=dict(direction=d,state=state,iid1=p[0],iid2=p[1])
            metrics[state]=measure(ref,q)
            summary.append(dict(**info,**metrics[state]))
            for c in range(1,23):
                a=[r for r in ref if r['ch']==c]
                z=[r for r in q if r['ch']==c]
                chroms.append(dict(**info,chromosome=c,reference_n=len(a),reference_cM=total(a),**measure(a,z)))
        for t in NEW:
            for k in ARCHIVE:
                ca=old[pair(d,k)]
                cb=calls[pair(d,t)]
                v,w=metrics[t],metrics[k]
                contrasts.append(dict(direction=d,state=t,control=k,delta_n=v['n']-w['n'],
                    delta_cM=v['sum_cM']-w['sum_cM'],delta_recovery_pp=v['recovery_pct']-w['recovery_pct'],
                    delta_jaccard_pp=v['jaccard_pct']-w['jaccard_pct'],control_shared_cM=measure(ca,cb)['shared_cM']))
    write(review/'comparisons.tsv',summary)
    write(review/'chromosomes.tsv',chroms)
    write(review/'contrasts.tsv',contrasts)
    write(review/'strict_segments.tsv',[s for ss in calls.values() for s in ss])
    passed=dict(status='PASS',ancIBD=version('ancIBD'),bcftools='1.16',cpus=sorted(os.sched_getaffinity(0) if hasattr(os,"sched_getaffinity") else range(os.cpu_count() or 1)),
                markers=n,map_cM=span,autosomes=len(qc),new_pairs=len(design),archived_controls=len(old),
                reference_n=len(ref),reference_cM=total(ref),reproduced_cM=total(calls[b.BASELINE]),
                input_sha256=sha(Path(sys.argv[1])),manifest_sha256=ledger['resource_sha256'],
                template_sha256=b.RESOURCE_SHA,
                filters='IBD1 >12 cM and >220 SNP/cM',native_rows=len(raw),
                new_strict_rows=sum(len(calls[p]) for p in design))
    (review/'QC.json').write_text(json.dumps(passed,indent=2)+'\n')
    print(passed,flush=True)

if __name__=='__main__':
    main()
