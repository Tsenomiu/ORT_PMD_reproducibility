"""Aggregate checks for the paired ORT revision. Requires only Python 3.10+."""
import csv
import itertools
import math
from pathlib import Path
import sys
import tempfile

HERE = Path(__file__).resolve().parent

def check(ok, note):
    if not ok:
        raise ValueError(note)

def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter="," if path.suffix==".csv" else "\t"))

def compare(value, expected, note, tol=1e-10):
    if str(value)==str(expected):
        return
    check(math.isclose(float(value), float(expected), rel_tol=0, abs_tol=tol), (note, value, expected))

def equal_rows(table, expected):
    check(len(table)==len(expected) and table, "missing rows")
    for i,(a,b) in enumerate(zip(table,expected)):
        check(a.keys()==b.keys(), ("columns", i))
        for col in b:
            compare(a[col],b[col],(i,col))

from types import SimpleNamespace
import hashlib
import overlap64 as orig

DATA = HERE/'data'
b=SimpleNamespace(IDX=('ORT15','ORT16'),BASELINE=('ORT15_fu_raw','ORT16_fu_raw'))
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


def verify():
    orig.ibd()
    for name,n in [('ibd_pairs',64), ('ibd_chromosomes',1408)]:
        check(len(orig.outputs[name])==n,name)
        equal_rows(orig.outputs[name],read(DATA/(name+'.tsv')))
    print("PASS: 64 pair and 1,408 chromosome overlap summaries from native IBD1 calls")
    qc=read(DATA/'R2_5_end_specific_ancIBD_panel_qc.tsv')
    check([int(r['chromosome']) for r in qc]==list(range(1,23)), 'marker QC')
    check(sum(int(r['observed']) for r in qc)==1100313,'marker count')
    check(all(int(r['lost'])==0 and r['phased_GT_GP']==r['REF_ALT_map_AF']=='PASS' for r in qc),'marker QC')
    anchors={b.BASELINE}|{pair(d,t) for d in DIRECTIONS for t in ARCHIVE}
    old=select(read(DATA/'ch_all.tsv'),anchors)
    calls={p:[] for p in {b.BASELINE}|{pair(d,t) for d in DIRECTIONS for t in NEW}}
    # The original tabular header is repeated only once in this combined file.
    lines=(DATA/"end_native.tsv").read_bytes().splitlines(keepends=True)
    expected=(DATA/"end_native_sources.sha256").read_text().splitlines()
    check(len(expected)==22 and len(lines)==421, 'native segment count')
    for i,record in enumerate(expected,1):
        h,name=record.split()
        ch=lines[0]+b''.join(x for x in lines[1:] if int(x.split(b'\t')[6])==i)
        check(name==f'p.ch{i}.tsv' and hashlib.sha256(ch).hexdigest()==h,('raw table hash',i))
    native=read(DATA/"end_native.tsv")
    rebuilt=select(native,calls)
    candidates=[x for x in native if int(x["ch"])==19 and float(x["lengthM"])>.12
                and (x["iid1"],x["iid2"])!=b.BASELINE]
    max_density=max(int(float(x['length']))/(100*float(x['lengthM'])) for x in candidates)
    check(len(candidates)==10 and round(max_density,2)==181.75,'chr19 prefilter')
    for s in read(DATA/'strict_segments.tsv'):
        for k in ('start_cM','end_cM','length_cM','SNP_per_cM'):
            s[k]=float(s[k])
        s['ch']=int(s['ch'])
        check(1<=s['ch']<=22 and s['length_cM']>12 and s['SNP_per_cM']>220,'nonqualifying strict call')
        calls[s['iid1'],s['iid2']].append(s)
    for p in calls:
        equal_rows(rebuilt[p],calls[p])
    check(all(sum(t['ch']==22 for t in targets)==1 and not any(t['ch']==19 for t in targets)
              for targets in calls.values()),'chr19/chr22 strict intervals')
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
    for name,table,n in [('comparisons',summary,12),('chromosomes',chroms,264),('contrasts',contrasts,12)]:
        check(len(table)==n,name)
        equal_rows(table,read(DATA/("R2_5_end_specific_ancIBD_"+name+".tsv")))
    print("PASS: full/full re-call and 12 end-specific/control summaries, 264 chromosome rows and 12 contrasts")

if __name__=="__main__":
    verify()
