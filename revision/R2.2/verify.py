"""Recompute control statistics and compare to the archived results."""
from pathlib import Path
import runpy
from collections import defaultdict

ROOT=Path(__file__).resolve().parent
D=ROOT/'data'
lib=runpy.run_path(str(ROOT.parent/'R2.1'/'verify.py'))
require,rows,indexed,close,checkrow,jack,pooled,rate,CH,PEOPLE,N=(
    lib[k] for k in 'require rows indexed close checkrow jack pooled rate CH PEOPLE N'.split())
M=1100313
BASE=('ORT15_fu_raw','ORT16_fu_raw')

def draws(path,arm,rep,markers):
    data=indexed(path/'draws.tsv',2,'individual')
    for person in PEOPLE:
        r=data[person,]
        require(int(r['draw'])==rep and int(r['seed'])==int(person[-2:])*10000+(1200 if arm=='depth' else 2200)+rep,r)
        t=float(r['target_depth'])
        if arm=='depth':
            p=t/float(r['source_depth'])
            value=float(r['depth'])
        else:
            ref,target=[int(markers[person+'_nu_'+s,]['bases']) for s in ['raw','trim5']]
            p=target/ref
            close(t,target/M)
            require(int(r['targets'])==int(r['dp0'])+int(r['dp_ge1'])==M and
                    int(r['raw_bases'])==ref and int(r['trim5_bases'])==target,r)
            value=int(r['bases'])/M
            close(value,r['achieved_depth'])
        close(p,r['retained_probability'],5.1e-13)
        close(value/t-1,r['relative_error'])
        require(abs(value/t-1)<=.01,r)
    return data

def markers(path,n):
    counts=indexed(path/'marker_depth_chromosomes.tsv',22*n,'dataset','chrom')
    full=indexed(path/'marker_depth.tsv',n,'dataset')
    for (name,),r in full.items():
        chrom=[counts[name,str(c)] for c in CH]
        for k in ['targets','emitted','dp0','dp_ge1','dp_ge3','bases']: close(sum(int(q[k]) for q in chrom),r[k])
        for q in chrom:
            require(int(q['dp0'])+int(q['dp_ge1'])==int(q['targets']) and
                    0<=int(q['dp_ge3'])<=int(q['dp_ge1'])<=int(q['emitted'])<=int(q['targets']),q)
        close(M,r['targets']); close(int(r['bases'])/M,r['mean_dp']); close(100*int(r['dp_ge1'])/M,r['covered_pct'])
    return full

def nrd(path,thin,baseline,trim):
    m=indexed(path/'depth_nrd.tsv',8,'person','state')
    for k,r in m.items():
        require(int(r['eligible'])==N,k)
        checkrow(r,'matched_errors','matched_den','matched_pct')
        for a,b in [('errors','errors'),('den','denom'),('pct','NRD_pct')]: close(r['native_'+a],baseline[k][b])
        close(float(r['matched_pct'])-float(r['native_pct']),r['matched_minus_native_pp'])
    effect=indexed(path/'depth_effects.tsv',8,'person','A','B')
    for (person,a,b),r in effect.items():
        for f in ('native','matched'):
            close(float(m[person,a][f+'_pct'])-float(m[person,b][f+'_pct']),r[f+'_A_minus_B_pp'])
        close(float(r['matched_A_minus_B_pp'])-float(r['native_A_minus_B_pp']),r['change_pp'])
    parts=indexed(thin/'thin_chromosomes.tsv',44,'person','chr')
    dels=indexed(thin/'leave_one_out.tsv',44,'person','omitted_chr')
    stats=indexed(thin/'thin_nrd.tsv',2,'person')
    for person in PEOPLE:
        r=stats[person,]
        a={};b={}
        for c in CH:
            k=(person,str(c))
            t=parts[k]
            a[c]=checkrow(t,'thin_num','thin_den','thin_pct')
            b[c]=checkrow(trim[k],'errors','denom','NRD_pct')
            require((int(t['trim5_num']),int(t['trim5_den']))==b[c] and int(t['eligible'])==int(trim[k]['eligible']),k)
            close(rate(b[c]),t['trim5_pct'])
        require(checkrow(r,'thin_num','thin_den','thin_pct')==pooled(a) and int(r['eligible'])==N,person)
        for col in lib['KEYS']: close(sum(int(parts[person,str(c)][col]) for c in CH),r[col])
        for s in ('raw','trim5'):
            require((int(r[s+'_num']),int(r[s+'_den']))==(int(baseline[person,s]['errors']),int(baseline[person,s]['denom'])),s)
            close(r[s+'_pct'],baseline[person,s]['NRD_pct'])
            close(float(r['thin_pct'])-float(r[s+'_pct']),r['thin_minus_'+s+'_pp'])
        close(float(r['trim5_pct'])-float(r['raw_pct']),r['trim5_minus_raw_pp'])
        jk=jack(a,b,r,{c:dels[person,str(c)]['thin_minus_trim5_pp'] for c in CH})
        close(jk[0],r['thin_minus_trim5_pp'])
    return effect,stats

def segments(path,native=False):
    result=defaultdict(list)
    for r in rows(path):
        if native:
            length=100*float(r['lengthM'])
            if length<=12 or int(r['length'])/length<=220: continue
            start,end=100*float(r['StartM']),100*float(r['EndM'])
        else:
            length=float(r['length_cM'])
            start,end=float(r['start_cM']),float(r['end_cM'])
            require(length>12 and float(r['SNP_per_cM'])>220,r)
        require(start<end and int(r['ch']) in CH,r)
        result[r['iid1'],r['iid2']].append((int(r['ch']),start,end,length))
    return dict(result)

def union(x):
    out=[]
    for c,s,e,_ in sorted(x):
        if out and out[-1][0]==c and out[-1][2]>=s: out[-1][2]=max(e,out[-1][2])
        else: out.append([c,s,e])
    return out

def length(x): return sum(s[-1] for s in x)

def overlap(row,left,right,prefix):
    a,b=union(left),union(right)
    l=sum(e-s for _,s,e in a); r=sum(e-s for _,s,e in b)
    shared=sum(max(0,min(e,y)-max(s,x)) for c,s,e in a for k,x,y in b if k==c)
    for label,value in [('shared_cM',shared),('recovered_pct',100*shared/l),('only_cM',l-shared),
                        ('query_only_cM',r-shared),('jaccard_pct',100*shared/(l+r-shared))]:
        close(row[prefix+'_'+label],value)
    return 100*shared/l

def ibd(path,arm,tag,old):
    depth=(arm=='depth')
    panel=indexed(path/'panel_qc.tsv',22,'chromosome')
    require(set(int(k[0]) for k in panel)==CH and sum(int(t['observed']) for t in panel.values())==M and
            all(t['expected']==t['observed'] and int(t['lost'])==0 and int(t['samples'])==(10 if depth else 4) and
                t['phased_GT_GP']==t['REF_ALT_map_AF']=='PASS' for t in panel.values()),path)
    span=sum(float(t['map_span_cM']) for t in panel.values())
    close(span,3538.8511,.001)
    if depth: span=3538.8511
    new=segments(path/('matched_strict_segments.tsv' if depth else 'thin_strict_segments.tsv'))
    comparisons=indexed(path/(arm+'_comparisons.tsv'),9 if depth else 2,'iid1','iid2')
    require(set(new)==set(comparisons),path)
    changes={}
    for k,r in comparisons.items():
        if depth:
            native=tuple(v.replace('_fu_matched_'+tag,'_fu_raw') for v in k)
            states={'native':old[native],'matched':new[k]}
            close(length(new[k])-length(old[native]),r['delta_cM'])
            overlap(r,old[native],new[k],'native_vs_matched')
        else:
            states={s:old[tuple(v.replace('_thin5_'+tag,'_'+s) for v in k)] for s in ('raw','trim5')}
            states['thin']=new[k]
        recovered={}
        for label,ss in states.items():
            require(len(ss)==int(r[label+'_n']),k)
            close(length(ss),r[label+'_sum_cM'])
            close(100*length(ss)/span,r[label+'_map_pct'])
            recovered[label]=overlap(r,old[BASE],ss,'fullfull_vs_'+label)
        if not depth:
            for label in ('raw','trim5'):
                close(length(new[k])-length(states[label]),r['thin_minus_'+label+'_cM'])
                close(recovered['thin']-recovered[label],r['thin_minus_'+label+'_recovery_pp'])
                overlap(r,states[label],new[k],label+'_vs_thin')
            changes[r['non_UDG']]=recovered['thin']-recovered['trim5']
    return changes

def main():
    lib['provenance'](ROOT)
    baseline=indexed(lib['D']/'common_nrd.tsv',14,'person','state')
    trim={(t['person'],t['chr']):t for t in rows(lib['D']/'chromosomes.tsv',88) if t['state']=='trim5'}
    old=segments(D/'native_segments.tsv',True)
    require(len(old)==9 and len(old[BASE])==43,'native baseline')
    print('individual draw depth_seed thin_seed matched_trim5_minus_raw_pp matched_rescale5_minus_raw_pp matched_bamrefine5_minus_raw_pp thin_minus_trim5_pp CI95_low_pp CI95_high_pp thin_minus_trim5_recovery_pp')
    for i in range(1,4):
        tag=f'r{i:02d}'
        d,t=D/'depth'/tag,D/'thin'/tag
        cont=markers(d,28 if i==1 else 2)
        if i==1: panel=cont
        matched=draws(d,'depth',i,panel); thinned=draws(t,'thin',i,panel)
        eff,stats=nrd(d,t,baseline,trim)
        ibd(d,'depth',tag,old); change=ibd(t,'thin',tag,old)
        for p in PEOPLE:
            values=[float(eff[p,s,'raw']['matched_A_minus_B_pp']) for s in ['trim5','rescale5','bamrefine5']]
            values.extend(float(stats[p,][s]) for s in ['thin_minus_trim5_pp','CI95_low_pp','CI95_high_pp'])
            values.append(change[p])
            print(p,tag,matched[p,]['seed'],thinned[p,]['seed'],*(f'{x:.6f}' for x in values))
    print('PASS: 12 draws, 32 marker-depth datasets, 30 control NRDs, 132 paired deletions, 33 ancIBD comparisons.')
if __name__=='__main__': main()
