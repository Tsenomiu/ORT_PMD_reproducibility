"""Recalculate common-SNP discordance and paired uncertainties from integer counts."""
from pathlib import Path
import csv, math, hashlib

ROOT=Path(__file__).resolve().parent
D=ROOT/'data'
ALL=D/'all10'
STATES=('raw','trim5','trim10','trim3p5','trim3p10','bamrefine5','rescale5','rescale10','rescaled','bamrefine10')
PAIRS=(('trim3p10','trim5'),('bamrefine5','rescale5'))
PEOPLE=('ORT15','ORT16')
CH=set(range(1,23))
N=77572878
KEYS='RR_match RA_match AA_match RR_error RA_error AA_error'.split()

def require(ok,why):
    if not ok: raise ValueError(why)

def rows(path,n=None):
    with path.open(encoding='utf-8',newline='') as f: x=list(csv.DictReader(f,delimiter='\t'))
    require(x and (n is None or len(x)==n), (path,len(x),n))
    return x

def provenance(root):
    for t in rows(root/'PROVENANCE.tsv'):
        dest=(root.parent/t['file']).resolve()
        require(root in dest.parents and hashlib.sha256(dest.read_bytes()).hexdigest()==t['archive_sha256'],t['file'])

def indexed(path,n,*key):
    t={tuple(r[k] for k in key):r for r in rows(path,n)}
    require(len(t)==n,('key count',path))
    return t

def close(a,b,tol=1e-8):
    require(math.isclose(float(a),float(b),abs_tol=tol,rel_tol=0), (a,b,tol))

def checkrow(r,num,den,pct):
    x=tuple(int(r[k]) for k in KEYS)
    require(min(x)>=0 and sum(x)==int(r['eligible']),r)
    pair=sum(x[3:]),sum(x)-x[0]
    require(pair==(int(r[num]),int(r[den])) and pair[1]>0,r)
    close(rate(pair),r[pct])
    return pair

def rate(pair): return 100*pair[0]/pair[1]

def pooled(a,skip=None):
    require(set(a)==CH,'missing chromosomes')
    return tuple(map(sum,zip(*(v for c,v in a.items() if c!=skip))))

def jack(a,b,ref,deletions):
    def delta(c=None): return rate(pooled(a,c))-rate(pooled(b,c))
    observed=delta()
    pv=[]
    for c in sorted(CH):
        d=delta(c)
        close(d,deletions[c])
        pv.append(22*observed-21*d)
    centre=sum(pv)/22
    se=math.sqrt(sum((x-centre)**2 for x in pv)/(22*21))
    out=[observed,centre,se,centre-2.080*se,centre+2.080*se]
    for k,value in zip(['JK_center_pp','SE_pp','CI95_low_pp','CI95_high_pp'],out[1:]): close(value,ref[k])
    return out

def main():
    provenance(ROOT)
    phase=rows(D/'panel_phase.tsv',5)
    require(all(int(r['copies'])==2 and int(r['samples'])==2504 and int(r['dosage_changes'])==0 for r in phase),'panel QC')
    require([(r['chr'],r['pos'],r['ref'],r['alt'],r['phase_only_changes']) for r in phase if int(r['phase_only_changes'])]==[('12','6608369','C','A','2')],'panel phase')
    el=indexed(D/'common_eligibility.tsv',44,'person','chr')
    data=indexed(ALL/'common_nrd.tsv',20,'person','state')
    fig=indexed(ROOT/'figure3'/'NRD_counts.tsv',20,'individual','key')
    for r in fig.values(): close(100*int(r['discordant'])/int(r['denominator']),r['NRD_percent'],0.005)
    require({k for k,r in fig.items() if r['shared_check']=='yes'}==set(data),'shared states')
    for k,r in data.items():
        p=checkrow(r,'errors','denom','NRD_pct')
        require(int(r['eligible'])==N and r['treatment']==fig[k]['treatment'] and r['same_counts']=='1' and
                p==(int(r['original_errors']),int(r['original_denom']))==
                (int(fig[k]['discordant']),int(fig[k]['denominator'])),k)
        close(r['shift_pp'],0)
    # R2.2 still imports the original seven-state subset.
    for k,r in indexed(D/'common_nrd.tsv',14,'person','state').items():
        require(int(r['submitted_eligible'])==N+4 and all(r[key]==data[k][key] for key in KEYS),k)
        p=checkrow(r,'errors','denom','NRD_pct')
        require(p==(int(r['submitted_errors']),int(r['submitted_denom'])),k)
        close(rate(p),r['submitted_pct']); close(r['shift_pp'],0)
    for r in rows(D/'contrasts.tsv',10):
        for side in ['A','B']:
            row=data[r['person'],r[side]]
            for field,col in [('num','errors'),('den','denom'),('pct','NRD_pct')]: close(r[side+'_'+field],row[col])
        for prefix in ('common','submitted'): close(float(r['A_pct'])-float(r['B_pct']),r[prefix+'_A_minus_B_pp'])
        close(r['shift_pp'],0)
    split=indexed(ALL/'chromosomes.tsv',440,'person','state','chr')
    markers=indexed(ALL/'marker_keys.tsv',132,'person','state','chr')
    dels=indexed(ALL/'leave_one_out.tsv',88,'person','A','B','omitted_chr')
    ci=indexed(ALL/'paired_jackknife.tsv',4,'person','A','B')
    for k,r in indexed(D/'chromosomes.tsv',88,'person','state','chr').items():
        require(all(r[key]==split[k][key] for key in KEYS),k)
    fci=indexed(ROOT/'figure3'/'NRD_paired.tsv',2,'individual')
    for person in PEOPLE:
        panel=[el[person,str(c)] for c in CH]
        require(all(int(t['missing_for_person'])==int(t['conflict'])==0 and
                    int(t['eligible'])+int(t['no_AF_bin'])==int(t['shared_unique']) for t in panel),person)
        require([sum(int(t[k]) for t in panel) for k in ('shared_unique','no_AF_bin','eligible','submitted_eligible')]==[77818341,245463,N,N+4],person)
        counts={}
        for state in STATES:
            by={c:split[person,state,str(c)] for c in CH}
            for c,row in by.items():
                k=(person,state,str(c))
                e=el[person,str(c)]
                require(row['eligible']==e['eligible'],k)
                ref=split[person,'raw',str(c)]
                for a,b in zip(KEYS[:3],KEYS[3:]):
                    require(int(row[a])+int(row[b])==int(ref[a])+int(ref[b]),k)
                if state in STATES[-3:]:
                    m=markers[k]
                    require([m[t] for t in ('rows','unique','without_bin','eligible')]==
                            [e[t] for t in ('submitted_overlap','shared_unique','no_AF_bin','eligible')],k)
                    require(int(m['rows'])-int(m['unique'])==int(m['duplicates'])==int(c in (8,12,14,17)),k)
            for k in KEYS: close(sum(int(t[k]) for t in by.values()),data[person,state][k])
            counts[state]={c:checkrow(t,'errors','denom','NRD_pct') for c,t in by.items()}
        for a,b in PAIRS:
            r=ci[person,a,b]
            result=jack(counts[a],counts[b],r,{c:dels[person,a,b,str(c)]['A_minus_B_pp'] for c in CH})
            close(result[0],r['A_minus_B_pp'])
            if (a,b)==PAIRS[0]:
                for v,k in zip(result,['observed_pp','jackknife_centre_pp','SE_pp','lower_pp','upper_pp']):
                    close(v,fci[person,][k],5e-5)
            print(person,a,'-',b,'(pp): pooled %.6f, centre %.6f, SE %.6f, CI %.6f ... %.6f'%tuple(result))
    print('PASS: 20 common-SNP estimates, 10 contrasts, 440 chromosome counts, 88 paired deletions, 4 intervals and Figure 3.')
if __name__=='__main__': main()
