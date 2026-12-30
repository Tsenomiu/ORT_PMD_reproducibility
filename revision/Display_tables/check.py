"""Check selected printed values against their accompanying source tables."""
from pathlib import Path
import csv,re
root=Path(__file__).resolve().parent.parent
def read(p):
    with (root/p).open(encoding="utf-8") as f: return list(csv.DictReader(f,delimiter='\t'))
def rows(p):
    f=next((root/'Display_tables').glob(p+'*.tsv'))
    return [line.split('\t') for line in f.read_text().splitlines()[1:]]
def num(s):return float(str(s).replace('−','-').replace(',',''))
def same(x,y):
    if x!=y:raise ValueError((x,y))
def check(x,y,places):
    if not abs(num(x)-num(y))<.500001*10**(-places):raise ValueError((x,y,places))
def state(s):
    return s.lower().replace('uncorrected','raw').replace('3′-only','trim3p').replace('-','')
for v,r in zip(rows('ms_01_'),read('Original_support/data/table1/Table_1_v09.tsv'),strict=True):
    same(v[:2],[r['individual'],r['treatment']])
    for a,k,d in zip(v[2:],('dosage_r2','bestguess_r2','discordant','denominator','NRD_percent'),(4,4,0,0,2),strict=True):check(a,r[k],d)
data=[]
for v in rows('si_03_'):
    if len(v)==1:lib=v[0].lower();continue
    person=v[0] or person
    data.append((person,lib,v))
same(len(data),30)
for (person,lib,v),r in zip(data,read('R2.3/data/S3A.tsv'),strict=True):
    same((person,lib,v[1]),(r['individual'],r['library'].lower(),r['treatment'].replace('No correction','Uncorrected')))
    vals=v[2:4]+re.findall(r'[+−-]?\d+\.\d+',v[4])+v[5:]
    for a,k,d in zip(vals,('D_pct','T_pct','delta_pp','delta_lo','delta_hi','covered','retention_pct'),(3,3,3,3,3,0,3),strict=True):check(a,r[k],d)
for v in rows('si_16_'):
    arm='depth' if v[0]=='Full-UDG' else 'thin'
    r,=[r for r in read(f'R2.2/data/{arm}/r0{v[2]}/draws.tsv') if r['individual']==v[1]]
    same(v[3],r['seed'])
    for a,k in zip(v[4:7],('retained_probability','target_depth','depth' if arm=='depth' else 'achieved_depth')):check(a,r[k],6)
for v in rows('si_17_'):
    r,=[r for r in read(f'R2.2/data/depth/r0{v[1]}/depth_nrd.tsv') if r['person']==v[0] and r['state']==state(v[2])]
    for a,k,d in zip(v[3:8],('native_pct','matched_errors','matched_den','matched_pct','matched_minus_native_pp'),(4,0,0,4,3),strict=True):check(a,r[k],d)
for v in rows('si_19_'):
    r,=[r for r in read(f'R2.2/data/thin/r0{v[1]}/thin_nrd.tsv') if r['person']==v[0]]
    for a,k,d in zip(v[2:-1]+v[-1].split(' to '),('thin_num','thin_den','thin_pct','trim5_pct','thin_minus_trim5_pp','JK_center_pp','SE_pp','CI95_low_pp','CI95_high_pp'),(0,0,4,4,3,3,3,3,3),strict=True):check(a,r[k],d)
for v,r in zip(rows('si_22_'),read('R2.8/data/control_counts_summary.tsv'),strict=True):
    for a,k in zip(v[1:],('pairs','collapsed','post_human','post_human_q30'),strict=True):check(a,r[k],0)
for v in rows('si_30_'):
    key='_'.join(x.lower()[:2] if x.lower().startswith('fu') else 'nu' for x in v[0].split(' × '))
    r,=[r for r in read('R2.5/data/R2_5_end_specific_ancIBD_contrasts.tsv') if [r['direction'],r['state'],r['control']]==[key,state(v[1]),state(v[2])]]
    for a,k,d in zip(v[3:5]+v[6:],('delta_n','delta_cM','delta_recovery_pp','delta_jaccard_pp'),(0,2,2,2),strict=True):check(a,r[k],d)
print('PASS: printed values vs sources for Table 1 and selected fields of S3, S11, S12A, S13, S15, S18')
