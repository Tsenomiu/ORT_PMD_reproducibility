"""Check S5-S7, S12B and S15-S18 against derived sources; optionally compare the supplementary DOCX.

Python 3.11+, standard library, without -O. Run with the archive directory and an
optional folder containing exactly one supplementary DOCX. No bioinformatics
analysis is run. All 30 supplementary Word tables are compared with the display TSVs when
that folder is given. The source-comparison checks exclude text interpretations,
S6C (narrative only), and tables not listed in the first line.
"""
import argparse,sys,re,csv,math,statistics,zipfile,collections
from pathlib import Path
import xml.etree.ElementTree as et
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('root',nargs='?',type=Path,default=Path(__file__).resolve().parent)
ap.add_argument('docs',nargs='?',type=Path)
ap.add_argument('--all',action='store_true',help='print each cell and expected unrounded source value')
args=ap.parse_args()
if not __debug__: raise SystemExit("Run without optimization.")
A,D=args.root,args.docs
if not (A/'Display_tables').is_dir() and A.name=='Display_tables': A=A.parent
def read(p):
 with (A/p).open(encoding='utf-8-sig') as f: return list(csv.DictReader(f,delimiter='\t'))
def idx(p,*fields):
 l=read(p); m={tuple(x[c] for c in fields):x for x in l};assert len(m)==len(l);return m
def take(x,cols):return [x[c] for c in cols.split()]
def state(s):return s.lower().replace("uncorrected","raw").replace("3′-only","trim3p").replace("-","")
def direc(s):return '_'.join('fu' if b.lower().startswith('fu') else 'nu' for b in s.split(" × "))
def pair(d,s,t):
 a,b=d.split('_'); return ('ORT15_'+a+'_'+state(s),'ORT16_'+b+'_'+state(t))
def rng(k,v):return [min(float(w[k]) for w in v),max(float(w[k]) for w in v)]
def mixed(w):return w['iid1'].split('_')[1]!=w['iid2'].split('_')[1]
tab={}
if D:
 SI,=D.glob('Supplementary*.docx')
 W='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
 with zipfile.ZipFile(SI) as z:
  doc=et.fromstring(z.read('word/document.xml'))
 tab={i:[[''.join(t.text or '' for t in c.iter(W+'t')).strip() for c in r.findall(W+'tc')] for r in t.findall(W+'tr')] for i,t in enumerate(doc.iter(W+'tbl'),1)}
 print('Total native Word tables checked against display TSVs (outer whitespace ignored):',len(tab))
 assert len(tab)==30
counts=collections.Counter();num=collections.Counter();fails=[]
if args.all:print('display_file_id\trow\tcolumn\tdisplayed\tsource\tresult')
def cmp(*args,start):
 assert len(args)==len(row)-start,(n,r,row,args)
 for col,(val,x) in enumerate(zip(row[start:],args),start+1):
  counts[n]+=1
  if isinstance(x,str) and re.search(r'[a-zA-Z—]',x) and not re.search(r'[0-9]e[\+\-]?[0-9]+',x):
   ok=val==x
  else:
   xs=x if isinstance(x,(list,tuple)) else [x]
   vs=re.findall(r'[+\-]?\d+(?:\.\d+)?',val.replace(',','').replace('−','-'))
   ok=len(vs)==len(xs) and all(abs(float(a)-float(b))<=0.5*10**(-len(a.partition('.')[2]))+1e-9 for a,b in zip(vs,xs))
   num[n]+=len(vs)
  if not ok:fails.append((n,r,col,val,x))
  if '--all' in sys.argv:print('\t'.join(map(str,[n,r,col,val,x,'OK' if ok else 'CHECK'])))
K='R2.4/TKGWV2/R2_4_TKGWV2_'
G={'Full × full':'fu_fu','Non × non':'nu_nu','Non × full':'15nu_16fu','Full × non':'16nu_15fu'}
tk=idx(K+'states.tsv','group','state','panel')
tc=idx(K+'contrasts.tsv','group','contrast','panel')
rv=idx('R2.4/READv2/R2_4_READv2_corrected22_sensitivity.tsv','panel','scenario')
R='R2.5/data/'
cross=idx(R+'CROSS64_PAIR_SUMMARY.tsv','iid1','iid2')
pairs=idx(R+'ibd_pairs.tsv','iid1','iid2')
chrom=idx(R+'ibd_chromosomes.tsv','iid1','iid2','chr')
ends=idx(R+'R2_5_end_specific_ancIBD_comparisons.tsv','direction','state')
hap=idx('R2.6/haplogrep_classification.tsv','sample')
mt=idx('R2.6/mt_joint.tsv','min_DP4')
mt_sum=read('R2.6/mtdna_pair_concordance.tsv')[0]
shared=int(mt_sum['interpretation'].split()[0])
mt_targets=idx('R2.6/mtdna_target_site_support.tsv','sample','position')
ctrl=read('R2.8/data/control_counts.tsv')
match=idx('R2.2/data/matched_trim/matched_nrd.tsv','person','draw','state')
contrast=idx('R2.2/data/matched_trim/paired_jackknife.tsv','person','draw')
index=read('Display_tables/si_index.tsv')
assert len(index)==30 and set(p.name for p in (A/'Display_tables').glob('si_[0-9]*.tsv'))=={x['file'] for x in index}
for n,entry in enumerate(index,1):
 assert entry['file']==f"si_{n:02d}_{entry['table']}.tsv"
 fname=A/'Display_tables'/entry['file']
 with fname.open(encoding='utf-8-sig') as f: tsv=list(csv.reader(f,delimiter='\t'))
 assert len(tsv)==int(entry['rows_including_headers'])
 if D:assert [[cell.strip() for cell in line] for line in tsv]==tab[n],('Display differs from supplementary DOCX',n)
 else:tab[n]=tsv
 if n not in [6,7,8,9,10,11,18,*range(22,31)]: continue
 for r,row in enumerate(tab[n][1:],2):
  if n==6:
   if len(row)==1:
    d='fu_nu' if row[0].startswith('ORT15 full') else 'nu_fu';continue
   key=pair(d,'raw',row[0]) if d=='fu_nu' else pair(d,row[0],'raw')
   cmp(*take(cross[key],'density220_sum_gt8_cM density220_sum_gt12_cM density220_n_gt12 density220_n_gt20'),start=1)
  if n in [7,8]:
   values=[]
   for p in ['native','shared','shared_tv']:
    if n==7:
     x=tk[G[row[0]],state(row[1]),p];values.extend([x['n'],take(x,'hrc lo hi')])
    else:
     x=tc[G[row[0]],'_minus_'.join(state(s) for s in row[1].split(' − ')),p];values.append(take(x,'estimate lo hi'))
   cmp(*values,start=2)
  if n==9:
   x=rv[row[0].lower().replace(' ',''),{'All pairs':'original','None':'original','Focal':'exclude_focal','Supported':'supported_close','All close':'all_close','Broad':'broad'}[row[1]]]
   cmp(*take(x,'retained median normalized_p0 kinship effective'),take(x,'outside windows'),x['fraction'],x['subtype'].replace('-','–') if x['eligible']=='True' else 'Ineligible',start=2)
  if n==10:
   x=hap[row[0],]
   m=mt_targets[row[0],'7028']
   call=m['ref']+m['position']+m['alt'] if int(m['qualifying_alt_reads']) else 'None'
   row=row[:-1]
   cmp(x['input_read_set'][0].upper()+x['input_read_set'][1:],x['haplogroup'],x['quality_score'],int(mt_sum[row[0]].split('_')[0]),shared,call,start=1)
  if n==11:
   x=mt[row[0],];cmp(*take(x,'ORT15 ORT16 joint joint_pct same discordant shared_SNV'),start=1)
   assert abs(float(x['joint_pct'])-int(x['joint'])*100/int(x['denominator']))<1e-6
  if n==18:
   p,d=row[0],f'r{int(row[1]):02d}'
   a,b=[match[p,d,state] for state in ('trim3p10','trim5')]
   x=contrast[p,d]
   cmp(*take(a,'errors denom NRD_pct'),b['NRD_pct'],*take(x,'A_minus_B_pp JK_center_pp SE_pp'),take(x,'CI95_low_pp CI95_high_pp'),start=2)
  if n==22:
   x=ctrl[r-2];assert (r==2 and '1st' in x['control']) or ('fu_'+row[0][-1].lower() in x['control'])
   cmp(*take(x,'pairs collapsed post_human post_human_q30'),start=1)
  if 23<=n<=26:
   k=pair(['fu_fu','fu_nu','nu_fu','nu_nu'][n-23],*row[:2])
   x=pairs[k];cmp(*take(x,'n_query reported_sum_cM shared_cM reference_only_cM query_only_cM reference_recovered_pct jaccard_pct query_hit_multiple'),start=2)
   assert int(cross[k]['density220_n_gt12'])==int(x['n_query']) and abs(float(cross[k]['density220_sum_gt12_cM'])-float(x['reported_sum_cM']))<1e-5
  if n==27:
   k0=pair('fu_fu','raw','raw')
   x=chrom[k0+(row[0],)];v=[z for key,z in chrom.items() if key[-1]==row[0] and key[:2]!=k0]
   assert len(v)==63
   included=[z for z in [x]+v if int(z['n_query'])]
   both=[z for z in included if mixed(z)]
   bothsame=[z for z in both if z['same_treatment']=='yes']
   ranges=[rng(k,v) for k in ['reference_recovered_pct','jaccard_pct']] if int(x['n_ref']) else ['—','—']
   cmp(*take(x,'markers n_ref reference_cM'),len(included),len(both),len(bothsame),*ranges,start=1)
  if n==28:
   x=chrom[pair(direc(row[0]),row[1],row[1])+('22',)]
   cmp(*take(x,'max_snp_per_cM_gt12 query_cM shared_cM reference_only_cM query_only_cM reference_recovered_pct jaccard_pct'),start=2)
  if n==29:
   x=ends[direc(row[0]),state(row[1])];cmp(*take(x,'n sum_cM shared_cM ref_only_cM query_only_cM recovery_pct jaccard_pct'),start=2)
  if n==30:
   x,y=[ends[direc(row[0]),state(s)] for s in row[1:3]]
   cmp(*[float(x[c])-float(y[c]) for c in 'n sum_cM shared_cM recovery_pct jaccard_pct'.split()],start=3)
print('Per display file ID: cells and numerical items',sorted(counts.items()),sorted(num.items()))
print('Compared',sum(counts.values()),'cells;',sum(num.values()),'numerical items. Discrepancies',len(fails),fails[:20])
pca=read('R2.7/query_coordinates.tsv')
coords={q['iid']:list(map(float,take(q,'pc1 pc2'))) for q in pca}
dist=[math.dist(v,coords[k.replace('IMP__','PHAP__')]) for k,v in coords.items() if k.startswith('IMP__')]
print('Median across',len(dist),'PCA pairs:',statistics.median(dist))
print('63 recovery range',rng('reference_recovered_pct',[w for k,w in pairs.items() if k!=k0]),'Jaccard range',rng('jaccard_pct',[w for k,w in pairs.items() if k!=k0]))
print('Chr19 maximum',max(float(z['max_snp_per_cM_gt12']) for k,z in chrom.items() if k[-1]=='19' and z['max_snp_per_cM_gt12'] not in ['NA','']))
assert not fails
assert num[18]==54 and sum(num.values())==1480, 'unexpected number of display values'
with (A/'R2.7/pca_metrics_matched48.csv').open(encoding='utf-8-sig') as f:
 ref,=[z for z in csv.DictReader(f) if z['metric']=='imputed_vs_pseudohaploid_median' and z['space']=='PC1-2']
assert len(dist)==int(ref['n_points'])==24 and math.isclose(statistics.median(dist),float(ref['value']))
assert idx('Original_support/data/summary/ancibd/cross_treatment_pair_summary.tsv','iid1','iid2')==cross
kg=read('Original_support/figures/_shared/ancibd_v62/KARYOGRAM_PAIR_SUMMARY.tsv')
assert len(kg)==8
for x in kg:
 k=pair(x['direction'].replace('_x_','_'),x['method'],x['method'])
 for h in ('density220_sum_gt12_cM','density220_n_gt12','density220_sum_gt20_cM','density220_n_gt20'):
  assert float(x[h])==float(cross[k][h]),(k,h)
print("PASS: 64 original ancIBD cells agree with revised sources, including the eight karyogram cells.")
