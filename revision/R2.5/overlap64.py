import csv
import gzip
import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
ROOT = HERE
used, outputs = {}, {}
S = ("ORT15", "ORT16")
def check(condition, msg):
    if not condition:
        raise ValueError(msg)

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def source(p):
    check(p.resolve().is_relative_to(ROOT), "outside project")
    used[str(p.relative_to(ROOT))] = digest(p)
    return p

def table(p):
    with source(p).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="," if p.suffix==".csv" else "\t"))

def emit(name, rows):
    check(rows and name not in outputs, name)
    outputs[name] = rows

def percent(a, b):
    return round(100*a/b, 8) if b else "NA"

def key(r):
    return r["iid1"], r["iid2"]

IBD = HERE / "data"
def ibd():
    qc = json.loads(source(IBD/"POSTHOC_QC.json").read_text())
    cr = {x["chromosome"]:x for x in qc["chromosomes"]}
    check(qc["status"]=="PASS" and not qc["errors"] and set(cr)==set(range(1,23))
          and sum(x["expected_markers"] for x in cr.values())==1100313
          and all(x["qc_status"]=="PASS" for x in cr.values()), "chromosome validation")
    summ = table(IBD/"CROSS64_PAIR_SUMMARY.tsv")
    keys = list(map(key, summ))
    ref = ("ORT15_fu_raw","ORT16_fu_raw")
    check(len(set(keys))==len(keys)==64 and ref in keys and
          set(keys)==set(map(key,table(IBD/"PAIR_DESIGN.tsv"))), "pair design")
    native = table(IBD/"CROSS64_SEGMENTS_NATIVE.tsv")
    subset = table(IBD/"CROSS64_SEGMENTS_DENSITY220.tsv")
    check(len(native)==qc["native_segment_rows"] and all(key(r) in keys and
          r["segment_type"]=="IBD1" and int(r["chromosome"]) in cr for r in native), "segment provenance")
    def valid(r):
        return float(r["length_cM"])>12 and float(r["snp_per_cM"])>220
    def sig(r):
        return key(r)+(r["chromosome"],r["start_cM"],r["end_cM"],r["length_cM"])
    check(sorted(map(sig,filter(valid,native)))==sorted(map(sig,filter(valid,subset))),"strict filter")
    intervals = defaultdict(list)
    pre = defaultdict(list)
    lengths = defaultdict(list)
    for r in native:
        p,c = key(r),int(r["chromosome"])
        if float(r["length_cM"])>12:
            pre[p,c].append(float(r["snp_per_cM"]))
        if valid(r):
            a,b = float(r["start_cM"]),float(r["end_cM"])
            check(b>a and abs((b-a)-float(r["length_cM"]))<1e-5,"invalid span")
            intervals[p,c].append((a,b))
            lengths[p].append(float(r["length_cM"]))
    for v in intervals.values():
        v.sort()
        check(all(a[1]<=b[0] for a,b in zip(v,v[1:])), "overlap within a pair")
    def measures(a,b,shared):
        u=a+b-shared
        check(-1e-7<=shared<=min(a,b)+1e-7, "overlap out of bounds")
        return dict(reference_cM=a,query_cM=b,shared_cM=shared,reference_only_cM=a-shared,
                    query_only_cM=b-shared,union_cM=u,reference_recovered_pct=percent(shared,a),
                    query_in_reference_pct=percent(shared,b),jaccard_pct=percent(shared,u))
    pairrows, chromrows = [], []
    for sr in summ:
        p=key(sr)
        check(len(lengths[p])==int(sr["density220_n_gt12"]) and
              abs(sum(lengths[p])-float(sr["density220_sum_gt12_cM"]))<1e-5,"published counts and lengths")
        label=dict(iid1=p[0], iid2=p[1], same_treatment=sr["same_treatment"],
                   direction=sr["library_direction"])
        cc=[]
        for c in sorted(cr):
            A,B = intervals[ref,c],intervals[p,c]
            links=[(i,j,min(t,v)-max(s,u)) for i,(s,t) in enumerate(A)
                   for j,(u,v) in enumerate(B) if min(t,v)>max(s,u)]
            hitsA=[sum(i==k for i,j,z in links) for k in range(len(A))]
            hitsB=[sum(j==k for i,j,z in links) for k in range(len(B))]
            stats=dict(n_ref=len(A),n_query=len(B),ref_hit_multiple=sum(k>=2 for k in hitsA),
                       query_hit_multiple=sum(k>=2 for k in hitsB),ref_not_hit=hitsA.count(0),
                       query_not_hit=hitsB.count(0))
            m=measures(sum(t-s for s,t in A),sum(t-s for s,t in B),sum(z for i,j,z in links))
            # Independent sweep over endpoints. No gap merging or double counting.
            events=sorted([(s,1) for s,t in A+B]+[(t,-1) for s,t in A+B])
            last=depth=union=0
            for pos,delta in events:
                if depth: union+=pos-last
                last=pos
                depth+=delta
            check(depth==0 and abs(union-m["union_cM"])<1e-7,"union crosscheck")
            cc.append(dict(**label,chr=c,markers=cr[c]["expected_markers"],
                           n_gt12_before_density=len(pre[p,c]),
                           max_snp_per_cM_gt12=max(pre[p,c],default="NA"),**stats,**m))
        chromrows.extend(cc)
        totals={k:sum(r[k] for r in cc) for k in stats}
        m=measures(*(sum(r[k] for r in cc) for k in ("reference_cM","query_cM","shared_cM")))
        check(abs(m["query_cM"]-sum(lengths[p]))<1e-5,"endpoint vs length")
        pairrows.append(dict(**label,reported_sum_cM=sum(lengths[p]),**totals,**m))
    b=next(x for x in pairrows if key(x)==ref)
    check(b["n_ref"]==43 and abs(b["reported_sum_cM"]-3042.263204)<1e-5 and
          b["jaccard_pct"]==100 and len(chromrows)==1408,"anchor")
    emit("ibd_pairs",pairrows)
    emit("ibd_chromosomes",chromrows)


if __name__=="__main__":
    ibd()
    dest=Path(sys.argv[1])
    dest.mkdir(exist_ok=False)
    for name,rows in outputs.items():
        with (dest/(name+".tsv")).open("x",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
            w.writeheader()
            for row in rows:
                w.writerow({k:round(v,12) if isinstance(v,float) else v for k,v in row.items()})
        print(name,len(rows))
