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
ROOT = Path(sys.argv[1]).resolve()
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

MT = ROOT
def mt():
    hashes={Path(path).name:sha for sha,path in
            (s.split(maxsplit=1) for s in source(MT/"provenance/SHA256SUMS.key_outputs.txt").read_text().splitlines() if s)}
    for item in (HERE/"expected_inputs.sha256").read_text().splitlines():
        expected, name=item.split()
        sub='vcf' if name.endswith('vcf.gz') else 'metrics'
        check(hashes.get(name)==expected==digest(MT/sub/name),"archived input identity")
    calls,refs,altsets={}, {}, {}
    base=set("ACGT")
    for sample in S:
        p=source(MT/"vcf"/(sample+".mtDNA.collapsed_only.vcf.gz"))
        check(hashes[p.name]==digest(p),"MT file identity")
        headers=[]
        calls[sample]={}
        altsets[sample]=set()
        seen=set()
        indels=[]
        with gzip.open(p,"rt") as f:
            for line in f:
                if line.startswith("#"):
                    headers.append(line)
                    continue
                chrom,pos,_,ref,alt,_,flag,info,fmt,g=line.rstrip().split("\t")
                pos=int(pos)
                check(chrom=="MT" and 1<=pos<=16569 and flag in (".","PASS"),"MT record")
                if "INDEL" in info.split(";"):
                    indels.append(pos)
                    continue
                if pos==3107:
                    check(ref=="N","spacer")
                    continue
                check(ref in base and alt in base|{"."} and pos not in seen,"non-SNV or duplicate")
                seen.add(pos)
                check(refs.setdefault(pos,ref)==ref,"REF disagreement")
                data=dict(x.split("=",1) for x in info.split(";") if "=" in x)
                gt=dict(zip(fmt.split(":"),g.split(":")))["GT"]
                d=list(map(int,data["DP4"].split(",")))
                check(len(d)==4 and min(d)>=0 and gt in ("0","1","."),"MT genotype/depth")
                if gt==".":
                    continue
                allele=(ref,alt)[int(gt)]
                check(allele in base and data["AN"]=="1","haploid call")
                support=sum(d[:2]) if gt=="0" else sum(d[2:])
                if support==0:
                    continue
                calls[sample][pos]=(allele,sum(d))
                if gt=="1": altsets[sample].add((pos,ref,alt))
        h="".join(headers)
        for token in ("##bcftoolsVersion=1.16","##contig=<ID=MT,length=16569>",
                      "hs37d5.fa -B -q 30 -Q 30",sample+".fullUDG_collapsed_only.MT.bam",
                      "call --ploidy 1 -m", "FORMAT\t"+sample+"\n"):
            check(token in h,"VCF header "+token)
        check(indels==[310,3106] and all(k in calls[sample] for k in indels),"indel anchors")
        check(altsets[sample]=={(int(r["POS"]),r["REF"],r["ALT"]) for r in
              table(MT/"metrics"/(sample+".called_alt_snps.tsv"))},"SNP crosscheck")
    a,b=map(calls.get,S)
    check(len(altsets[S[0]])==36 and len(altsets[S[1]])==37 and
          len(altsets[S[0]]&altsets[S[1]])==36,"prior callset")
    results=[]
    for d in (1,3,5,10):
        u,v=({k for k in t if t[k][1]>=d} for t in (a,b))
        j=u&v
        same=sum(a[k][0]==b[k][0] for k in j)
        results.append(dict(min_DP4=d,denominator=16568,ORT15=len(u),ORT16=len(v),
                            joint=len(j),joint_pct=percent(len(j),16568),same=same,
                            discordant=len(j)-same,only_15=len(u-v),only_16=len(v-u),
                            neither=16568-len(u|v),shared_SNV=sum(k in j for k,r,t in altsets[S[0]]&altsets[S[1]])))
    emit("mt_joint",results)


if __name__=="__main__":
    mt()
    dest=Path(sys.argv[2])
    dest.mkdir(exist_ok=False)
    for name,rows in outputs.items():
        with (dest/(name+".tsv")).open("x",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
            w.writeheader()
            for row in rows:
                w.writerow({k:round(v,12) if isinstance(v,float) else v for k,v in row.items()})
        print(name,len(rows))
