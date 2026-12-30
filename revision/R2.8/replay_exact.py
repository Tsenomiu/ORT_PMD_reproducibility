"""Optional single-pass replay of complete-sequence comparisons. Private inputs required.

This reproduces the comparison definition directly using the FINAL control BAMs.
The recorded study process matched archived reads, reconciled their identities with
the final controls and then looked up two changed reads separately. No sequences,
read names or individual genomic coordinates are emitted by this script.
"""
import collections, csv, gzip, pathlib, sys
import pysam

P=pathlib.Path
data=P(__file__).resolve().parent/"data"
def records(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))

def require(ok,description):
    if not ok:
        raise ValueError(description)

def canonical(s):
    t=s.upper()
    require(t and not set(t)-set("ACGTN"),"invalid sequence")
    return min(t,t.translate(str.maketrans("ACGTN","TGCAN"))[::-1])

def controls(path):
    with pysam.AlignmentFile(str(path),"rb") as f:
        for a in f.fetch(until_eof=True):
            if (a.flag & 3844) or a.mapping_quality<30 or a.query_length<30:
                continue
            chrom=a.reference_name
            if chrom in {"X","Y","MT"} or chrom.startswith("GL") or (chrom.isdigit() and 1<=int(chrom)<=22):
                yield canonical(a.query_sequence)

def seq(path,kind):
    if kind=="ENA":
        with gzip.open(path,"rt",encoding="ascii") as f:
            for title in f:
                bases,sep,qual=f.readline().strip(),f.readline(),f.readline().strip()
                require(title.startswith("@") and sep.startswith("+") and len(bases)==len(qual)>0,"invalid FASTQ")
                yield bases
    else:
        with pysam.AlignmentFile(str(path),"rb") as f:
            for a in f.fetch(until_eof=True):
                if not a.is_secondary and not a.is_supplementary:
                    yield a.query_sequence

def main(root):
    index=collections.defaultdict(list)
    for r in records(data/"control_counts.tsv"):
        keys=list(controls(root/(r["control"]+".dedup.bam")))
        require(len(keys)==int(r["post_human_q30"]),"query count")
        for k in set(keys):index[k].append(r["control"])
    lengths={len(k) for k in index}
    n=0
    for r in records(data/"exact_match_by_file.tsv"):
        hits=collections.Counter()
        count=0
        for bases in seq(root/r["filename"],r["dataset"]):
            count+=1
            if len(bases) in lengths:
                hits.update(index.get(canonical(bases),[]))
        require(count==int(r["records"]),"target count")
        n+=sum(hits.values())
        print(r["dataset"],r["library"],count,"target matches by control",dict(hits))
    require(n==0,"unexpected matches")
    print("PASS: no identical full-length targets found for the 57 final control records")

if __name__=="__main__":
    main(P(sys.argv[1]))
