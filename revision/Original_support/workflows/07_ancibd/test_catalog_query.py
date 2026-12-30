#!/usr/bin/env python3
"""Optional offline bcftools smoke test using artificial, non-study variants only.

Run next to verify_and_extract_site_catalogs.sh with Python 3.10+ and bcftools.
The check extracts the actual query options and filter format from that script.
It neither reads study VCFs nor invokes the full workflow.
"""
import os
from pathlib import Path
import shlex
import subprocess
from tempfile import TemporaryDirectory

wrapper = Path(__file__).resolve().with_name("verify_and_extract_site_catalogs.sh")
query, = [line.strip() for line in wrapper.read_text().splitlines() if '"$BCFTOOLS" query ' in line]
tokens = shlex.split(query.split(' > ',1)[0].removesuffix('\\').strip())
if tokens[:2]!=["$BCFTOOLS","query"] or tokens[-1]!="$vcf":
    raise RuntimeError("Expected one bcftools query command")
tool = os.environ.get("BCFTOOLS","bcftools")
print(subprocess.check_output([tool, "--version"],text=True).splitlines()[0])
vcf = """##fileformat=VCFv4.2
##contig=<ID=1,length=200>
##contig=<ID=2,length=200>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
1\t10\t.\tA\tC\t.\tPASS\t.
1\t20\t.\tC\tT\t.\tPASS\t.
2\t90\t.\tG\tA\t.\tPASS\t.
2\t100\t.\tA\tG\t.\tPASS\t.
"""
with TemporaryDirectory(prefix="synthetic chromosomes ") as folder:
    temp = Path(folder)
    catalog = temp/"targets.tsv"
    catalog.write_text("1\t10\n2\t100\n")
    path = temp/"mock.vcf.gz"
    subprocess.run([tool, "view", "-Oz", "-o", path, "-"],input=vcf, text=True, check=True)
    subprocess.run([tool, "index", path],check=True)
    for chrom, expected in [("1","1\t10\tA\tC\n"), ("2","2\t100\tA\tG\n")]:
        mapping = {"$BCFTOOLS":tool, "$regions":str(catalog), "$chrom":chrom, "$vcf":str(path)}
        observed = subprocess.check_output([mapping.get(x,x) for x in tokens], text=True)
        if observed != expected:
            raise ValueError(f"Expected only {expected!r}; observed {observed!r}")
print("PASS: each catalog contains only requested SNPs on the requested chromosome.")
