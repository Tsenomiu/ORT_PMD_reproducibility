"""Small synthetic integration test; no external study data needed."""
from pathlib import Path
import os,tempfile,subprocess as sp,gzip,sys
from compare import control,require,CTRL,STATES,shared_index
def main():
    here=Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as work:
        wd=Path(work)
        for name in ('common','check','thin_keys'):
            code=(here if name=='common' else CTRL/'code')/(name+'.cpp')
            sp.run([os.environ.get('CXX','c++'),'-O2','-std=c++17',code,'-o',wd/name,'-lz'],check=True)
        hdr='##fileformat=VCFv4.2\n##contig=<ID=8>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO'
        study='\tFORMAT\tORT15'
        data='8\t89329148\t.\tG\t{alt}\t.\tPASS\tAF=0.2'
        vals='\tGT:GP\t0|1:0.1,0.7,0.2'
        stride=2+len(STATES)
        require({shared_index(i,j) for i in range(2) for j in range(stride)}==set(range(24)),'file layout')
        for j in range(2*stride-1):
            # Two ALT values share one position, one ALT record is duplicated.
            lines=[hdr+(study if j else '')]+[data.format(alt=x)+(vals if j else '') for x in 'CAA']
            (wd/f'raw{j}.vcf').write_text('\n'.join(lines)+'\n')
        sp.run([wd/'common','8'],check=True,cwd=wd)
        require([r.split()[-3:] for r in (wd/'stats.tsv').read_text().splitlines()]==[['1','2','2']]*2,'merge')
        for name in ('raw1','common0'):
            src=wd/(name+'.vcf.gz')
            with src.open('xb') as out: sp.run(['bgzip','-c',wd/(name+'.vcf')],stdout=out,check=True)
            sp.run(['tabix','-p','vcf',src],check=True)
        for name in ('check','thin_keys'):
            output=wd/(name+'.vcf.gz')
            control(wd/'raw1.vcf.gz',wd/name,output,wd/'common0.vcf.gz',2,8)
            with gzip.open(output,'rt') as f: lines=[v.rstrip().split('\t') for v in f if not v.startswith('#')]
            require([v[4] for v in lines]==['A','C'] and all(v[9].endswith(':1.1000')==(name=='thin_keys') for v in lines),'reorder or DS')
        file=wd/'raw22.vcf'
        file.write_text(file.read_text().rstrip()+'\n'+data.format(alt='A')+vals.replace('0|1','1|0')+'\n')
        sp.run([wd/'common','8'],check=True,cwd=wd)
        require((wd/'stats.tsv').read_text().splitlines()[1].split()[3]=='1','study conflict not caught')
        print('PASS: exact alleles, duplicates, dosage, and conflicting study FORMAT rejection.')
if __name__=='__main__': main()
