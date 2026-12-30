"""Exercise READv2's own PLINK checks on artificial rows. Never reads study genotypes."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'R2.4/READv2/workflow/bin'))
import panelcheck as pc
with TemporaryDirectory() as td:
    prefix=Path(td)/'cemetery'
    snp=Path(td)/'synthetic.snp'
    header=bytes.fromhex('6c 1b 01')
    snp.write_text(''.join(f'm{i} {i} 0 20 A T\n' for i in range(1,23)))
    prefix.with_suffix('.fam').write_text(''.join(f'0 {x} 0 0 0 -9\n' for x in pc._IDS))
    def trial(panel, ids, body, error=None):
        prefix.with_suffix('.bim').write_text(''.join(f'{i} m{i} 0 20 A T\n' for i in ids))
        prefix.with_suffix('.bed').write_bytes(header+body)
        try:
            rows=pc.check(prefix,panel,snp,{i:1 for i in range(1,23)})
        except ValueError as exc:
            if error and error in str(exc): return
            raise
        if error or len(rows)!=22 or any(x['joint']!=1 for x in rows):
            raise RuntimeError('Unexpected pass or incomplete data: '+str(error))
    ids=list(range(1,23))
    for panel in ['allsites','transversions']:
        with patch.dict(pc._TOTAL,{panel:22}):
            z=bytearray(22*6)
            trial(panel,ids,z)
            trial(panel,ids[:-2],z[:-12],'first missing target 21:20')
            trial(panel,ids,z[:-1],'short BED')
            trial(panel,ids[:18]+[20,19]+ids[20:],z,'order or ID')
            trial(panel,ids[:-1]+[21],z,'order or ID')
            z[18*6+2]=4
            trial(panel,ids,z,'absent or excess focal overlap on '+panel+' chromosome 19')
            z[18*6+2]=8
            trial(panel,ids,z,'heterozygous focal')
print('PASS: both synthetic panels accepted valid calls and rejected 6 corruptions each')
