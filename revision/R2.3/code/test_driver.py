"""Synthetic 22-autosome test; no external data, bcftools or BAMs required."""
import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def test_pipeline():
    here = Path(__file__).resolve().parent
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        panel, pile, old = [], [], ['CHR\tPOS\tREF\tALT\tDP\tREF_COUNT\tALT_COUNT\tALT_FRAC\tCLASS\n']
        for c in range(1, 23):
            # Later ALT is the target. The first observation is repeated and
            # the panel key is repeated: only panel rows multiply.
            panel.extend([f'{c}\t1\tC\tT\t100\t5008\t0.02\n'] * 2)
            panel.extend([f'{c}\t2\tA\tC\t100\t5008\t0.02\n', f'{c}\t3\tC\tA\t100\t5008\t0.02\n'])
            pile.extend([f'{c}\t1\tC\tA,T,<*>\t6\t3,2,1,0\n'] * 2)
            pile.extend([f'{c}\t2\tA\tC\t4\t2,2\n', f'{c}\t3\tC\tT,<*>\t4\t2,2,0\n'])
            old.extend([f'{c}\t1\tC\tT\t6\t3\t2\t.\t.\n', f'{c}\t2\tA\tC\t4\t2\t2\t.\t.\n',
                        f'{c}\t3\tC\tA\t4\t2\t2\t.\t.\n'])
        (root / 'panel.tsv').write_text(''.join(panel))
        with (here / 'states.example.tsv').open() as handle:
            ids = [r['id'] for r in csv.DictReader(handle, delimiter='\t')]
        for sid in ids:
            (root / sid).write_text(''.join(pile))
            (root / (sid+'.old')).write_text(''.join(old))
        for use_old in (False, True):
            manifest = ['id\tpileup\tbam\tarchive\n']
            for sid in ids:
                archive = sid+'.old' if use_old else '.'
                manifest.append(f'{sid}\t{sid}\t.\t{archive}\n')
            (root / 'manifest.tsv').write_text(''.join(manifest))
            out = root / ('archive' if use_old else 'panel')
            subprocess.run([sys.executable, '-B', here / 'run_from_inputs.py', '--states', root / 'manifest.tsv',
                            '--panel', root / 'panel.tsv', '--out', out], check=True)
            assert json.loads((out / 'QC.json').read_text())['status'] == 'passed'
            with (out / 'states.tsv').open() as f:
                rows = list(csv.DictReader(f, delimiter='\t'))
            assert len(rows) == 252
            for row in rows:
                assert float(row['delta_pp']) == -25
                assert int(row['T']) == 22
                assert int(row['D']) == (44 if not use_old and row['scope'] == 'primary' else 22)


if __name__ == '__main__':
    test_pipeline()
