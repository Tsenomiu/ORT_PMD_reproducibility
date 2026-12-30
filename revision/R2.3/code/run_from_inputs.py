#!/usr/bin/env python3
"""Recompute corrected DeltaALT and optional stored-quality crossings; see INPUTS.md."""
import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import estimate
import freq

HERE = Path(__file__).resolve().parent
LIBS = [person + '_' + lib for person in estimate.PEOPLE for lib in ('nu', 'fu')]
BAMS = {lib: [lib + '_' + tag for tag in ['raw', 'rescale5', 'rescale12']
              + (['rescale10'] if lib.endswith('nu') else [])] for lib in LIBS}


def check(ok, why):
    if not ok:
        raise ValueError(str(why))


def read(path):
    with path.open(newline='') as handle:
        rows = csv.DictReader(handle, delimiter='\t')
        data = list(rows)
        check(data and all(None not in row and None not in row.values() for row in data), path)
        return data


def save(path, rows):
    with path.open('x', newline='') as handle:
        w = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def load_states(path, bq):
    states = {}
    for row in read(path):
        sid = row['id']
        check(sid in estimate.STATES and sid not in states, 'unexpected or repeated ID: ' + sid)
        check(set(row) in ({'id', 'pileup', 'bam'}, {'id', 'pileup', 'bam', 'archive'}),
              'manifest header (see INPUTS.md)')
        files = {}
        for field in ['pileup', 'archive', 'bam']:
            if field == 'bam' and not (bq and any(sid in ids for ids in BAMS.values())):
                continue
            if field == 'archive' and row.get(field, '.') == '.':
                continue
            item = (path.parent / row[field]).resolve(strict=True)
            check(item.is_file() and item.stat().st_size, (sid, field))
            files[field] = item
        states[sid] = files
    check(set(states) == set(estimate.STATES) == set(freq.STATES), 'need all 30 states')
    check(len({'archive' in files for files in states.values()}) == 1, 'archive required for all or none')
    for field in ('pileup', 'archive', 'bam'):
        paths = [files[field] for files in states.values() if field in files]
        check(len(set(paths)) == len(paths), 'reused path: ' + field)
    return states


def run(work, *args, **kwargs):
    subprocess.run(args, cwd=work, check=True, **kwargs)


def build(work, out, panel, bq):
    programs = ['portable', 'common', 'match'] + (['bq'] if bq else [])
    for name in programs:
        run(work, os.environ.get('CXX', 'c++'), '-std=c++14', '-O3',
            HERE / (name + '.cpp'), '-lz', '-o', name)
    with panel.open('rb') as source:
        run(work, './portable', 'prepare', stdin=source)
    qc = []
    with (work / 'panel.bin').open('xb') as index:
        for chrom in map(str, range(1, 23)):
            part = work / (chrom + '.tsv')
            with part.open('rb') as source:
                run(work, './match', 'build', chrom, chrom, stdin=source)
            part.unlink()
            data = list(map(int, (work / (chrom + '.panel.tsv')).read_text().split()))
            chunk = work / (chrom + '.bin')
            check(data[0] == int(chrom) and data[1] == data[2] + data[5]
                  and chunk.stat().st_size == 16 * data[2], chrom)
            qc.append(dict(zip('chr rows keys positions multi repeats conflicting'.split(), data)))
            with chunk.open('rb') as source:
                shutil.copyfileobj(source, index)
            chunk.unlink()
    save(out / 'panel_qc.tsv', qc)
    return {k: sum(row[k] for row in qc) for k in list(qc[0])[1:]}


def calculate(work, out, states):
    ledger = {}
    with (out / 'blocks.tsv').open('xb') as blocks:
        blocks.write(b'id\tscope\tblock\tcovered\tD\tDsum\tT\tTsum\n')
        blocks.flush()
        for sid in estimate.STATES:
            print('Processing', sid, flush=True)
            files = states[sid]
            with files['pileup'].open('rb') as source:
                run(work, './portable', 'scan', sid, files.get('archive', ''), stdin=source, stdout=blocks)
            counts = work / (sid + '.counts')
            run(work, './match', 'counts', sid, counts, out / sid)
            counts.unlink()
            ledger[sid] = read(out / (sid + '.freq_qc.tsv'))[0]
        for name, terms in estimate.COMMON.items():
            for person in estimate.PEOPLE:
                run(work, './common', 'common:' + name, *(person + '_' + t for t, _ in terms),
                    stdout=blocks)
    estimate.run(out, out)
    save(out / 'af_ledger.tsv', list(ledger.values()))
    for row in read(out / 'states.tsv'):
        if row['scope'] == 'unique' and row['scheme'] == 'loco':
            for field in ('D', 'T', 'Dsum', 'Tsum', 'covered'):
                check(abs(float(row[field]) - float(ledger[row['id']][field])) < 1e-5, row['id'])
    freq.run(out, out)
    for row in read(out / 'af_states.tsv'):
        base = ledger[row['id']]
        for field in ('D', 'T', 'Dsum', 'Tsum'):
            check(abs(float(row[field]) + float(base[field + '_excluded'])
                      - float(base[field])) < 1e-5, row['id'])
    refs = json.loads((out / 'af_QC.json').read_text())['refs']
    check(all(not q['absent_chromosomes'] for q in refs.values()), 'missing AF chromosomes')


def crossings(work, out, states, panel):
    def effective(sid):
        data = read(out / (sid + '.effective.tsv'))
        check([int(x['chr']) for x in data] == list(range(1, 23)), sid)
        return [sum(int(x[k]) for x in data) for k in ('ref_alt_depth', 'covered')]

    checks, totals, net = [], [], []
    for lib, ids in BAMS.items():
        run(work, './bq', 'panel.bin', lib, out / lib, *(states[s]['bam'] for s in ids))
        meta = read(out / (lib + '.qc.tsv'))[0]
        check(all(int(meta['panel_' + k]) == panel[k] for k in ('keys', 'positions')), lib)
        checks.append(meta)
        rows = read(out / (lib + '.tsv'))
        check(len(rows) == 46 * (len(ids) - 1), lib)
        for row in rows:
            if row['chr'] != 'ALL':
                continue
            parts = [r for r in rows if r['chr'] != 'ALL'
                     and r['id'] == row['id'] and r['scope'] == row['scope']]
            check(len(parts) == 22 and row['id'] in ids[1:], lib)
            for k in list(row)[3:]:
                if k != 'down_pct':
                    check(sum(int(r[k]) for r in parts) == int(row[k]), k)
            totals.append(row)
            if row['scope'] == 'panel':
                a, ca = effective(ids[0])
                z, cz = effective(row['id'])
                net.append(dict(id=row['id'], raw_effective_depth=a, post_effective_depth=z,
                                net_depth_decrease=a-z, net_depth_decrease_pct=100*(a-z)/a,
                                uncorrected_covered_positions=ca, post_covered_positions=cz,
                                stored_pre=row['pre_pass'], stored_post=row['post_pass'],
                                direct_down=row['down'], direct_up=row['up'], stored_down_pct=row['down_pct']))
    check(len(totals) == 20 and len(net) == 10, 'BQ20 comparison count')
    save(out / 'bq_checks.tsv', sorted(checks, key=lambda row: row['library']))
    save(out / 'bq_crossings.tsv', totals)
    save(out / 'bq_effective_net.tsv', net)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('states', 'panel', 'out'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--bq', action='store_true', help='also compare the 14 paired-state BAM files')
    args = parser.parse_args()
    os.umask(0o077)
    states = load_states(args.states.resolve(strict=True), args.bq)
    panel = args.panel.resolve(strict=True)
    check(panel.is_file(), panel)
    paths = [panel] + [p for item in states.values() for p in item.values()]

    def snapshot():
        return [(s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns) for s in map(Path.stat, paths)]

    before = snapshot()
    out = args.out.resolve()
    out.mkdir(parents=True)
    with tempfile.TemporaryDirectory(dir=out) as work:
        info = build(Path(work), out, panel, args.bq)
        calculate(Path(work), out, states)
        if args.bq:
            crossings(Path(work), out, states, info)
    check(snapshot() == before, 'input changed during processing')
    qc = dict(status='passed', panel=info, states=len(states), bq_pairs=10 if args.bq else 0,
              row_source='archive' if 'archive' in next(iter(states.values())) else 'panel')
    with (out / 'QC.json').open('x') as f:
        json.dump(qc, f, indent=2)
        f.write('\n')


if __name__ == '__main__':
    main()
