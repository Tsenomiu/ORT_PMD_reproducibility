#!/usr/bin/env python3
"""Re-estimate panel-allele contrasts from 1-based GRCh37 positions in raw 5 Mb bins.

Primary: preserve the archived row-count convention; unique: exact-key diagnostic.
Common: intersect exact variant keys within each prespecified contrast, not globally.
Intervals describe genomic resampling within a person, not biological replication.
"""
import csv
import json
import math
import sys
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path


LENGTHS = (249250621, 243199373, 198022430, 191154276, 180915260, 171115067,
           159138663, 146364022, 141213431, 135534747, 135006516, 133851895,
           115169878, 107349540, 102531392, 90354753, 81195210, 78077248,
           59128983, 63025520, 48129895, 51304566)
UNIT = 5000000
# t.ppf(0.975, B-1); precision of the archived jackknife_state_summary.csv.
CRITICAL = {22: 2.07961384473, 577: 1.96409103161, 289: 1.96823517361}
SCHEMES = {'loco': 22, '5mb': 577, '10mb': 289}
PEOPLE = ('ORT15', 'ORT16')
LIBS = {'fu': ('raw', 'trim5', 'rescale5', 'rescale12', 'bamrefine5'),
        'nu': ('raw', 'trim5', 'trim10', 'rescale5', 'rescale10', 'rescale12',
               'bamrefine5', 'bamrefine10', 'trim3p5', 'trim3p10')}
STATES = tuple(f'{person}_{lib}_{treatment}' for person in PEOPLE
               for lib, treatments in LIBS.items() for treatment in treatments)
COMMON = {
    'raw_nu_minus_raw_fu': (('nu_raw', 1), ('fu_raw', -1)),
    'nu_bamrefine5_minus_rescale5': (('nu_bamrefine5', 1), ('nu_rescale5', -1)),
}
for method in ('rescale5', 'rescale12'):
    COMMON[method + '_shift_nu_minus_fu'] = (
        ('nu_' + method, 1), ('nu_raw', -1), ('fu_' + method, -1), ('fu_raw', 1))
CONTRASTS = dict(COMMON)
for lib, treatments in LIBS.items():
    for treatment in treatments[1:]:
        CONTRASTS[lib + '_' + treatment + '_minus_raw'] = (
            (lib + '_' + treatment, 1), (lib + '_raw', -1))
    for longer in (('rescale12',) if lib == 'fu' else ('rescale12', 'rescale10')):
        CONTRASTS[lib + '_' + longer + '_minus_rescale5'] = (
            (lib + '_' + longer, 1), (lib + '_rescale5', -1))
for left, right in (('trim3p5', 'trim5'), ('trim3p10', 'trim5'), ('trim3p10', 'trim10')):
    CONTRASTS[left + '_minus_' + right] = (('nu_' + left, 1), ('nu_' + right, -1))
SCOPES = {'primary': CONTRASTS, 'unique': CONTRASTS}
SCOPES.update({'common:' + name: {name: terms} for name, terms in COMMON.items()})
ZERO = (0, 0, 0., 0, 0.)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def ids_for(scope):
    if scope in ('primary', 'unique'):
        return STATES
    return tuple(person + '_' + state for person in PEOPLE
                 for state, _ in COMMON[scope.split(':', 1)[1]])


def grid(scheme):
    # Merge terminal remainders independently for each grid, never combine
    # already tail-merged 5 Mb blocks to form 10 Mb blocks.
    groups = defaultdict(list)
    for chrom, length in enumerate(LENGTHS, 1):
        for k in range((length + UNIT - 1) // UNIT):
            index = 0
            if scheme != 'loco':
                width = UNIT if scheme == '5mb' else 2 * UNIT
                index = (k * UNIT) // width
                whole, tail = divmod(length, width)
                if index == whole and 0 < 2 * tail < width:
                    index -= 1
            groups[f'{chrom}:{index}'].append(f'{chrom}:{k}')
    check(len(groups) == SCHEMES[scheme], 'Wrong block grid ' + scheme)
    return dict(groups)


def load(path):
    expected = {(scope, sid) for scope in SCOPES for sid in ids_for(scope)}
    universe = set(b for group in grid('loco').values() for b in group)
    data = defaultdict(dict)
    with path.open(newline='') as handle:
        reader = csv.reader(handle, delimiter='\t')
        check(next(reader) == 'id scope block covered D Dsum T Tsum'.split(),
              'Unrecognized blocks.tsv header')
        for line, row in enumerate(reader, 2):
            sid, scope, block, covered, d, ds, t, ts = row
            key = scope, sid
            where = f'{path}:{line} {key} {block}'
            check(key in expected and block in universe, 'Unknown key/bin: ' + where)
            check(block not in data[key], 'Repeated bin: ' + where)
            v = int(covered), int(d), float(ds), int(t), float(ts)
            n, dn, dsum, tn, tsum = v
            check(n >= 0 and 0 <= dsum <= dn and 0 <= tsum <= tn,
                  'Invalid counts or fractions: ' + where)
            if scope in ('primary', 'unique'):
                check(dn + tn <= n, 'Eligible count exceeds coverage: ' + where)
            data[key][block] = v
    check(set(data) == expected, 'Missing scope/state: ' + str(sorted(expected - set(data))))
    for sid in STATES:
        for block, unique in data['unique', sid].items():
            primary = data['primary', sid].get(block, ZERO)
            check(all(a <= b + 1e-8 for a, b in zip(unique, primary)),
                  f'Unique exceeds primary: {sid} {block}')
    for scope in SCOPES:
        if not scope.startswith('common:'):
            continue
        for person in PEOPLE:
            members = [sid for sid in ids_for(scope) if sid.startswith(person + '_')]
            for block in universe:
                seen = set()
                for sid in members:
                    v = data[scope, sid].get(block, ZERO)
                    seen.add((v[1], v[3]))
                    u = data['unique', sid].get(block, ZERO)
                    check(v[1] <= u[1] and v[3] <= u[3],
                          f'Intersection exceeds unique: {scope} {sid} {block}')
                check(len(seen) == 1, f'Unequal shared site counts: {scope} {person} {block}')
    return data


def combine(rows):
    rows = list(rows)
    return (sum(x[0] for x in rows), sum(x[1] for x in rows),
            math.fsum(x[2] for x in rows), sum(x[3] for x in rows),
            math.fsum(x[4] for x in rows))


def delta(v):
    check(v[1] > 0 and v[3] > 0, 'Undefined class mean after block deletion')
    return (100 * v[2] / v[1]) - (100 * v[4] / v[3])


def interval(full, deletes):
    n = len(deletes)
    check(n in CRITICAL and math.isfinite(full) and all(map(math.isfinite, deletes)),
          'Invalid jackknife')
    average = math.fsum(deletes) / n
    se = math.sqrt((n - 1) / n * math.fsum((x - average) ** 2 for x in deletes))
    bias_corrected = n * full - (n - 1) * average
    half_width = CRITICAL[n] * se
    return full, bias_corrected - half_width, bias_corrected + half_width, se, bias_corrected


def fmt(x):
    return format(x, '.16g') if isinstance(x, float) else x


def emit(writer, values):
    writer.writerow([fmt(x) for x in values])


def run(directory, out):
    check(len(STATES) == 30 and len(CONTRASTS) == 23, 'Contrast definition error')
    data = load(directory / 'blocks.tsv')
    out.mkdir(parents=True, exist_ok=True)
    qc = {'status': 'passed', 'grids': SCHEMES, 'critical_t': CRITICAL,
          'method': 'Full point; jackknife bias-corrected center +/- t(0.975,B-1) SE',
          'input_bins': sum(map(len, data.values())), 'schemes': {}}
    with ExitStack() as files:
        def table(filename, header):
            fh = files.enter_context((out / filename).open('x', newline=''))
            writer = csv.writer(fh, delimiter='\t', lineterminator='\n')
            writer.writerow(header.split())
            return writer

        states = table('states.tsv', 'scheme scope id covered D Dsum T Tsum D_pct T_pct '
                       'delta_pp delta_lo delta_hi retention_pct retention_lo retention_hi '
                       'delta_se delta_bias_corrected retention_se retention_bias_corrected '
                       'n_blocks t_critical')
        contrasts = table('contrasts.tsv', 'scheme scope individual contrast_id delta_pp '
                          'delta_lo delta_hi delta_se delta_bias_corrected n_blocks '
                          't_critical terms')
        dr = table('state_delete_one.tsv', 'scheme scope id omitted_block delta_pp retention_pct')
        dc = table('contrast_delete_one.tsv', 'scheme scope individual contrast_id '
                   'omitted_block delta_pp')
        for scheme in SCHEMES:
            groups = grid(scheme)
            n = len(groups)
            ns = nc = 0
            for scope, definitions in SCOPES.items():
                primary_or_unique = not scope.startswith('common:')
                ids = ids_for(scope)
                totals, chunks, estimates = {}, {}, {}
                for sid in ids:
                    rows = data[scope, sid]
                    chunks[sid] = [combine(rows.get(b, ZERO) for b in bins)
                                   for bins in groups.values()]
                    total = combine(chunks[sid])
                    baseline = combine(rows.values())
                    check(all(math.isclose(a, b, rel_tol=0, abs_tol=1e-8)
                              for a, b in zip(total, baseline)),
                          'Block totals differ from input: ' + scope + ' ' + sid)
                    if primary_or_unique:
                        check(all(x[0] > 0 for x in chunks[sid]) or scheme != 'loco',
                              'Missing autosome: ' + scope + ' ' + sid)
                    totals[sid] = total
                for sid in ids:
                    total = totals[sid]
                    full = delta(total)
                    deleted = [delta(tuple(a - b for a, b in zip(total, block)))
                               for block in chunks[sid]]
                    estimates[sid] = (full, deleted)
                    di = interval(full, deleted)
                    retention = [''] * n
                    ri = ('',) * 5
                    if primary_or_unique:
                        raw = sid.rsplit('_', 1)[0] + '_raw'
                        denom = totals[raw][0]
                        check(denom > 0 and all(b[0] < denom for b in chunks[raw]),
                              'Empty raw coverage denominator: ' + raw)
                        retention = [100 * (total[0] - b[0]) / (denom - r[0])
                                     for b, r in zip(chunks[sid], chunks[raw])]
                        ri = interval(100 * total[0] / denom, retention)
                    emit(states, [scheme, scope, sid, total[0] if primary_or_unique else '',
                                  *total[1:], 100 * total[2] / total[1],
                                  100 * total[4] / total[3], *di[:3], *ri[:3],
                                  *di[3:], *ri[3:], n, CRITICAL[n]])
                    ns += 1
                    for block, value, pct in zip(groups, deleted, retention):
                        emit(dr, [scheme, scope, sid, block, value, pct])
                for person in PEOPLE:
                    for name, terms in definitions.items():
                        signed = [(person + '_' + key, sign) for key, sign in terms]
                        full = math.fsum(sign * estimates[k][0] for k, sign in signed)
                        deletions = [math.fsum(sign * estimates[k][1][i] for k, sign in signed)
                                     for i in range(n)]
                        ci = interval(full, deletions)
                        label = ','.join(('+' if s > 0 else '-') + k for k, s in signed)
                        emit(contrasts, [scheme, scope, person, name, *ci, n, CRITICAL[n], label])
                        nc += 1
                        for block, value in zip(groups, deletions):
                            emit(dc, [scheme, scope, person, name, block, value])
            check(ns == 84 and nc == 100, 'Incomplete output grid')
            qc['schemes'][scheme] = {'states': ns, 'contrasts': nc,
                                     'state_deletions': n * ns, 'contrast_deletions': n * nc}
    with (out / 'interval_qc.json').open('x') as f:
        json.dump(qc, f, indent=2, sort_keys=True)
        f.write('\n')


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('usage: estimate.py INPUTDIR OUTDIR')
    run(Path(sys.argv[1]), Path(sys.argv[2]))
