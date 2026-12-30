#!/usr/bin/env python3
"""Validate the distributed R2.3 summary tables. Usage: python3 verify_tables.py [data]
Only AF-matched results include deletion estimates; elsewhere validate reported interval
arithmetic and signed point/centre identities, not estimation from raw observations.
"""
import argparse
import csv
import math
from pathlib import Path

PEOPLE = ('ORT15', 'ORT16')
REFS = ('global', 'EAS')
BLOCKS = {'loco': (22, 2.07961384473), '5mb': (577, 1.96409103161),
          '10mb': (289, 1.96823517361)}  # B and t(.975, B-1)
T = BLOCKS['loco'][1]
LABELS = {'fu': ['No correction', 'Trim-5', 'Rescale-5', 'Rescale-12', 'bamRefine-5'],
          'nu': ['No correction', 'Trim-5', 'Trim-10', 'Rescale-5', 'Rescale-10',
                 'Rescale-12', 'bamRefine-5', 'bamRefine-10']}
FIG = {f'{p}_{lib}_' + ('raw' if i == 1 else label.lower().replace('-', '')):
       (p, lib, i, label) for p in PEOPLE for lib in LABELS
       for i, label in enumerate(LABELS[lib], 1)}
IDS = set(FIG) | {p + '_nu_trim3p' + w for p in PEOPLE for w in ('5', '10')}
SHARED = {'raw_nu_minus_raw_fu': '+nu_raw,-fu_raw',
          'nu_bamrefine5_minus_rescale5': '+nu_bamrefine5,-nu_rescale5',
          **{f'{m}_shift_nu_minus_fu': f'+nu_{m},-nu_raw,-fu_{m},+fu_raw'
             for m in ('rescale5', 'rescale12')}}
PAIRS = dict(SHARED)
for sid in IDS:
    lib, method = sid.split('_')[1:]
    if method != 'raw':
        PAIRS[f'{lib}_{method}_minus_raw'] = f'+{lib}_{method},-{lib}_raw'
    if method in ('rescale10', 'rescale12'):
        PAIRS[f'{lib}_{method}_minus_rescale5'] = f'+{lib}_{method},-{lib}_rescale5'
for a, b in ((5, 5), (10, 5), (10, 10)):
    PAIRS[f'trim3p{a}_minus_trim{b}'] = f'+nu_trim3p{a},-nu_trim{b}'


def check(ok, *why):
    if not ok:
        raise ValueError(' '.join(map(str, why)))


def table(root, name, keys, expected):
    rows = {}
    with (root / ('R2_3_' + name + '.tsv' if not name.startswith('Figure') else name + '.tsv')).open(
            newline='', encoding='utf-8') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        check(reader.fieldnames and len(reader.fieldnames) == len(set(reader.fieldnames)), name, 'header')
        for r in reader:
            key = tuple(r[k] for k in keys.split())
            check(None not in r and None not in r.values() and key not in rows, name, key, 'width/duplicate')
            r['_key'] = (name, *key)
            rows[key] = r
    expected = set(expected)
    check(rows.keys() == expected, name, 'missing/extra keys', (rows.keys() ^ expected))
    return rows


def field(r, k, v):
    if isinstance(v, str):
        ok = r[k] == v
    elif isinstance(v, int):
        ok = int(r[k]) == v
    else:
        ok = math.isfinite(v) and math.isclose(float(r[k]), v, rel_tol=1e-12, abs_tol=1e-9)
    check(ok, r['_key'], k, r[k], 'expected', v)


def ci(r, prefix, t):
    se, centre = (float(r[prefix + c]) for c in ('_se', '_bias_corrected'))
    check(se >= 0, r['_key'], prefix, 'SE')
    field(r, prefix + '_lo', centre - t*se)
    field(r, prefix + '_hi', centre + t*se)


def terms(p, c):
    return [s[0] + p + '_' + s[1:] for s in PAIRS[c].split(',')]


def paired(row, states, prefix, ts, fields):
    for k in fields:
        field(row, k, math.fsum((1 if s[0] == '+' else -1) * float(states[prefix + (s[1:],)][k])
                                for s in ts))


def corrected(root):
    comparisons = [(scope, p, c) for p in PEOPLE for c in PAIRS
                   for scope in (['primary', 'unique'] + (['common:' + c] if c in SHARED else []))]
    keys = {(scope, s[1:]) for scope, p, c in comparisons for s in terms(p, c)}
    states = table(root, 'corrected_states', 'scheme scope id',
                   ((b, *k) for b in BLOCKS for k in keys))
    contrasts = table(root, 'corrected_contrasts', 'scheme scope individual contrast_id',
                      ((b, *k) for b in BLOCKS for k in comparisons))
    for (b, scope, *ids), r in [*states.items(), *contrasts.items()]:
        n, t = BLOCKS[b]
        field(r, 'n_blocks', n)
        field(r, 't_critical', t)
        ci(r, 'delta', t)
        common = scope.startswith('common:')
        if len(ids) == 1:
            sid = ids[0]
            raw = sid.rsplit('_', 1)[0] + '_raw'
            for x in 'DT':
                count, total = int(r[x]), float(r[x+'sum'])
                check(0 <= total <= count <= int(states[b, 'primary', sid][x]), r['_key'], x)
                field(r, x+'_pct', 100*total/count)
                for k in (x, x+'sum'):
                    field(r, k, float(states['loco', scope, sid][k]))
            field(r, 'delta_pp', float(r['D_pct']) - float(r['T_pct']))
            if common:
                for k in ['covered'] + [k for k in r if k.startswith('retention_')]:
                    field(r, k, '')
            else:
                field(r, 'covered', int(states['loco', scope, sid]['covered']))
                field(r, 'retention_pct', 100*int(r['covered']) / int(states[b, scope, raw]['covered']))
                ci(r, 'retention', t)
                if sid == raw:
                    field(r, 'retention_se', 0.0)
                    field(r, 'retention_bias_corrected', 100.0)
        else:
            p, c = ids
            ts = terms(p, c)
            field(r, 'terms', ','.join(ts))
            paired(r, states, (b, scope), ts, ['delta_pp', 'delta_bias_corrected'])
            if c.endswith('_minus_raw'):
                check(float(r['delta_hi']) < 0 and float(r['delta_pp']) < 0, r['_key'])
            if common:
                for x in 'DT':
                    check(len({states[b, scope, s[1:]][x] for s in ts}) == 1, r['_key'], x)
                primary = float(contrasts[b, 'primary', p, c]['delta_pp'])
                point = float(r['delta_pp'])
                check(0 < point and (primary < 0 if '_shift_' in c else point < primary),
                      r['_key'], 'primary vs common')
    return states, contrasts


def af(root, states, contrasts):
    afs = table(root, 'af_states', 'ref id', ((ref, sid) for ref in REFS for sid in IDS))
    afc = table(root, 'af_contrasts', 'ref individual contrast_id',
                ((ref, p, c) for ref in REFS for p in PEOPLE for c in PAIRS))
    endpoints = {(ref, sid.split('_')[0], sid, 'state'): r for (ref, sid), r in afs.items()}
    endpoints.update({(*k, 'contrast'): r for k, r in afc.items()})
    metrics = ('unmatched', 'support', 'matched', 'shift')
    for (ref, *ids), r in [*afs.items(), *afc.items()]:
        base = (states if len(ids) == 1 else contrasts)[('loco', 'primary', *ids)]
        for m in metrics:
            ci(r, m, T)
        for col in ('pp', 'bias_corrected', 'lo', 'hi', 'se'):
            field(r, 'unmatched_'+col, float(base['delta_'+col]))
        for col in ('pp', 'bias_corrected'):
            field(r, 'shift_'+col, float(r['matched_'+col]) - float(r['unmatched_'+col]))
        if len(ids) == 2:
            p, c = ids
            field(r, 'terms', base['terms'])
            paired(r, afs, (ref,), terms(p, c), [m+'_'+col for m in metrics
                                                  for col in ('pp', 'bias_corrected')])
            for m in ('unmatched', 'matched'):
                if c.endswith('_minus_raw'):
                    check(float(r[m+'_pp']) < 0 and float(r[m+'_hi']) < 0, r['_key'], m)
                if c == 'raw_nu_minus_raw_fu':
                    check(float(r[m+'_lo']) > 0 and float(r[m+'_pp']) > 0, r['_key'], m)
            continue
        for x in 'DT':
            for k in (x, x+'sum', x+'_pct'):
                field(r, k, float(base[k]))
            n, supported = int(r[x]), int(r['matched_'+x])
            mass, ess = int(r['overlap_weight']), float(r['ess_'+x])
            check(0 < int(r['shared_codes']) <= int(r[x+'_codes']) <= n, r['_key'], x)
            check(0 < mass <= ess <= supported <= n, r['_key'], x, 'weight/ESS/support')
            field(r, 'unsupported_'+x, n-supported)
            field(r, 'support_'+x+'_pct', 100*supported/n)
            field(r, 'weight_'+x+'_pct', 100*mass/n)
            check(all(0 <= float(r[prefix+x]) <= 1 for prefix in ('af_', 'matched_af_')), r['_key'])
        for m, pat in [('matched', 'matched_{}_pct'), ('support', 'support_{}_alt_pct')]:
            field(r, m+'_pp', float(r[pat.format('D')]) - float(r[pat.format('T')]))
        for pre in ('', 'matched_'):
            field(r, pre+'af_diff', float(r[pre+'af_D']) - float(r[pre+'af_T']))
            check(0 <= float(r[pre+'tv_distance']) <= 1, r['_key'], 'TV')
        check(abs(float(r['matched_af_diff'])) < 1e-14 and float(r['matched_tv_distance']) < 1e-14
              and abs(float(r['matched_af_D']) - float(r['matched_af_T'])) < 1e-14, r['_key'], 'balance')
    centring(root, endpoints)


def centring(root, endpoints):
    keys = 'reference individual endpoint kind'
    folder = 'AF_interval_centring/matched_'
    deletes = table(root, folder+'deletions', keys, endpoints)
    intervals = table(root, folder+'intervals', keys, endpoints)
    cols = [f'omit_chr{i}_pp' for i in range(1, 23)]
    for k, r in intervals.items():
        ref, p, name, kind = k
        source = endpoints[k]
        correction = kind == 'contrast' and name.endswith('_minus_raw')
        d = [float(deletes[k][col]) for col in cols]
        if kind == 'contrast':
            ts = terms(p, name)
            for col in cols:
                field(deletes[k], col, math.fsum((1 if s[0] == '+' else -1) *
                      float(deletes[ref, p, s[1:], 'state'][col]) for s in ts))
            field(r, 'terms', ts[0][1:] + ''.join(' '+s[0]+' '+s[1:] for s in ts[1:]))
        else:
            field(r, 'terms', name)
        x, mean = float(source['matched_pp']), math.fsum(d)/22
        se = math.sqrt(21/22 * math.fsum((z-mean)**2 for z in d))
        bc, h = 22*x-21*mean, T*se
        field(r, 'full_pp', x)
        field(r, 'jk_se_pp', se)
        field(r, 'bias_corrected_pp', bc)
        field(r, 'centre_shift_pp', bc-x)
        field(r, 'correction_vs_raw', int(correction))
        field(r, 'full_outside_archived', int(abs(x-bc) > h))
        field(r, 'zero_inclusion_changed', int((abs(x) <= h) != (abs(bc) <= h)))
        for label, centre in [('full', x), ('archived', bc)]:
            field(r, label+'_95_lo_pp', centre-h)
            field(r, label+'_95_hi_pp', centre+h)
            field(r, label+'_interval', 'positive' if centre > h else
                  'negative' if centre < -h else 'includes_zero')
        field(source, 'matched_se', se)
        field(source, 'matched_bias_corrected', bc)
        for stat, v in [('mean', mean), ('min', min(d)), ('max', max(d))]:
            field(r, stat+'_delete_pp', v)
        for sign, n in [('negative', sum(z < 0 for z in d)), ('zero', d.count(0)),
                        ('positive', sum(z > 0 for z in d))]:
            field(r, 'n_delete_'+sign, n)
        if correction:
            check(max(d) < 0 and x+h < 0, k, 'matched correction direction')
    changed = [k for k, r in intervals.items() if int(r['zero_inclusion_changed'])]
    print('Matched intervals changing zero inclusion when re-centred:', changed)


def quality(root, states):
    libs = {sid.rsplit('_', 1)[0] for sid in IDS}
    windows = {lib: [lib+'_rescale'+str(i) for i in (5, 10, 12)
                     if lib+'_rescale'+str(i) in IDS] for lib in libs}
    rescaled = [sid for ids in windows.values() for sid in ids]
    checks = table(root, 'bq_checks', 'library', ((lib,) for lib in libs))
    net = table(root, 'bq_effective_net', 'id', ((sid,) for sid in rescaled))
    crossings = table(root, 'bq_crossings', 'id scope',
                      ((sid, scope) for sid in rescaled for scope in ('all', 'panel')))
    for k in ('panel_keys', 'panel_positions'):
        check(len({int(r[k]) for r in checks.values()}) == 1, k)
    for lib, ids in windows.items():
        r = checks[lib,]
        field(r, 'windows', len(ids))
        field(r, 'reads', int(r['filtered_reads']) + int(r['kept_reads']))
        field(r, 'tied_reorders', 0)
        check(int(r['panel_keys']) > int(r['panel_positions']) > 0 and
              0 <= int(r['ambiguous_observations']) < int(r['kept_reads']), lib)
        for scope in ('all', 'panel'):
            last = 0
            for sid in ids:
                row, first = crossings[sid, scope], crossings[ids[0], scope]
                field(row, 'chr', 'ALL')
                for k in ('missing_pre', 'missing_post', 'missing_either', 'up'):
                    field(row, k, 0)
                for k in ('n_obs', 'pre_pass'):
                    field(row, k, int(first[k]))
                for k in ('n_obs', 'pre_pass', 'post_pass', 'down', 'same_high', 'same_low'):
                    check(0 <= int(row[k]) <= int(crossings[sid, 'all'][k]), sid, scope, k)
                pre, down = int(row['pre_pass']), int(row['down'])
                field(row, 'comparable', int(row['n_obs']) - int(row['missing_either']))
                field(row, 'comparable', pre + int(row['same_low']) + int(row['up']))
                field(row, 'pre_pass', int(row['same_high']) + down)
                field(row, 'post_pass', int(row['same_high']) + int(row['up']))
                field(row, 'down_pct', 100*down/pre)
                check(last < down, sid, scope, 'crossings vs window')
                last = down
        for sid in ids:
            r, panel = net[sid,], crossings[sid, 'panel']
            for k, col in [('stored_pre', 'pre_pass'), ('stored_post', 'post_pass'),
                           ('direct_down', 'down'), ('direct_up', 'up'), ('stored_down_pct', 'down_pct')]:
                field(r, k, float(panel[col]))
            for k in ('raw_effective_depth', 'uncorrected_covered_positions'):
                field(r, k, int(net[ids[0],][k]))
            raw, post = int(r['raw_effective_depth']), int(r['post_effective_depth'])
            field(r, 'net_depth_decrease', raw-post)
            field(r, 'net_depth_decrease_pct', 100*(raw-post)/raw)
            before, after = int(r['uncorrected_covered_positions']), int(r['post_covered_positions'])
            check(0 < after <= before <= raw and after <= post <= raw, sid, 'depth vs positions')
            # Positions are not allele keys; their losses agree for these rescaling comparisons.
            keys_before = int(states['loco', 'primary', lib+'_raw']['covered'])
            keys_after = int(states['loco', 'primary', sid]['covered'])
            check(before <= keys_before and before-after == keys_before-keys_after, sid, 'coverage loss')


def main(root):
    states, contrasts = corrected(root)
    af(root, states, contrasts)
    quality(root, states)
    figure = table(root, 'Figure_2_corrected_v1/Figure_2_source_data', 'id', ((sid,) for sid in FIG))
    for sid, (p, lib, i, label) in FIG.items():
        row = figure[sid,]
        for k, v in states['loco', 'primary', sid].items():
            if k != '_key':
                field(row, k, v)
        field(row, 'individual', p)
        field(row, 'library', lib)
        field(row, 'order', i)
        field(row, 'panel', 'a' if lib == 'fu' else 'b')
        field(row, 'treatment', label)
        field(row, 'raw_covered', int(states['loco', 'primary', p+'_'+lib+'_raw']['covered']))
    print('PASS: corrected states and contrasts, AF balance and paired estimates, '
          'matched deletions and intervals, BQ20 counts and denominators, Figure 2 data.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data', nargs='?', type=Path, default=Path(__file__).resolve().parent.parent/'data')
    try:
        main(parser.parse_args().data)
    except (OSError, ValueError, KeyError, ArithmeticError, csv.Error) as exc:
        raise SystemExit(f'FAIL: {exc}')

