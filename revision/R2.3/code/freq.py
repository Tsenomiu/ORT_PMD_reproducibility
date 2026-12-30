#!/usr/bin/env python3
"""Frequency-balanced DeltaALT on exact recorded panel frequency strata.

All AF-assigned rows are eligible upstream and ambiguously assigned AFs must
already be excluded.  Within an individual-state-reference, an observation in
class C and stratum k receives weight min(D_k,T_k)/C_k.  Re-estimate weights
after each autosome omission. Paired contrasts share the deletion, not sites
or state-specific target distributions. These are within-genome intervals.
"""
import csv
import json
import math
from contextlib import ExitStack
from pathlib import Path
import sys


REFS = {'global': 5008, 'EAS': 1000000000}
CHROMS = tuple(range(1, 23))
N = len(CHROMS)
CRITICAL = 2.07961384473  # t.ppf(0.975, 21), as in primary jackknife output
PEOPLE = ('ORT15', 'ORT16')
LIBS = {'fu': ('raw', 'trim5', 'rescale5', 'rescale12', 'bamrefine5'),
        'nu': ('raw', 'trim5', 'trim10', 'rescale5', 'rescale10', 'rescale12',
               'bamrefine5', 'bamrefine10', 'trim3p5', 'trim3p10')}
STATES = tuple(f'{person}_{lib}_{tr}' for person in PEOPLE
               for lib, treatments in LIBS.items() for tr in treatments)
CONTRASTS = {
    'raw_nu_minus_raw_fu': (('nu_raw', 1), ('fu_raw', -1)),
    'nu_bamrefine5_minus_rescale5': (('nu_bamrefine5', 1), ('nu_rescale5', -1)),
}
for method in ('rescale5', 'rescale12'):
    CONTRASTS[method + '_shift_nu_minus_fu'] = (
        ('nu_' + method, 1), ('nu_raw', -1), ('fu_' + method, -1), ('fu_raw', 1))
for lib, treatments in LIBS.items():
    for treatment in treatments[1:]:
        CONTRASTS[lib + '_' + treatment + '_minus_raw'] = (
            (lib + '_' + treatment, 1), (lib + '_raw', -1))
    for longer in (('rescale12',) if lib == 'fu' else ('rescale12', 'rescale10')):
        CONTRASTS[lib + '_' + longer + '_minus_rescale5'] = (
            (lib + '_' + longer, 1), (lib + '_rescale5', -1))
for left, right in (('trim3p5', 'trim5'), ('trim3p10', 'trim5'), ('trim3p10', 'trim10')):
    CONTRASTS[left + '_minus_' + right] = (('nu_' + left, 1), ('nu_' + right, -1))

METRICS = ('unmatched', 'matched', 'shift', 'support')
ZERO = (0, 0., 0, 0.)
COUNTS = ('D', 'Dsum', 'T', 'Tsum', 'matched_D', 'matched_T', 'shared_codes',
          'overlap_weight', 'ess_D', 'ess_T', 'af_D', 'af_T', 'matched_af_D', 'matched_af_T')
BALANCE = ('D_codes', 'T_codes', 'unsupported_D', 'unsupported_T',
           'support_D_pct', 'support_T_pct', 'weight_D_pct', 'weight_T_pct',
           'af_diff', 'matched_af_diff', 'tv_distance', 'matched_tv_distance',
           'D_pct', 'T_pct', 'support_D_alt_pct', 'support_T_alt_pct',
           'matched_D_pct', 'matched_T_pct')
MAIN = tuple(m + suffix for m in METRICS for suffix in ('_pp', '_lo', '_hi'))
EXTRA = tuple(m + suffix for m in METRICS for suffix in ('_se', '_bias_corrected'))
POINTS = tuple(m + '_pp' for m in METRICS)


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def load(directory, sid):
    path = directory / (sid + '.freq.tsv')
    data = {ref: {c: {} for c in CHROMS} for ref in REFS}
    with path.open(newline='') as f:
        reader = csv.reader(f, delimiter='\t')
        check(next(reader, []) == 'id ref chr code D Dsum T Tsum'.split(),
              str(path) + ': invalid header')
        for num, fields in enumerate(reader, 2):
            name, ref, chrom, k, d, ds, t, ts = fields
            chrom, k = int(chrom), int(k)
            d, ds, t, ts = int(d), float(ds), int(t), float(ts)
            if (name != sid or ref not in REFS or chrom not in data[ref]
                    or not 0 <= k <= REFS[ref] or k in data[ref][chrom]
                    or not 0 <= ds <= d or not 0 <= ts <= t or d + t == 0):
                raise ValueError(f'{path}:{num}: invalid or duplicate frequency stratum')
            data[ref][chrom][k] = (d, ds, t, ts)
    return data


def totals(rows):
    keys = sorted(set().union(*rows.values()))
    result = {}
    for k in keys:
        values = [by_chr[k] for by_chr in rows.values() if k in by_chr]
        result[k] = (sum(v[0] for v in values), math.fsum(v[1] for v in values),
                     sum(v[2] for v in values), math.fsum(v[3] for v in values))
    return result


def estimate(all_rows, omit, scale, where):
    # Keys are exact AC values (global) or recorded billionths (EAS).
    # Recompute support and both class weights for each deletion.
    strata = []
    shared = []
    for k, (d, ds, t, ts) in all_rows.items():
        od, ods, ot, ots = omit.get(k, ZERO)
        d, ds, t, ts = d - od, ds - ods, t - ot, ts - ots
        if d + t == 0:
            continue
        if d == 0:
            ds = 0.
        if t == 0:
            ts = 0.
        if not (-1e-8 <= ds <= d + 1e-8 and -1e-8 <= ts <= t + 1e-8):
            raise ValueError(where + ': invalid deleted sum')
        ds = min(d, max(0., ds))
        ts = min(t, max(0., ts))
        strata.append((k, d, ds, t, ts))
        if d and t:
            shared.append((k, d, ds, t, ts, min(d, t)))
    check(shared, where + ': no overlapping AF strata')
    nd = sum(v[1] for v in strata)
    sd = math.fsum(v[2] for v in strata)
    nt = sum(v[3] for v in strata)
    st = math.fsum(v[4] for v in strata)
    md = sum(v[1] for v in shared)
    mt = sum(v[3] for v in shared)
    w = sum(v[5] for v in shared)
    ess_d = w * w / math.fsum(v[5] * v[5] / v[1] for v in shared)
    ess_t = w * w / math.fsum(v[5] * v[5] / v[3] for v in shared)
    check(0 < w <= min(md, mt) and w - 1e-7 <= ess_d <= md + 1e-7
          and w - 1e-7 <= ess_t <= mt + 1e-7, where + ': invalid weighted ESS')
    afd = sum(v[0] * v[1] for v in strata) / (nd * scale)
    aft = sum(v[0] * v[3] for v in strata) / (nt * scale)
    # Reconstruct weighted stratum masses independently for the balance audit.
    mass_d = [(v[5] / v[1]) * v[1] for v in shared]
    mass_t = [(v[5] / v[3]) * v[3] for v in shared]
    mafd = math.fsum(v[0] * z for v, z in zip(shared, mass_d)) / (w * scale)
    maft = math.fsum(v[0] * z for v, z in zip(shared, mass_t)) / (w * scale)
    tv = 0.5 * math.fsum(abs(v[1] / nd - v[3] / nt) for v in strata)
    mtv = math.fsum(abs(a - b) for a, b in zip(mass_d, mass_t)) / (2 * w)
    check(abs(mafd - maft) < 1e-12 and mtv < 1e-12
          and all(abs(math.fsum(z) / w - 1) < 1e-12 for z in (mass_d, mass_t)),
          where + ': weighted frequencies are not balanced')
    dp, tp = 100 * sd / nd, 100 * st / nt
    sdp = 100 * math.fsum(v[2] for v in shared) / md
    stp = 100 * math.fsum(v[4] for v in shared) / mt
    mdp = 100 * math.fsum((v[5] / v[1]) * v[2] for v in shared) / w
    mtp = 100 * math.fsum((v[5] / v[3]) * v[4] for v in shared) / w
    return {
        'D': nd, 'Dsum': sd, 'T': nt, 'Tsum': st, 'matched_D': md, 'matched_T': mt,
        'shared_codes': len(shared), 'overlap_weight': w, 'ess_D': ess_d, 'ess_T': ess_t,
        'af_D': afd, 'af_T': aft, 'matched_af_D': mafd, 'matched_af_T': maft,
        'D_codes': sum(v[1] > 0 for v in strata), 'T_codes': sum(v[3] > 0 for v in strata),
        'unsupported_D': nd - md, 'unsupported_T': nt - mt,
        'support_D_pct': 100 * md / nd, 'support_T_pct': 100 * mt / nt,
        'weight_D_pct': 100 * w / nd, 'weight_T_pct': 100 * w / nt,
        'af_diff': afd - aft, 'matched_af_diff': mafd - maft,
        'tv_distance': tv, 'matched_tv_distance': mtv,
        'D_pct': dp, 'T_pct': tp, 'support_D_alt_pct': sdp, 'support_T_alt_pct': stp,
        'matched_D_pct': mdp, 'matched_T_pct': mtp, 'unmatched_pp': dp - tp,
        'matched_pp': mdp - mtp, 'shift_pp': (mdp - mtp) - (dp - tp),
        'support_pp': sdp - stp,
    }


def jackknife(full, deleted):
    check(len(deleted) == N, 'Invalid number of paired chromosome deletions')
    out = dict(full)
    for m in METRICS:
        values = [row[m + '_pp'] for row in deleted]
        mean = math.fsum(values) / N
        center = N * full[m + '_pp'] - (N - 1) * mean
        se = math.sqrt((N - 1) / N * math.fsum((x - mean)**2 for x in values))
        check(math.isfinite(center) and math.isfinite(se), 'Invalid jackknife')
        out[m + '_bias_corrected'] = center
        out[m + '_se'] = se
        out[m + '_lo'] = center - CRITICAL * se
        out[m + '_hi'] = center + CRITICAL * se
    return out


def combine(points, terms, deletion):
    return {col: math.fsum(sign * points[sid][deletion][col] for sid, sign in terms)
            for col in POINTS}


def run(directory, output):
    check(len(STATES) == 30 and len(CONTRASTS) == 23, 'State or comparison mismatch')
    output.mkdir(exist_ok=True, parents=True)
    qc = {
        'status': 'passed', 'reference_scales': REFS,
        'interval': 'Full estimate; bias-corrected paired LOCO center +/- t(0.975,21) SE',
        'n_blocks': N, 'critical_t': CRITICAL,
        'matching': 'Exact recorded codes. Per-class mass=min(D_k,T_k); deterministic re-match after deletion.',
        'support': 'matched_D/T are counts in shared strata before weighting. support_pp is their unweighted contrast.',
        'unmatched': 'Unweighted D minus T, all AF-assigned eligible sites in this state/reference.',
        'shift': 'Matched minus unmatched; same signed contrast applied within each chromosome deletion.',
        'balance': 'AF as proportion, tv_distance=half L1 distance between normalized AF-code distributions.',
        'ess': 'Per-class Kish effective site count, not a sample size for independent inference.',
        'limitations': 'State-specific AF distributions; paired autosomes are not matched-site or biological replicates.',
        'refs': {},
    }
    points = {ref: {} for ref in REFS}
    rows_written = {}
    with ExitStack() as stack:
        def writer(name, cols):
            f = stack.enter_context((output / name).open('x', newline=''))
            table = csv.writer(f, delimiter='\t', lineterminator='\n')
            table.writerow(cols)
            rows_written[name] = 0

            def write(row):
                table.writerow([format(row[k], '.16g') if isinstance(row[k], float)
                                else row[k] for k in cols])
                rows_written[name] += 1
            return write

        scols = ('ref', 'id')
        ccols = ('ref', 'individual', 'contrast_id')
        states = writer('af_states.tsv', scols + COUNTS + MAIN + BALANCE + EXTRA)
        cds = writer('af_contrasts.tsv', ccols + MAIN + EXTRA + ('terms',))
        dr = writer('af_state_delete_one.tsv',
                    scols + ('omitted_chr',) + POINTS + COUNTS + BALANCE)
        dc = writer('af_contrast_delete_one.tsv', ccols + ('omitted_chr',) + POINTS)
        for sid in STATES:
            data = load(directory, sid)
            for ref, scale in REFS.items():
                rows = data[ref]
                total = totals(rows)
                stats = [estimate(total, {} if c == 0 else rows[c], scale, f'{ref}:{sid}:{c}')
                         for c in range(N + 1)]
                result = jackknife(stats[0], stats[1:])
                states(dict(result, ref=ref, id=sid))
                points[ref][sid] = [{k: row[k] for k in POINTS} for row in stats]
                for c in CHROMS:
                    dr(dict(stats[c], ref=ref, id=sid, omitted_chr=c))
                summary = qc['refs'].setdefault(ref, {
                    'input_strata': 0, 'max_abs_matched_af_diff': 0,
                    'max_matched_tv_distance': 0, 'min_weight_including_deletions': None,
                    'absent_chromosomes': {},
                })
                summary['input_strata'] += sum(len(rows[c]) for c in CHROMS)
                if any(not rows[c] for c in CHROMS):
                    summary['absent_chromosomes'][sid] = [c for c in CHROMS if not rows[c]]
                for row in stats:
                    summary['max_abs_matched_af_diff'] = max(summary['max_abs_matched_af_diff'],
                                                             abs(row['matched_af_diff']))
                    summary['max_matched_tv_distance'] = max(summary['max_matched_tv_distance'],
                                                              row['matched_tv_distance'])
                    key = 'min_weight_including_deletions'
                    if summary[key] is None or summary[key] > row['overlap_weight']:
                        summary[key] = row['overlap_weight']
            del data, rows, total, stats
        for ref in REFS:
            for person in PEOPLE:
                for name, terms in CONTRASTS.items():
                    signed = [(person + '_' + key, sign) for key, sign in terms]
                    label = ','.join(('+' if sign > 0 else '-') + key for key, sign in signed)
                    base = {'ref': ref, 'individual': person, 'contrast_id': name}
                    full = combine(points[ref], signed, 0)
                    deletions = [combine(points[ref], signed, c) for c in CHROMS]
                    for c, row in zip(CHROMS, deletions):
                        dc(dict(row, omitted_chr=c, **base))
                    cds(dict(jackknife(full, deletions), terms=label, **base))
    check(rows_written == {'af_states.tsv': 60, 'af_contrasts.tsv': 92,
                           'af_state_delete_one.tsv': 1320, 'af_contrast_delete_one.tsv': 2024},
          'Incomplete output set')
    qc['output_rows'] = rows_written
    with (output / 'af_QC.json').open('x') as handle:
        json.dump(qc, handle, sort_keys=True, indent=2, allow_nan=False)
        handle.write('\n')


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('usage: freq.py DATA_DIR OUTPUT_DIR')
    run(Path(sys.argv[1]), Path(sys.argv[2]))
