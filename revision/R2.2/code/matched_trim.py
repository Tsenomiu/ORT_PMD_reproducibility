"""Rebuild Table S12B from per-autosome counts. Python 3.11+, standard library."""
import argparse
import hashlib
import json
import re
import runpy
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / 'data' / 'matched_trim'
A = ROOT.parent
lib = runpy.run_path(str(A / 'R2.1' / 'verify.py'))
require, indexed, close, checkrow, rate, pooled, jack, KEYS, PEOPLE, N = (
    lib[k] for k in 'require indexed close checkrow rate pooled jack KEYS PEOPLE N'.split())
C = sorted(lib['CH'])
STATES = ('trim3p10', 'trim5')
DRAWS = ('r01', 'r02', 'r03')
TABLE = A / 'Display_tables' / 'si_18_S12B.tsv'


def digests(row, *fields):
    for col in fields:
        require(re.fullmatch('[0-9a-f]{64}', row[col]), ('digest', col))


def check_inputs():
    qc = json.loads((D / 'QC.json').read_text(encoding='utf-8'))
    for field, value in dict(status='PASS', comparisons=264, contrasts=6, autosomes=22,
                            eligible=N, paired_deletions=132, trim5_counts_reproduced=6).items():
        require(qc[field] == value, field)
    require(qc['source']['check.cpp'] == hashlib.sha256((ROOT / 'code' / 'check.cpp').read_bytes()).hexdigest(),
            'key-checking source')
    files = indexed(D / 'reindexed.tsv', 6, 'draw', 'person')
    require(len({r['vcf_sha256'] for r in files.values()}) == 6, 'repeated comparator')
    shared = indexed(D / 'shared_digests.tsv', 264, 'person', 'chrom', 'name')
    keys = indexed(D / 'marker_keys.tsv', 132, 'draw', 'person', 'chrom')
    panel = indexed(lib['D'] / 'common_eligibility.tsv', 44, 'person', 'chr')
    for i, p in enumerate(PEOPLE):
        for c in map(str, C):
            # Shared panel, Trim-5 and 3′-only-10, plus tabix indexes.
            for j in (0, 3, 6):
                for suffix in ('', '.tbi'):
                    digests(shared[p, c, f'common{9*i+j}.vcf.gz{suffix}'], 'sha256')
        for d in DRAWS:
            digests(files[d, p], 'vcf_sha256', 'rebuilt_tbi_sha256')
            for c in map(str, C):
                m, ref = keys[d, p, c], panel[p, c]
                digests(m, 'vcf_sha256')
                require(int(m['rows']) - int(m['duplicates']) == int(m['unique']) ==
                        int(m['eligible']) + int(m['without_bin']), (d, p, c))
                # The imputed inputs have four duplicate records. The reference
                # panel has a fifth repeated key on chr12; it is not repeated
                # in these inputs. Check pre-collapse rows against input overlap.
                require(int(m['duplicates']) == int(int(c) in (8, 12, 14, 17)), (d, p, c, 'duplicates'))
                for k, refkey in zip(('rows', 'unique', 'without_bin', 'eligible'),
                                     ('submitted_overlap', 'shared_unique', 'no_AF_bin', 'eligible')):
                    require(m[k] == ref[refkey], (d, p, c, k))
    return keys


def rebuild():
    keys = check_inputs()
    chrom = indexed(D / 'chromosomes.tsv', 264, 'draw', 'person', 'state', 'chrom')
    totals = indexed(D / 'matched_nrd.tsv', 12, 'draw', 'person', 'state')
    contrasts = indexed(D / 'paired_jackknife.tsv', 6, 'draw', 'person')
    omitted = indexed(D / 'leave_one_out.tsv', 132, 'draw', 'person', 'omitted_chr')
    native = indexed(lib['D'] / 'paired_jackknife.tsv', 2, 'person')
    depth = {d: indexed(ROOT / 'data' / 'depth' / d / 'depth_nrd.tsv', 8,
                        'person', 'state') for d in DRAWS}
    lines = ['Individual\tDraw\tDiscordant\tDenominator\t3′-only-10 (%)\tTrim-5 (%)\tDiff. (pp)\tCentre\tSE\tPaired 95% CI']
    reductions = {}
    for p in PEOPLE:
        changes = []
        for d in DRAWS:
            amounts = {}
            margins = {}
            for state in STATES:
                block = {c: chrom[d, p, state, str(c)] for c in C}
                amounts[state] = {}
                for c, row in block.items():
                    require(row['eligible'] == keys[d, p, str(c)]['eligible'], (d, p, state, c))
                    amounts[state][c] = checkrow(row, 'errors', 'denom', 'NRD_pct')
                    # The two comparisons use the same full-UDG genotype calls.
                    counts = tuple(int(row[g+'_match']) + int(row[g+'_error']) for g in ('RR', 'RA', 'AA'))
                    require(margins.setdefault(c, counts) == counts, (d, p, c, 'comparator'))
                total = totals[d, p, state]
                require(int(total['eligible']) == N, (d, p, state))
                for k in KEYS:
                    require(sum(int(x[k]) for x in block.values()) == int(total[k]), (d, p, state, k))
                require(checkrow(total, 'errors', 'denom', 'NRD_pct') == pooled(amounts[state]),
                        (d, p, state, 'NRD'))

            a, b = (amounts[state] for state in STATES)
            prev = depth[d][p, 'trim5']
            require(all(prev[k] == totals[d, p, 'trim5'][k] for k in KEYS), (d, p, 'S12A counts'))
            require(checkrow(prev, 'matched_errors', 'matched_den', 'matched_pct') == pooled(b),
                    (d, p, 'S12A Trim-5'))
            ref = contrasts[d, p]
            require((ref['A'], ref['B']) == STATES, (d, p, 'direction'))
            d_loo = {c: omitted[d, p, str(c)]['A_minus_B_pp'] for c in C}
            obs, centre, se, low, high = jack(a, b, ref, d_loo)
            close(obs, ref['A_minus_B_pp'], 1e-11)
            changes.append(-obs)
            require(float(native[p,]['A_minus_B_pp']) < obs < 0 and high < 0, (d, p, 'direction vs native'))
            num, den = pooled(a)
            line = (f'{p}\t{int(d[1:])}\t{num:,}\t{den:,}\t{rate(pooled(a)):.4f}\t{rate(pooled(b)):.4f}'
                    f'\t{obs:.3f}\t{centre:.3f}\t{se:.3f}\t{low:.3f} to {high:.3f}')
            lines.append(line.replace('-', '−'))
        reductions[p] = f'{min(changes):.2f}–{max(changes):.2f}'
    return '\n'.join(lines) + '\n', reductions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--print-table', action='store_true', help='write only the rebuilt TSV to stdout')
    args = parser.parse_args()
    text, reductions = rebuild()
    if args.print_table:
        print(text, end='')
        return
    require(text.splitlines() == TABLE.read_text(encoding='utf-8').splitlines(), 'S12B display')
    require(reductions == {'ORT15': '0.51–0.55', 'ORT16': '0.34–0.37'}, 'Section 3.3')
    print('PASS: S12B, 264 chromosome rows, 12 pooled NRDs, six S12A controls, 132 paired omissions, six CIs.')
    print('NRD reductions vs Trim-5 (pp):', reductions)


if __name__ == '__main__':
    main()
