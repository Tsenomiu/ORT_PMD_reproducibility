"""Pair each matched point estimate with its own interval, retaining both centres."""
import csv
import io
import math

N, T = 22, 2.07961384473
TOL = 1e-10


def require(test, msg):
    if not test:
        raise ValueError(msg)


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def group(lo, hi):
    return "negative" if hi < 0 else "positive" if lo > 0 else "includes_zero"


def reproduce(folder):
    deletion, points, seen = {}, {}, set()
    for r in read_tsv(folder / "matched_deletions.tsv"):
        k = (r["reference"], r["individual"], r["endpoint"], r["kind"])
        require(k not in deletion, ("duplicate", k))
        deletion[k] = [float(r[f"omit_chr{i}_pp"]) for i in range(1, N+1)]
        require(all(map(math.isfinite, deletion[k])), k)
    stream = io.StringIO()
    w = csv.writer(stream, delimiter="\t", lineterminator="\n")
    w.writerow(("reference individual endpoint kind full_pp full_95_lo_pp full_95_hi_pp "
                "full_interval bias_corrected_pp archived_95_lo_pp archived_95_hi_pp "
                "archived_interval jk_se_pp centre_shift_pp full_outside_archived "
                "zero_inclusion_changed correction_vs_raw mean_delete_pp min_delete_pp "
                "max_delete_pp n_delete_negative n_delete_zero n_delete_positive terms").split())
    for kind, count in [("state", 30), ("contrast", 46)]:
        path = folder / ("af_" + kind + "s.tsv")

        for r in read_tsv(path):
            name = r.get("id") or r["contrast_id"]
            person = r.get("individual") or name.split("_")[0]
            ref = r["ref"]
            k = (ref, person, name, kind)
            require(k not in seen and person in ("ORT15", "ORT16") and ref in ("global", "EAS"), k)
            seen.add(k)
            d = deletion[k]
            x = float(r["matched_pp"])
            if kind == "state":
                points[k] = [x]+d
                terms = name
            else:
                terms = r["terms"].split(",")
                require(all(t[0] in "+-" for t in terms), k)
                signed = [(1 if t[0] == "+" else -1, points[ref, person, t[1:], "state"])
                          for t in terms]
                for i, observed in enumerate([x]+d):
                    paired = math.fsum(sign * vector[i] for sign, vector in signed)
                    require(abs(paired-observed) < TOL, ("pairing", k, i))
                terms = " ".join(([terms[0][1:]] + [t[0]+" "+t[1:] for t in terms[1:]]))
            mean = math.fsum(d)/N
            se = math.sqrt((N-1)/N * math.fsum((y-mean)**2 for y in d))
            bc = N*x - (N-1)*mean
            half = T*se
            lo, hi = x-half, x+half
            a, b = float(r["matched_lo"]), float(r["matched_hi"])
            for col, v in (("se", se), ("bias_corrected", bc), ("lo", bc-half), ("hi", bc+half)):
                require(abs(float(r["matched_"+col])-v) < TOL, ("archived", k, col))
            changed = (lo <= 0 <= hi) != (a <= 0 <= b)
            is_raw = kind == "contrast" and name.endswith("_minus_raw")
            w.writerow([*k, x, lo, hi, group(lo, hi), float(r["matched_bias_corrected"]),
                        a, b, group(a, b), se, bc-x, int(not a <= x <= b), int(changed),
                        int(is_raw), mean, min(d), max(d), sum(y < 0 for y in d),
                        d.count(0), sum(y > 0 for y in d), terms])
        for ref in ("global", "EAS"):
            require(sum(k[0]==ref and k[3]==kind for k in seen)==count, (ref, kind))
    require(seen == set(deletion), "extra or missing endpoint")
    return stream.getvalue()



def build(folder):
    """Pivot the matched column from the 22 deletions per endpoint."""
    rows = {}
    for kind in ("state", "contrast"):
        for r in read_tsv(folder / ("af_" + kind + "_delete_one.tsv")):
            name = r.get("id") or r["contrast_id"]
            person = r.get("individual") or name.split("_")[0]
            key = (r["ref"], person, name, kind)
            c = int(r["omitted_chr"])
            series = rows.setdefault(key, {})
            require(1 <= c <= N and c not in series, (key, c))
            series[c] = float(r["matched_pp"])
    with (folder / "matched_deletions.tsv").open("x", newline="") as file:
        w = csv.writer(file, delimiter="\t", lineterminator="\n")
        w.writerow(["reference","individual","endpoint","kind"] +
                   [f"omit_chr{c}_pp" for c in range(1,N+1)])
        for key, series in rows.items():
            w.writerow([*key, *(series[c] for c in range(1,N+1))])
    table = reproduce(folder)
    with (folder / "matched_intervals.tsv").open("x", encoding="utf-8", newline="") as f:
        f.write(table)


if __name__ == "__main__":
    import argparse
    from pathlib import Path
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path, help="output directory of freq.py")
    build(ap.parse_args().directory)
