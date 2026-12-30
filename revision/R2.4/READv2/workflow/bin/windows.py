"""Read the focal PLINK calls and reproduce READ2 v2.01's 20-Mb windows."""
from panelcheck import _IDS


def require(test, message):
    if not test:
        raise ValueError(message)


def score(folder):
    """Return whole-genome QC and all windows, including zero-overlap windows.

    READ2.py lines 204-206 and 259-266 compare adjacent floor(bp / 20 Mb)
    values in input order. Its next slice starts at the previous end marker,
    including that marker a second time. Genome-wide counts do not repeat it.
    """
    with (folder / "cemetery.fam").open(encoding="utf-8") as fam:
        ids = []
        for line in fam:
            fields = line.split()
            require(len(fields) == 6, "malformed FAM")
            ids.append(fields[1])
    require(len(ids) == 22 and set(ids) == set(_IDS),
            "unexpected FAM cohort or duplicate IID")
    a, b = ids.index("ORT15"), ids.index("ORT16")
    width = (len(ids) + 3) // 4
    windows, by_chr, called = [], {}, {}
    repeats = joint_repeats = het_joint = markers = mismatch2 = overlap = 0
    previous_bin = None
    start_chr = start_bp = last_chr = last_bp = None
    last_n = last_d = window_n = window_d = 0

    def finish():
        windows.append(dict(window=len(windows) + 1, start_chr=start_chr,
                            start_bp=start_bp, end_chr=last_chr, end_bp=last_bp,
                            overlap=window_n, mismatch=window_d / 2,
                            raw_p0=window_d / 2 / window_n if window_n else None))

    with (folder / "cemetery.bed").open("rb") as bed, (
            folder / "cemetery.bim").open(encoding="utf-8") as bim:
        require(bed.read(3) == b"\x6c\x1b\x01", "expected SNP-major PLINK BED")
        for line in bim:
            fields = line.split()
            require(len(fields) == 6, "malformed BIM")
            chrom, bp = int(fields[0]), int(fields[3])
            require(1 <= chrom <= 22 and bp > 0, "invalid autosomal coordinate")
            block = bp // 20000000
            if previous_bin is None:
                start_chr, start_bp = chrom, bp
            elif block != previous_bin:
                finish()
                start_chr, start_bp = last_chr, last_bp
                window_n, window_d = last_n, last_d
                repeats += 1
                joint_repeats += last_n
            record = bed.read(width)
            require(len(record) == width, "short BED relative to BIM")
            x = (record[a // 4] >> (2 * (a % 4))) & 3
            y = (record[b // 4] >> (2 * (b % 4))) & 3
            # On disk 01 is missing and 10 is heterozygous. Missing overrides
            # heterozygosity. Two heterozygotes count as half a mismatch too.
            last_n, last_d = 0, 0
            if x != 1 and y != 1:
                last_n = 1
                if x == 2 or y == 2:
                    last_d = 1
                    het_joint += 1
                elif x != y:
                    last_d = 2
            markers += 1
            by_chr[chrom] = by_chr.get(chrom, 0) + 1
            called[chrom] = called.get(chrom, 0) + last_n
            overlap += last_n
            mismatch2 += last_d
            window_n += last_n
            window_d += last_d
            last_chr, last_bp, previous_bin = chrom, bp, block
        require(not bed.read(1), "extra BED data relative to BIM")
    require(markers and overlap, "empty panel or no joint focal calls")
    finish()
    require(sum(w["overlap"] for w in windows) == overlap + joint_repeats,
            "window counts do not reconcile with boundary repeats")
    qc = dict(markers=markers, overlap=overlap, mismatch=mismatch2 / 2,
              raw_p0=mismatch2 / 2 / overlap, chromosomes=sorted(by_chr),
              markers_by_chromosome=by_chr, joint_by_chromosome=called,
              het_joint=het_joint, boundary_repeats=repeats,
              joint_boundary_repeats=joint_repeats)
    return qc, windows
