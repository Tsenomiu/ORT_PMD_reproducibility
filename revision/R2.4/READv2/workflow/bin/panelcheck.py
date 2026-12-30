"""Stream the ordered AADR targets and PLINK calls; return aggregate counts only."""

_TOTAL = {"allsites": 1150639, "transversions": 228560}
_TV = {"AC", "CA", "AT", "TA", "CG", "GC", "GT", "TG"}
_NON_AUTO = {"X", "Y", "XY", "M", "MT", "23", "24", "25", "26"}
_IDS = ["ANON%02d" % i for i in range(1, 23)]
_IDS[9:11] = ["ORT15", "ORT16"]


def _targets(lines, panel):
    previous = (0, 0)
    for i, line in enumerate(lines, 1):
        fields = line.split()
        if len(fields) != 6:
            raise ValueError("malformed SNP reference row %d" % i)
        marker, chrom, _, bp, ref, alt = fields
        if chrom in _NON_AUTO:
            continue
        chrom, bp = int(chrom), int(bp)
        if not (1 <= chrom <= 22 and bp > 0 and (chrom, bp) > previous):
            raise ValueError("invalid or unordered reference coordinate at row %d" % i)
        previous = (chrom, bp)
        ref, alt = ref.upper(), alt.upper()
        if panel == "transversions" and ref + alt not in _TV:
            continue
        yield chrom, bp, marker, ref, alt


def check(prefix, panel, snp, depth):
    """Validate one PLINK fileset against the original array and pileup joint counts.

    prefix and snp are Paths; depth is indexed by integer chromosome. Only
    the pre-PLINK call sets may have sex/mitochondrial rows. Read their BED
    bytes too to preserve alignment. For 22 samples each record uses six
    bytes, with four unused high bits at the end.
    """
    if panel not in _TOTAL:
        raise ValueError("unknown panel")
    with prefix.with_name(prefix.name + ".fam").open(encoding="utf-8") as fam:
        fields = [line.split() for line in fam]
    if any(len(f) != 6 for f in fields) or [f[1] for f in fields] != _IDS:
        raise ValueError("unexpected FAM sample IDs/order")

    counts = [dict(chrom=c, markers=0, any_called=0, ort15=0, ort16=0,
                   joint=0, mismatch=0) for c in range(1, 23)]
    with snp.open(encoding="utf-8") as reference, \
            prefix.with_name(prefix.name + ".bim").open(encoding="utf-8") as bim, \
            prefix.with_name(prefix.name + ".bed").open("rb") as bed:
        if bed.read(3) != b"\x6c\x1b\x01":
            raise ValueError("not a variant-major BED")
        targets = _targets(reference, panel)
        for i, line in enumerate(bim, 1):
            fields = line.split()
            record = bed.read(6)
            if len(fields) != 6 or len(record) != 6:
                raise ValueError("malformed BIM or short BED at row %d" % i)
            chrom, marker, _, bp, a1, a2 = fields
            if chrom in _NON_AUTO:
                if prefix.name == "cemetery":
                    raise ValueError("non-autosomal marker after PLINK at row %d" % i)
                continue
            chrom, bp = int(chrom), int(bp)
            target = next(targets, None)
            if target is None or target[:3] != (chrom, bp, marker):
                raise ValueError("unexpected %s marker, order or ID at BIM row %d (%d:%d)"
                                 % (panel, i, chrom, bp))
            alleles = (a1.upper(), a2.upper())
            if alleles != target[3:] and alleles[::-1] != target[3:]:
                raise ValueError("incompatible %s alleles at %d:%d" % (panel, chrom, bp))

            # Zero-based indices 9 and 10. PLINK 01 is missing, 10 is diploid het.
            x, y = (record[2] >> 2) & 3, (record[2] >> 4) & 3
            if x == 2 or y == 2:
                raise ValueError("heterozygous focal pseudo-haploid call at %d:%d"
                                 % (chrom, bp))
            row = counts[chrom - 1]
            row["markers"] += 1
            if record[:5] != b"\x55" * 5 or (record[5] & 15) != 5:
                row["any_called"] += 1
            row["ort15"] += int(x != 1)
            row["ort16"] += int(y != 1)
            if x != 1 and y != 1:
                row["joint"] += 1
                row["mismatch"] += int(x != y)
        if bed.read(1):
            raise ValueError("extra BED bytes after final marker")
        missing = next(targets, None)
        if missing is not None:
            raise ValueError("truncated %s panel: first missing target %d:%d"
                             % (panel, missing[0], missing[1]))

    if sum(r["markers"] for r in counts) != _TOTAL[panel]:
        raise ValueError("unexpected %s autosomal marker count" % panel)
    for row in counts:
        c = row["chrom"]
        if not 0 < row["joint"] <= depth.get(c, 0):
            raise ValueError("absent or excess focal overlap on %s chromosome %d" % (panel, c))
    return counts
