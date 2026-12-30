"""Bridge R2.5's 67-resource template to R2.2's two external panel consumers."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

def check(good, message):
    if not good:
        raise ValueError(message)

def prepare(archive, input_root=None):
    template = archive / "R2.5/workflow/resource.template.json"
    bundle = json.loads(template.read_text(encoding="utf-8"))
    cross = json.loads((archive/"R2.5/data/POSTHOC_QC.json").read_text(encoding="utf-8"))
    check(bundle["original_manifest_sha256"] == cross["resource_manifest_sha256"], "Manifest mismatch")
    chrom = bundle["chromosomes"]
    check(set(chrom) == set(map(str, range(1,23))), "Autosomes")
    want = {k: v["exact_join_markers"] for k,v in chrom.items()}
    for arm in ("thin", "depth"):
        for draw in ("r01", "r02", "r03"):
            file = archive/"R2.2/data"/arm/draw/"panel_qc.tsv"
            with file.open(encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            check(len(rows) == 22 and
                  all(int(r["expected"]) == int(r["observed"]) == want[r["chromosome"]] for r in rows)
                  and {r["chromosome"] for r in rows} == set(chrom), file)
    check(sum(want.values()) == 1100313, "Marker count")
    bundle["totals"] = {"exact": sum(want.values())}
    names = set()

    def resolve(item, name, hash_field):
        prefix = "$" + "{ROOT}/ancIBD/resources/"
        path = item[name]
        expected = item[hash_field]
        check(path.startswith(prefix) and Path(path).name == path[len(prefix):] and
              len(expected) == 64 and all(x in "0123456789abcdef" for x in expected), name)
        check(path not in names, "Duplicate file")
        names.add(path)
        if input_root is not None:
            file = input_root/"ancIBD/resources"/Path(path).name
            with file.open('rb') as handle:
                check(hashlib.file_digest(handle, 'sha256').hexdigest() == expected, file.name)
            item[name] = str(file)

    resolve(bundle,"map_output","map_output_sha256")
    for item in chrom.values():
        for name in ("marker", "af", "map_positions"):
            resolve(item, name+"_path", name+"_sha256")
    check(len(names)==67, "Resource count")
    return bundle

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--root", type=Path, help="folder containing ancIBD/resources (same as R2.5)")
    parser.add_argument("--out", type=Path, help="new private resource JSON for R2.2")
    args = parser.parse_args()
    if args.root is None and args.out is None:
        prepare(args.archive)
        print("PASS: template and six panel-QC ledgers agree (22 autosomes, 1,100,313 markers, "
              "67 file specifications). External files not opened.")
        return
    if args.root is None or args.out is None:
        parser.error("Supply both --root and --out, or neither for a metadata check.")
    result = prepare(args.archive, args.root.resolve(strict=True))
    with args.out.open("x", encoding="utf-8") as handle:
        json.dump(result, handle, sort_keys=True, indent=2)
        handle.write("\n")
    print("PASS: 67 external resources matched their recorded SHA-256; wrote private R2.2 JSON.")

if __name__ == "__main__":
    main()
