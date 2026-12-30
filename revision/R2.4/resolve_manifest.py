"""Resolve an inputs.template.json without modifying it; no data are transmitted."""
import json
from pathlib import Path
import sys

if len(sys.argv)!=4:
    raise SystemExit("Arguments: workflow/inputs.template.json AUTHORIZED_INPUT_FOLDER NEW_JSON")
src,root,dest=map(Path,sys.argv[1:])
root=root.resolve(strict=True)
if not root.is_dir():
    raise ValueError("Expected input directory")
v=json.loads(src.read_text().replace("$"+"{ROOT}",json.dumps(str(root))[1:-1]))
with dest.open("x") as f:
    json.dump(v,f,indent=2)
    f.write("\n")
