"""Test rejection of unsorted reference coordinates and incomplete jackknife data.
Synthetic marker rows and one truncated copy of the estimate table; no cohort or genotype files required.
"""
from pathlib import Path
import tempfile, sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'READv2/workflow/bin'))
import panelcheck
sys.path.insert(0,str(here/'TKGWV2/workflow/bin'))
import intervals

def rejects(fn,exc,phrase):
    try:
        fn()
    except exc as e:
        if phrase not in str(e):
            raise
        return
    raise ValueError("Invalid input unexpectedly accepted")

coords=["m%d %d 0 20 A T"%(c,c) for c in range(1,23)]
if len(list(panelcheck._targets(coords,'allsites')))!=22:
    raise ValueError("autosome count")
bad=coords[:18]+coords[19:20]+coords[18:19]+coords[20:]
rejects(lambda:list(panelcheck._targets(bad,'allsites')),ValueError,"unordered reference")
rejects(lambda:list(panelcheck._targets(coords+[coords[-1]],'allsites')),ValueError,"unordered reference")
if list(panelcheck._targets(["m 1 0 20 G A"],'transversions')):
    raise ValueError("transition retained")
with tempfile.TemporaryDirectory() as temp:
    target=Path(temp)/'estimates.tsv'
    lines=(here/'TKGWV2/estimates.tsv').read_text().splitlines()
    target.write_text('\n'.join(lines[:-1])+'\n')
    rejects(lambda:intervals.read_estimates(target), ValueError, "")
print("PASS: rejected out-of-order and duplicate positions, excluded a transition, detected a missing chromosome deletion")
