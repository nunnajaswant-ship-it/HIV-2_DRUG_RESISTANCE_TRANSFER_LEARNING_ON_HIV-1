"""Structural context of the 20 Raugi mutations.

Use: 3EBZ = HIV-2 protease + darunavir (017), 1.20 A
     3S45 = HIV-2 protease + amprenavir (478), 1.51 A
     1MUI = HIV-1 protease + lopinavir (map 1:1 numbering)
Compute min heavy-atom distance from each mutation site to the ligand.
"""
import json, math
from pathlib import Path

ROOT = Path(r"D:\desktop\BIO PROJECT HIV-2")
STR = ROOT / "RESCUE" / "journal_render" / "structures"

def load(pdb):
    """return {chain: {resseq: [(atom, x,y,z)]}}, ligand atoms by resname."""
    prot = {}
    lig = {}
    for l in open(pdb):
        if l.startswith(("ATOM", "HETATM")):
            atom = l[12:16].strip()
            resn = l[17:20].strip()
            chain = l[21]
            resi = int(l[22:26])
            x = float(l[30:38]); y = float(l[38:46]); z = float(l[46:54])
            el = l[76:78].strip()
            if l.startswith("ATOM") or resn in ("017", "478", "KNI", "AB1", "ROC"):
                prot.setdefault(chain, {}).setdefault(resi, []).append((atom, x, y, z))
            if l.startswith("HETATM") and resn not in ("HOH", "NA", "CL", "ZN", "IMD"):
                lig.setdefault(resn, []).append((x, y, z))
    return prot, lig

for name in ("3EBZ", "3S45", "1MUI"):
    prot, lig = load(STR / f"{name}.pdb")
    print(name, "| chains:", {k: len(v) for k, v in prot.items()},
          "| ligands:", {k: len(v) for k, v in lig.items()})

# positions of the 20 Raugi mutations (from raugi_parsed)
P = json.loads(Path(r"C:\Users\nunna\AppData\Local\Temp\opencode\raugi_parsed.json").read_text())
WT = ("PQFSLWKRPVVTAYIEGQPVEVLLDTGADDSIVAGIELGNNYSPKIVGGIGGFINTKEYKNV"
      "EIEVLNKKVRATIMTGDTPINIFGRNILTSLGMSLNL")

def muts(seq):
    return [(i + 1, WT[i], seq[i]) for i in range(len(WT)) if seq[i] != WT[i]]

from collections import defaultdict
pos2muts = defaultdict(set)
for c in P:
    for p, w, a in muts(c["seq"]):
        pos2muts[p].add(f"{w}{p}{a}")

print()
print("mutation positions:", sorted(pos2muts))

def dist_to_lig(prot, lig, chain="A"):
    out = {}
    for pos in sorted(pos2muts):
        if pos not in prot[chain]:
            out[pos] = None; continue
        best = 999.0
        for (_, x, y, z) in prot[chain][pos]:
            for (lx, ly, lz) in lig:
                d = math.sqrt((x-lx)**2 + (y-ly)**2 + (z-lz)**2)
                if d < best: best = d
        out[pos] = round(best, 2)
    return out

p3e, l3e = load(STR / "3EBZ.pdb")
d_drv = dist_to_lig(p3e, l3e["017"])
p3s, l3s = load(STR / "3S45.pdb")
d_apv = dist_to_lig(p3s, l3s["478"])
p1m, l1m = load(STR / "1MUI.pdb")
lig1 = list(l1m.keys())
print("1MUI ligands:", lig1)
d_lpv = None
for k in l1m:
    if len(l1m[k]) > 10:
        d_lpv = dist_to_lig(p1m, l1m[k], chain="A")
        print("using 1MUI ligand", k, len(l1m[k]), "atoms")
        break

print()
print("%-6s %-10s %8s %8s %8s" % ("pos", "muts", "DRV3EBZ", "APV3S45", "LPV1MUI"))
rows = []
for pos in sorted(pos2muts):
    print("%-6d %-10s %8s %8s %8s" % (
        pos, ",".join(sorted(pos2muts[pos]))[:10],
        d_drv.get(pos), d_apv.get(pos), (d_lpv or {}).get(pos)))
    rows.append({"pos": pos, "muts": sorted(pos2muts[pos]),
                 "d_drv": d_drv.get(pos), "d_apv": d_apv.get(pos), "d_lpv": (d_lpv or {}).get(pos)})

Path(r"C:\Users\nunna\AppData\Local\Temp\opencode\struct_dist.json").write_text(json.dumps(rows, indent=1))
print("\nsaved struct_dist.json")
