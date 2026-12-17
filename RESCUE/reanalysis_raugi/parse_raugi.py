"""Parse the Raugi 2026 raw EC50 table -> per-clone sequences + measured EC50."""
import json
import re
from pathlib import Path

ROD9_WT = ("PQFSLWKRPVVTAYIEGQPVEVLLDTGADDSIVAGIELGNNYSPKIVGGIGGFINTKEYKNV"
           "EIEVLNKKVRATIMTGDTPINIFGRNILTSLGMSLNL")
TXT = Path(r"D:\desktop\BIO PROJECT HIV-2\known_info_master\RAUGI_2026_PLOS_RAW_PHENOTYPES.txt")
lines = TXT.read_text(encoding="utf-8", errors="ignore").splitlines()

pat = re.compile(r"^\s*-\s+(.+?)\s+([0-9.]+)\s+±\s+([0-9.]+)\s+(\d+)\s+([0-9.]+)\s+(<[0-9.]+|[0-9.]+)\s*$")
rows = []
for i, ln in enumerate(lines):
    m = pat.match(ln)
    if m:
        name = m.group(1).strip()
        rows.append(dict(idx=i, name=name, mean=float(m.group(2)), sd=float(m.group(3)),
                         n=int(m.group(4)), fold=m.group(5), p=m.group(6)))

print("parsed rows:", len(rows))
# split: second block starts at the first 'V10I' after the first block
first_v10i = [r["idx"] for r in rows if r["name"].replace("&", "").strip() == "V10I"]
print("V10I rows at lines:", first_v10i)
cut = first_v10i[1] if len(first_v10i) > 1 else len(rows)
block1 = [r for r in rows if r["idx"] < cut]
block2 = [r for r in rows if r["idx"] >= cut]
print("block1 (DRV):", len(block1), " block2 (LPV):", len(block2))


def clean_muts(name):
    s = name.replace("&", " ").replace("+", " ").strip()
    parts = [p for p in s.split() if p]
    return parts


def apply_muts(parts):
    seq = list(ROD9_WT)
    bad = []
    for p in parts:
        mm = re.match(r"^([A-Z])(\d+)([A-Z])$", p)
        if not mm:
            bad.append(("parse", p)); continue
        wt, pos, alt = mm.group(1), int(mm.group(2)), mm.group(3)
        if seq[pos - 1] != wt:
            bad.append((p, "WRONG_WT", seq[pos - 1]))
        else:
            seq[pos - 1] = alt
    return "".join(seq), bad


allbad = []
clones = {}
for block, drug in ((block1, "DRV"), (block2, "LPV")):
    for r in block:
        parts = clean_muts(r["name"])
        seq, bad = apply_muts(parts)
        if bad:
            allbad.append((drug, r["name"], bad))
        key = seq
        clones.setdefault(key, {"name": r["name"], "seq": seq})
        clones[key].setdefault("drugs", {})[drug] = {"ec50": r["mean"], "sd": r["sd"], "n": r["n"]}

print("unique sequences after mutation:", len(clones))
print("apply problems:", len(allbad))
for b in allbad[:25]:
    print("   ", b)

print()
print("sample:", list(clones.values())[0]["name"], list(clones.values())[0]["seq"][:30])
import collections
cnt = collections.Counter()
for c in clones.values():
    cnt.update(c.get("drugs", {}).keys())
print("clone x drug entries:", cnt)

out = [{"name": c["name"], "seq": c["seq"], "drugs": c.get("drugs", {})} for c in clones.values()]
Path(r"C:\Users\nunna\AppData\Local\Temp\opencode\raugi_parsed.json").write_text(json.dumps(out), encoding="utf-8")
print("saved raugi_parsed.json")
