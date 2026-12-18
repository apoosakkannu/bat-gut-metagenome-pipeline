"""Compare two TSV tables as row multisets: identical columns first, then rows (order ignored unless --ordered).
usage: cmp.py <first-MS tsv> <sim tsv> [--ignore c1,c2] [--map col:old=new;old=new] [--ordered] [--keys k1,k2]"""
import csv, gzip, sys
from collections import Counter
csv.field_size_limit(10**9)
a, b = sys.argv[1:3]
opt = dict(zip(sys.argv[3::2], sys.argv[4::2])) if len(sys.argv) > 3 else {}
ign = set(opt.get("--ignore", "").split(",")) - {""}
def rd(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt", newline="") as h:
        r = csv.DictReader(h, delimiter="\t"); return r.fieldnames, list(r)
ca, ra = rd(a); cb, rb = rd(b)
cols = [c for c in ca if c in cb and c not in ign]
msg = []
if [c for c in ca if c not in ign] != [c for c in cb if c not in ign]:
    msg.append(f"columns differ: only first {[c for c in ca if c not in cb]} only sim {[c for c in cb if c not in ca]}"
               + ("" if set(ca) != set(cb) else " (order only)"))
ta = Counter(tuple(r[c] for c in cols) for r in ra); tb = Counter(tuple(r[c] for c in cols) for r in rb)
oa, ob = ta - tb, tb - ta
status = "IDENTICAL" if not oa and not ob and not msg else ("ROWS IDENTICAL" if not oa and not ob else "DIFFER")
print(f"{status}: {b.split('/post/')[-1] if '/post/' in b else b} rows {len(ra)}/{len(rb)}, compared {len(cols)} columns" + (f", ignored {sorted(ign)}" if ign else ""))
for m in msg: print("  " + m)
if oa or ob:
    print(f"  {sum(oa.values())} rows only in first MS, {sum(ob.values())} only in sim")
    # per column diff counts on key match
    keys = opt.get("--keys", "").split(",") if opt.get("--keys") else cols[:2]
    ka = {tuple(r[k] for k in keys): r for r in ra}; kb = {tuple(r[k] for k in keys): r for r in rb}
    diffc = Counter()
    ex = {}
    for k in ka.keys() & kb.keys():
        for c in cols:
            if ka[k][c] != kb[k][c]:
                diffc[c] += 1; ex.setdefault(c, (k, ka[k][c][:80], kb[k][c][:80]))
    print(f"  keys {keys}: {len(ka.keys() - kb.keys())} only first, {len(kb.keys() - ka.keys())} only sim; differing columns: {dict(diffc.most_common(12))}")
    for c, e in list(ex.items())[:6]: print(f"    {c}: {e}")
