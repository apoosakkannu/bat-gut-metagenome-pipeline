import csv, glob, math, os, sys
from collections import defaultdict
R = "results/public_bats_csc"
OUT = f"{R}/post/ALL/pathogens_extended/two_groups"
os.makedirs(OUT, exist_ok=True)

sheet = list(csv.DictReader(open(f"{R}/tables/ALL/samples.tsv"), delimiter="\t"))
diet = {}; study = {}
for r in sheet:
    d = r["diet"].strip().lower()
    d = "plant" if d in ("fruit", "nectar", "plant") else d
    diet[r["sample"]] = d; study[r["sample"]] = r["study"]

rows = {}; combos = defaultdict(int); missing = []
for s in diet:
    f = f"{R}/function/runs/{s}/contigs/s5e_marker_counts_by_animal.tsv"
    if not os.path.exists(f):
        missing.append(s); continue
    for r in csv.DictReader(open(f), delimiter="\t"):
        combos[(r["contig_set"], r["length_tier"])] += 1
        if not (r["contig_set"] == "set B" and r["length_tier"] == "primary"):
            continue
        v = r["genes_per_mb_B"]
        if v in ("NA", ""):
            continue
        rows[(s, r["family_id"])] = float(v)
print("contig_set / length_tier combinations seen:", dict(combos))
print("animals in sheet", len(diet), "without file", len(missing), missing[:5])
fams = sorted({k[1] for k in rows})
print("families", len(fams), fams)

def avg_ranks(vals):
    idx = sorted(range(len(vals)), key=lambda i: vals[i]); rk = [0]*len(vals); i = 0; ties = []
    while i < len(idx):
        j = i
        while j+1 < len(idx) and vals[idx[j+1]] == vals[idx[i]]: j += 1
        for k in range(i, j+1): rk[idx[k]] = (i+j)/2 + 1
        ties.append(j-i+1); i = j+1
    return rk, ties

def chi2_sf(x, df):
    a = df/2.0; x = x/2.0
    if x <= 0: return 1.0
    if x < a+1:
        t = s = 1.0/a; n = a
        for _ in range(500):
            n += 1; t *= x/n; s += t
            if abs(t) < 1e-15*abs(s): break
        return 1 - s*math.exp(-x + a*math.log(x) - math.lgamma(a))
    b = x+1-a; c = 1e300; d = 1/b; h = d
    for i in range(1, 500):
        an = -i*(i-a); b += 2
        d = an*d+b; d = 1e-300 if abs(d) < 1e-300 else d
        c = b+an/c; c = 1e-300 if abs(c) < 1e-300 else c
        d = 1/d; de = d*c; h *= de
        if abs(de-1) < 1e-15: break
    return math.exp(-x + a*math.log(x) - math.lgamma(a))*h

def kw(groups):
    groups = [g for g in groups if g]
    if len(groups) < 2: return None, None
    allv = [v for g in groups for v in g]; N = len(allv)
    rk, ties = avg_ranks(allv); pos = 0; H = 0.0
    for g in groups:
        H += sum(rk[pos:pos+len(g)])**2/len(g); pos += len(g)
    H = 12.0/(N*(N+1))*H - 3*(N+1)
    C = 1 - sum(t**3-t for t in ties)/(N**3-N)
    if C == 0: return None, None
    H /= C
    return H, chi2_sf(H, len(groups)-1)

def bh(ps):
    n = len(ps); o = sorted(range(n), key=lambda i: ps[i]); q = [None]*n; m = 1.0
    for rank in range(n, 0, -1):
        i = o[rank-1]; m = min(m, ps[i]*n/rank); q[i] = m
    return q

def quant(v, p):
    v = sorted(v); k = (len(v)-1)*p; f = int(k); c = min(f+1, len(v)-1)
    return v[f]+(v[c]-v[f])*(k-f)

diets = ["plant", "insect", "meat", "fish", "blood"]
two = {"PRJNA1185808", "PRJNA954561"}
with open(f"{OUT}/substrate_by_animal.tsv", "w") as o:
    o.write("sample\tstudy\tdiet\tfamily_id\tgenes_per_mb\n")
    for (s, f), v in sorted(rows.items()): o.write(f"{s}\t{study[s]}\t{diet[s]}\t{f}\t{v}\n")
with open(f"{OUT}/substrate_by_diet.tsv", "w") as o:
    o.write("family_id\tdiet\tn_animals\tmedian\tq1\tq3\tmin\tmax\n")
    for f in fams:
        for d in diets:
            v = [rows[(s, f)] for s in diet if diet[s] == d and (s, f) in rows]
            if v: o.write(f"{f}\t{d}\t{len(v)}\t{quant(v,.5):.3f}\t{quant(v,.25):.3f}\t{quant(v,.75):.3f}\t{min(v):.3f}\t{max(v):.3f}\n")
res = []
for scope, keep in [("all_animals", lambda s: True), ("two_multi_diet_studies", lambda s: study[s] in two),
                    ("PRJNA1185808", lambda s: study[s] == "PRJNA1185808"), ("PRJNA954561", lambda s: study[s] == "PRJNA954561")]:
    ps = []; tmp = []
    for f in fams:
        gr = [[rows[(s, f)] for s in diet if diet[s] == d and keep(s) and (s, f) in rows] for d in diets]
        H, p = kw(gr); tmp.append((f, scope, sum(len(g) for g in gr), sum(1 for g in gr if g), H, p))
    ok = [t for t in tmp if t[5] is not None]; q = bh([t[5] for t in ok])
    qd = {t[0]: x for t, x in zip(ok, q)}
    for t in tmp: res.append(t + (qd.get(t[0]),))
with open(f"{OUT}/substrate_diet_test.tsv", "w") as o:
    o.write("family_id\tscope\tn_animals\tn_diets\tH\tp\tq_BH\n")
    for t in res:
        o.write("\t".join("NA" if x is None else (f"{x:.6g}" if isinstance(x, float) else str(x)) for x in t) + "\n")
print("\nfamily  scope  n  diets  H  p  q")
for t in res:
    if t[1] in ("all_animals", "two_multi_diet_studies"):
        print(t[0], t[1], t[2], t[3], "NA" if t[4] is None else f"{t[4]:.2f}", "NA" if t[5] is None else f"{t[5]:.3g}", "NA" if t[6] is None else f"{t[6]:.3g}")
print("\nmedian genes per Mb by diet (plant insect meat fish blood)")
for f in fams:
    m = []
    for d in diets:
        v = [rows[(s, f)] for s in diet if diet[s] == d and (s, f) in rows]
        m.append(f"{quant(v,.5):.2f}" if v else "NA")
    print(f, m)
print("written to", OUT)
