import sys, math, os
S5E, OUT = sys.argv[1], sys.argv[2]
D = ["plant", "insect", "meat", "fish", "blood"]
def ranks(v):
    o = sorted(range(len(v)), key=lambda i: v[i])
    r, t2, i = [0.0] * len(v), 0, 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
            j += 1
        for k in range(i, j + 1):
            r[o[k]] = (i + j) / 2 + 1
        t = j - i + 1
        t2 += t ** 3 - t
        i = j + 1
    return r, t2
def pz(z):
    return math.erfc(abs(z) / math.sqrt(2))
def bh(ps):
    idx = sorted((p, i) for i, p in enumerate(ps) if p is not None)
    m, q, run = len(idx), [None] * len(ps), 1.0
    for rank in range(m, 0, -1):
        p, i = idx[rank - 1]
        run = min(run, p * m / rank)
        q[i] = run
    return q
fam = {}
for ln in open(S5E).read().splitlines()[1:]:
    s, st, d, f, v = ln.split("\t")
    fam.setdefault(f, []).append((st, d, float(v)))
def dunn(rows):
    r, t = ranks([x[2] for x in rows])
    n, s = len(rows), {d: [] for d in D}
    for x, rk in zip(rows, r):
        s[x[1]].append(rk)
    sig2 = n * (n + 1) / 12 - t / (12 * (n - 1))
    out = {}
    for i, a in enumerate(D):
        for b in D[i + 1:]:
            if s[a] and s[b] and sig2 > 0:
                dm = sum(s[a]) / len(s[a]) - sum(s[b]) / len(s[b])
                out[(a, b)] = dm / math.sqrt(sig2 * (1 / len(s[a]) + 1 / len(s[b])))
    return out
def elteren(rows, a, b):
    T = E = V = 0.0
    used = []
    for st in sorted({x[0] for x in rows}):
        va = [x[2] for x in rows if x[0] == st and x[1] == a]
        vb = [x[2] for x in rows if x[0] == st and x[1] == b]
        if not va or not vb:
            continue
        n = len(va) + len(vb)
        r, t = ranks(va + vb)
        w = 1 / (n + 1)
        T += w * sum(r[:len(va)])
        E += w * len(va) * (n + 1) / 2
        V += w * w * len(va) * len(vb) / 12 * ((n + 1) - t / (n * (n - 1)))
        used.append(st)
    return (None if V <= 0 else (T - E) / math.sqrt(V)), used
res = []
for f in sorted(fam):
    for (a, b), z in dunn(fam[f]).items():
        ze, used = elteren(fam[f], a, b)
        res.append([f, a, b, z, pz(z), ze, None if ze is None else pz(ze), ";".join(used)])
qa, qw = bh([r[4] for r in res]), bh([r[6] for r in res])
def fm(x):
    return "NA" if x is None else "%.4g" % x
os.makedirs(os.path.dirname(OUT), exist_ok=True)
H = "family_id diet_a diet_b z_all p_all q_all z_within p_within q_within studies_used same_direction report"
with open(OUT, "w") as o:
    o.write(H.replace(" ", "\t") + "\n")
    for r, a, w in zip(res, qa, qw):
        same = r[5] is not None and r[3] * r[5] > 0
        rep = a < 0.05 and w is not None and w < 0.05 and same
        row = [r[0], r[1], r[2], fm(r[3]), fm(r[4]), fm(a), fm(r[5]), fm(r[6]), fm(w), r[7], str(same), str(rep)]
        o.write("\t".join(row) + "\n")
print(len(res), "tests;", sum(1 for a in qa if a < 0.05), "with q_all < 0.05")
