"""Shared helpers of the text-number rules: table aliases, the small expression language of
config/manuscript_text_numbers.tsv, and the parsing/rounding of a number as it is written in the text.

An expression is evaluated with these functions only (no other names are visible):
  tab(alias)                 rows of a table (alias from config/manuscript_text_tables.tsv, or a repository path)
  rows(t, where)             rows of t matching `where`
  cell(t, col, where)        the single value of `col` in the one row matching `where` (error if 0 or >1 rows)
  n(t, where)                number of matching rows
  nd(t, col, where)          number of distinct non-empty values of `col` among matching rows
  vals(t, col, where)        numeric values of `col` among matching rows (empty and NA cells skipped)
  med, mn, mx, sm, mean      median, min, max, sum, mean of a list
  share(a, b)                a / b
  fisher(a, b, c, d)         two-sided Fisher exact p of [[a, b], [c, d]]
  oddsratio(a, b, c, d)      sample odds ratio a*d / (b*c)
  nums(cell)                 the numbers of a summary cell in order ("9/13 (69.2%)" -> [9, 13, 69.2])
  join(t1, k1, t2, k2)       rows of t1 merged with the row of t2 whose k2 equals k1 (t2 columns prefixed "r.")
  groupset(t, key, col)      {value of key: set of values of col} over the rows of t
`where` is a dict: {"col": value} (equality, a list means any of), with an operator suffix on the key for
"col>=", "col>", "col<=", "col<", "col!=" (numeric) and "col~" (regular expression search).
"""
import csv
import gzip
import math
import re
import statistics

csv.field_size_limit(10**9)
_CACHE = {}
ALIASES = {}


def load_aliases(path):
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            ALIASES[r["alias"]] = r["path"]


def path_of(alias):
    return ALIASES.get(alias, alias)


def tab(alias):
    p = path_of(alias)
    if p not in _CACHE:
        op = gzip.open if p.endswith(".gz") else open
        with op(p, "rt", newline="") as fh:
            _CACHE[p] = list(csv.DictReader(fh, delimiter="\t"))
    return _CACHE[p]


def num(x):
    if x is None:
        return None
    s = str(x).strip().replace(",", "").rstrip("%")
    if s in ("", "NA", "nan", "None", "-"):
        return None
    try:
        return float(s)
    except ValueError:
        return None


def _match(r, where):
    for k, v in (where or {}).items():
        m = re.match(r"^(.*?)(>=|<=|!=|>|<|~)?$", k)
        col, op = m.group(1), m.group(2)
        cv = r.get(col)
        if op is None:
            if isinstance(v, (list, tuple, set)):
                if cv not in [str(x) for x in v]:
                    return False
            elif cv != str(v):
                return False
        elif op == "~":
            if cv is None or not re.search(v, cv):
                return False
        else:
            a = num(cv)
            if op == "!=":
                if (a is not None and a == float(v)) or (a is None and cv == str(v)):
                    return False
                continue
            if a is None:
                return False
            if not {">=": a >= v, "<=": a <= v, ">": a > v, "<": a < v}[op]:
                return False
    return True


def rows(t, where=None):
    if isinstance(t, str):
        t = tab(t)
    return [r for r in t if _match(r, where)]


def cell(t, col, where=None):
    rr = rows(t, where)
    if len(rr) != 1:
        raise ValueError(f"cell(): {len(rr)} rows match {where}")
    v = rr[0][col]
    x = num(v)
    return v if x is None else x


def n(t, where=None):
    return len(rows(t, where))


def nd(t, col, where=None):
    return len({r[col] for r in rows(t, where) if r.get(col) not in (None, "", "NA")})


def vals(t, col, where=None):
    return [x for x in (num(r.get(col)) for r in rows(t, where)) if x is not None]


def med(v):
    return statistics.median(v)


def mn(v):
    return min(v)


def mx(v):
    return max(v)


def sm(v):
    return sum(v)


def mean(v):
    return sum(v) / len(v)


def share(a, b):
    return a / b


def nums(cell_value):
    return [float(x.replace(",", "")) for x in re.findall(r"-?\d[\d,]*(?:\.\d+)?", str(cell_value))]


def join(t1, k1, t2, k2):
    right = {r[k2]: r for r in (tab(t2) if isinstance(t2, str) else t2)}
    out = []
    for r in (tab(t1) if isinstance(t1, str) else t1):
        o = dict(r)
        for k, v in right.get(r[k1], {}).items():
            o["r." + k] = v
        out.append(o)
    return out


def groupset(t, key, col):
    out = {}
    for r in (tab(t) if isinstance(t, str) else t):
        out.setdefault(r.get(key), set()).add(r.get(col))
    return out


def _lchoose(n_, k):
    return math.lgamma(n_ + 1) - math.lgamma(k + 1) - math.lgamma(n_ - k + 1)


def fisher(a, b, c, d):
    """Two-sided Fisher exact test (sum of tables no more probable than the observed one)."""
    r1, c1, tot = a + b, a + c, a + b + c + d
    lo, hi = max(0, c1 - (tot - r1)), min(r1, c1)

    def lp(x):
        return _lchoose(r1, x) + _lchoose(tot - r1, c1 - x) - _lchoose(tot, c1)

    obs = lp(a)
    p = sum(math.exp(lp(x)) for x in range(lo, hi + 1) if lp(x) <= obs + 1e-7)
    return min(1.0, p)


def oddsratio(a, b, c, d):
    return (a * d) / (b * c) if b * c else float("inf")


FUNCS = dict(tab=tab, rows=rows, cell=cell, n=n, nd=nd, vals=vals, med=med, mn=mn, mx=mx, sm=sm, mean=mean,
             share=share, fisher=fisher, oddsratio=oddsratio, join=join, groupset=groupset, nums=nums, abs=abs, round=round, len=len, min=min, max=max,
             sum=sum, sorted=sorted, any=any, all=all, set=set, float=float, int=int)


def evaluate(expr):
    return eval(expr, {"__builtins__": {}, **FUNCS})


TEXT_NUM = re.compile(r"^\s*(?:about\s+)?(-?\d[\d,]*(?:\.\d+)?)\s*(%|Gbp|Mb|kb|bp|×)?\s*$")


def parse_text(value):
    """'6,299' -> (6299.0, 0, ''); '2.2%' -> (2.2, 1, '%'); '35,' -> (35.0, 0, ''). None if not a number."""
    v = value.strip().rstrip(",.;")
    m = TEXT_NUM.match(v)
    if not m:
        return None
    s = m.group(1).replace(",", "")
    dec = len(s.split(".")[1]) if "." in s else 0
    return float(s), dec, m.group(2) or ""


def round_half_up(x, dec):
    q = 10 ** dec
    return math.floor(abs(x) * q + 0.5 + 1e-9) / q * (1 if x >= 0 else -1)


def agrees(table_value, text_value, dec, round_to=None):
    """True when the table value, rounded as written in the text, equals the text value (sign ignored when
    the text writes the number without its sign, e.g. 'delta -[0.72]')."""
    if round_to not in (None, ""):
        r = int(round_to)
        tv = round(abs(table_value) / 10 ** r) * 10 ** r
        return abs(tv - abs(text_value)) < 1e-9
    a = round_half_up(abs(table_value), dec)
    b = round(abs(round(text_value, dec)), dec)
    if abs(a - b) < 10 ** (-dec - 3):
        return True
    # bankers/half-even ties written either way count as agreement
    return abs(round(abs(table_value), dec) - b) < 10 ** (-dec - 3)
