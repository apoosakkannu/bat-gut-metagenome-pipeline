"""Numbers quoted in the manuscript text: evaluate each quantity from the tables and register it.

Inputs (all repository files):
  config/manuscript_text_numbers.tsv        one row per quantity (quantity_id, kind, expr, scale, unit, state, ...)
  config/manuscript_text_numbers_rows.tsv   one row per number in the text (row, id, value, quantity_id, round_to)
  config/manuscript_text_tables.tsv         table aliases used in the expressions
  config/manuscript_text_parameters.yaml    the parameters, labels and identifiers quoted in the text
  docs/pipeline_coverage.tsv, docs/pipeline_coverage/inventory.tsv   the rule that writes each table

Modes:
  derived  <out derived_quantities.tsv>
      every data quantity whose expression is not one lookup of an existing table (a median, a range, a sum, a
      share, a test): its value, expression and input tables. This is the "new table" of the quantities that no
      existing table holds.
  register <derived_quantities.tsv> <out registry.tsv> <out filled.tsv> <out summary.tsv>
      registry.tsv: one row per quantity in the layout of results/manuscript/manuscript_numbers.tsv plus the text
      value(s) and the check; filled.tsv: the author's list with source_table_and_column, rule and
      reproduced_by_pipeline filled; summary.tsv: counts by status.

A data quantity is `reproduced` when its value is one cell (or a row count) of an existing table and agrees with
the text, `new rule` when it is computed here (derived_quantities.tsv) and agrees, `mismatch` when it does not
agree; parameters, labels and identifiers are `parameter`; `not reproducible` when no repository table can give
it (literature values, numbers with no source).

usage: manuscript_text_numbers.py derived <out>
       manuscript_text_numbers.py register <derived> <registry> <filled> <summary>
"""
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import manuscript_text_numbers_lib as L  # noqa: E402

QUANT = "config/manuscript_text_numbers.tsv"
ROWS = "config/manuscript_text_numbers_rows.tsv"
TABLES = "config/manuscript_text_tables.tsv"
PARAMS = "config/manuscript_text_parameters.yaml"
TEXT = "docs/manuscript_text_numbers/manuscript_text_numbers_to_register.tsv"
LOOKUP = re.compile(r"^(cell|n|nd)\(\s*['\"]([^'\"]+)['\"]")
DERIVED_PREFIX = "results/manuscript_text_numbers/"


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def wr(path, rows, fields):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def tables_in(expr):
    out = []
    for m in re.finditer(r"(?:tab|cell|n|nd|vals|rows)\(\s*['\"]([^'\"]+)['\"]", expr):
        p = L.path_of(m.group(1))
        if p not in out:
            out.append(p)
    return out


def columns_in(expr):
    out = []
    for m in re.finditer(r"(?:cell|nd|vals)\(\s*['\"][^'\"]+['\"]\s*,\s*['\"]([^'\"]+)['\"]", expr):
        if m.group(1) not in out:
            out.append(m.group(1))
    return out


def where_in(expr):
    m = re.search(r"(\{.*\})", expr)
    return m.group(1) if m else ""


def is_lookup(expr):
    """One cell or row count of an existing table (not one this workflow writes)."""
    m = LOOKUP.match(expr.strip())
    if not m:
        return False
    depth, end = 0, None
    for i, ch in enumerate(expr.strip()):
        depth += ch == "("
        depth -= ch == ")"
        if depth == 0 and ch == ")":
            end = i
            break
    return end == len(expr.strip()) - 1 and not L.path_of(m.group(2)).startswith(DERIVED_PREFIX)


def rule_lookup():
    rule = {}
    # the alias table names the rule of every source table; it wins over the coverage tables
    alias_rule = {r["path"]: r["rule"] for r in rd(TABLES) if r.get("rule")}
    for p in ("docs/pipeline_coverage.tsv",):
        if os.path.exists(p):
            for r in rd(p):
                if r.get("rule"):
                    rule[r["file"]] = r["rule"]
    p = "docs/pipeline_coverage/inventory.tsv"
    if os.path.exists(p):
        for r in rd(p):
            if r.get("producing_rule_now"):
                rule[r["output_path"]] = r["producing_rule_now"]
    # rules of the later commits (files not yet in the coverage tables): the rule file that names the path
    rules_dir = "workflow/rules"
    texts = {}
    for f in sorted(os.listdir(rules_dir)):
        if f.endswith(".smk"):
            texts[f] = open(os.path.join(rules_dir, f)).read()

    def find(path):
        if path in alias_rule:
            return alias_rule[path]
        if path in rule:
            return rule[path]
        base = os.path.basename(path)
        for f, t in texts.items():
            for m in re.finditer(r"^rule (\w+):(.*?)(?=^rule |\Z)", t, re.S | re.M):
                body = m.group(2)
                out = body.split("output:", 1)[1] if "output:" in body else ""
                out = re.split(r"^\s+(?:log|params|conda|script|shell|run|threads|resources|benchmark):", out, 1,
                               flags=re.M)[0]
                if path in out or (base in out and len(base) > 12):
                    return m.group(1)
        return "none"

    return find


def load():
    L.load_aliases(TABLES)
    return rd(QUANT), rd(ROWS)


def compute(quant):
    vals = {}
    for q in quant:
        if q["kind"] != "data":
            continue
        try:
            v = L.evaluate(q["expr"])
            v = float(v) * float(q["scale"] or 1)
        except Exception as e:  # recorded, never silently dropped
            v = f"ERROR: {type(e).__name__}: {e}"
        vals[q["quantity_id"]] = v
    return vals


def fmt(v):
    if isinstance(v, str):
        return v
    if v == int(v) and abs(v) < 1e15:
        return str(int(v))
    return f"{v:.6g}"


def mode_derived(out):
    quant, _ = load()
    vals = compute(quant)
    rows = []
    for q in quant:
        if q["kind"] != "data" or is_lookup(q["expr"]):
            continue
        rows.append(dict(quantity_id=q["quantity_id"], value=fmt(vals[q["quantity_id"]]), unit=q["unit"],
                         state=q["state"], topic=q["topic"], expr=q["expr"], scale=q["scale"],
                         input_tables=";".join(tables_in(q["expr"])), note=q["note"]))
    wr(out, rows, ["quantity_id", "value", "unit", "state", "topic", "expr", "scale", "input_tables", "note"])


def mode_register(derived, registry, filled, summary):
    quant, maprows = load()
    import yaml
    with open(PARAMS) as fh:
        params = yaml.safe_load(fh)
    pmeta = {k: v for k, v in (params.get("text_parameters") or {}).items()}
    qby = {q["quantity_id"]: q for q in quant}
    dvals = {r["quantity_id"]: r["value"] for r in rd(derived)}
    vals = compute(quant)
    rule_of = rule_lookup()
    text = rd(TEXT)
    if len(text) != len(maprows):
        sys.exit(f"{TEXT}: {len(text)} rows but {ROWS} maps {len(maprows)}")
    per_q = {}
    filled_rows = []
    for t, mrow in zip(text, maprows):
        if t["id"] != mrow["id"] or t["value"] != mrow["value"]:
            sys.exit(f"row {mrow['row']}: {ROWS} ({mrow['id']} {mrow['value']}) does not match the text list "
                     f"({t['id']} {t['value']})")
        qid = mrow["quantity_id"]
        q = qby[qid]
        out = dict(t)
        out["quantity_id"] = qid
        parsed = L.parse_text(t["value"])
        if q["kind"] == "data":
            v = vals[qid]
            lookup = is_lookup(q["expr"])
            tabs = tables_in(q["expr"])
            if lookup:
                src = tabs[0]
                col = ";".join(columns_in(q["expr"])) or "(row count)"
                where = where_in(q["expr"])
                out["source_table_and_column (pipeline)"] = f"{src} :: {col}" + (f" :: {where}" if where else "")
                out["rule (pipeline)"] = rule_of(src)
            else:
                out["source_table_and_column (pipeline)"] = (
                    f"{DERIVED_PREFIX}derived_quantities.tsv :: value :: quantity_id={qid} (from "
                    + "; ".join(f"{p} [{rule_of(p)}]" for p in tabs) + ")")
                out["rule (pipeline)"] = "manuscript_text_numbers_derived"
            if isinstance(v, str):
                status, tv = "error", v
            else:
                tv = fmt(v)
                ok = parsed is not None and L.agrees(v, parsed[0], parsed[1], mrow.get("round_to") or None)
                status = ("reproduced" if lookup else "new rule") if ok else "mismatch"
            out["table_value"] = tv
        elif q["kind"] == "parameter":
            meta = pmeta.get(q["parameter_key"], {})
            link = meta.get("link") or q["parameter_link"]
            out["source_table_and_column (pipeline)"] = (f"{PARAMS} :: text_parameters.{q['parameter_key']}"
                                                    + (f" (= {link})" if link else ""))
            out["rule (pipeline)"] = "none (parameter)"
            out["table_value"] = str(meta.get("value", q["expr"]))
            status = "parameter"
        else:
            out["source_table_and_column (pipeline)"] = "none"
            out["rule (pipeline)"] = "none"
            out["table_value"] = ""
            status = "not reproducible"
        out["status"] = status
        out["reproduced_by_pipeline (pipeline)"] = {
            "reproduced": "yes", "new rule": "yes (new rule)", "mismatch": "no (mismatch)",
            "parameter": "parameter", "not reproducible": "no", "error": "no (error)"}[status]
        out["quantity_kind"] = q["topic"] if q["kind"] != "data" else "data"
        out["note"] = "; ".join(x for x in (q["note"], mrow.get("note", "")) if x)
        filled_rows.append(out)
        per_q.setdefault(qid, []).append(out)
    fields = list(text[0].keys()) + ["quantity_id", "quantity_kind", "table_value", "status", "note"]
    wr(filled, filled_rows, fields)

    reg = []
    for qid, outs in per_q.items():
        q = qby[qid]
        st = sorted({o["status"] for o in outs})
        status = "mismatch" if "mismatch" in st else st[0]
        src = outs[0]["source_table_and_column (pipeline)"].split(" :: ")
        reg.append(dict(id=f"text.{qid}", value=outs[0]["table_value"], unit=q["unit"] or q["topic"],
                        table="text", deliverable="Text",
                        source_table=src[0], source_column=src[1] if len(src) > 1 else "",
                        source_row=src[2] if len(src) > 2 else "", rule=outs[0]["rule (pipeline)"],
                        state=q["state"] or "n/a", numbering="provisional", kind=q["kind"],
                        status=status, text_values=";".join(sorted({o["value"] for o in outs})),
                        text_rows=";".join(o["id"] for o in outs), note=q["note"]))
    wr(registry, reg, ["id", "value", "unit", "table", "deliverable", "source_table", "source_column", "source_row",
                       "rule", "state", "numbering", "kind", "status", "text_values", "text_rows", "note"])
    import collections
    c_rows = collections.Counter(o["status"] for o in filled_rows)
    c_q = collections.Counter(r["status"] for r in reg)
    wr(summary, [dict(status=s, text_rows=c_rows.get(s, 0), quantities=c_q.get(s, 0))
                 for s in ("reproduced", "new rule", "mismatch", "parameter", "not reproducible", "error")]
       + [dict(status="total", text_rows=len(filled_rows), quantities=len(reg))],
       ["status", "text_rows", "quantities"])


if __name__ == "__main__":
    if sys.argv[1] == "derived":
        mode_derived(sys.argv[2])
    elif sys.argv[1] == "register":
        mode_register(*sys.argv[2:6])
    else:
        sys.exit(__doc__)
