"""Supplementary Table S13: the genome-level checks of the binned pathogen groups in one workbook, and their trees.

Reads the result tables the nine checks already wrote (Escherichia, Campylobacter, Vibrio, Bartonella, Chlamydia,
Rickettsia, Streptococcus, Enterococcus, opportunists) and their reference panel configs; nothing is recomputed.
One sheet each for panels, ANI, trees, typing, markers and genome sizes, plus a README sheet that names every
source file, and every column of the six data sheets. Each data sheet starts with `check` and `source_table`; the
columns a check shares with the others come first under one name, and the rest of each source table keeps its own
column names, empty for the checks that lack them. Values are copied as written. Filled in here, and nothing else:
`call` of the Campylobacter AMR rows (`no` when AMRFinderPlus reported nothing), `size_mb` beside `size_bp`,
`subject_kind`/`reported` of the two Escherichia ANI tables (skani reports every pair there), and, for the
Escherichia bins, the bin columns (host, sample, CheckM2) from escherichia_check/bins_selected.tsv.

The Newick trees are copied byte for byte into the tree folder as `<check>_core_gene_tree_<tag>.nwk`; the `trees`
sheet has one row per tip of each tree, with the placement of every bin tip beside it.

The xlsx is written with the standard library (zipfile + SpreadsheetML), so no extra package is needed; cells that
parse as finite numbers are stored as numbers, everything else as text.

usage: supplement_s13.py <settings.json> <out.xlsx> <out tree dir>
"""
import csv
import json
import math
import os
import re
import shutil
import sys
import zipfile
from xml.sax.saxutils import escape

settings_path, out_xlsx, out_trees = sys.argv[1:4]
with open(settings_path) as handle:
    S = json.load(handle)
FILES = S["files"]
TAG = S["tag"]
CHECKS = S["checks"]


def read(key):
    path = FILES[key]
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        sys.exit(f"{path}: no rows")
    return rows


def src(key):
    """The repository-relative path of a source table, as the sheets cite it."""
    return FILES[key]


class Sheet:
    """Rows with the leading shared columns first, then every other column in first-seen order."""

    def __init__(self, name, lead):
        self.name = name
        self.lead = ["check", "source_table"] + lead
        self.rows = []
        self.extra = []

    def add(self, check, key, row, rename=None):
        rename = rename or {}
        out = {"check": check, "source_table": src(key)}
        for col, value in row.items():
            col = rename.get(col, col)
            if col in out and out[col] not in ("", None) and value != out[col]:
                sys.exit(f"{self.name}: {src(key)} column {col} set twice ({out[col]!r}, {value!r})")
            if col not in out or out[col] in ("", None):
                out[col] = value
            if col not in self.lead and col not in self.extra:
                self.extra.append(col)
        self.rows.append(out)

    def columns(self):
        return self.lead + [c for c in self.extra if c not in self.lead]


def label(check):
    return next(c["label"] for c in CHECKS if c["name"] == check)


STANDARD = [c["name"] for c in CHECKS if c["layout"] == "standard"]
REF_RENAME = {"refseq_accession": "assembly_accession"}

# ---------------------------------------------------------------- panels
panels = Sheet("panels", ["assembly_accession", "species", "strain", "assembly_name", "assembly_level",
                          "refseq_category", "group", "note"])
for c in CHECKS:
    for i, _ in enumerate(c["panels"]):
        key = f"{c['name']}.panel{i}"
        for row in read(key):
            panels.add(c["label"], key, row, {**REF_RENAME, "panel_group": "group"})

# ---------------------------------------------------------------- ANI
ani = Sheet("ANI", ["bin_id", "target", "host", "sample_id", "subject_kind", "subject_id", "species", "strain",
                    "group", "origin", "assembly_level", "reported", "ani", "align_fraction_query",
                    "align_fraction_reference", "note"])
for name in STANDARD:
    for row in read(f"{name}.ani_long"):
        ani.add(label(name), f"{name}.ani_long", {"subject_kind": "reference", **row})

# Escherichia: the skani table of escherichia_check (11 species references) and the ANI table of the
# 62-genome pathotype panel; neither carries the long-table columns, so they are mapped onto them here.
ek_bins = {r["bin_id"]: r for r in read("escherichia.check_bins")}
ek_refs = {r["refseq_accession"]: r for r in read("escherichia.check_ref_meta")}
for row in read("escherichia.check_skani"):
    acc = os.path.basename(row["Ref_file"]).removesuffix(".fna")
    m = re.search(r"/runs/([^/]+)/refined_bins/(bin\.\d+)\.fa$", row["Query_file"])
    if not m or acc not in ek_refs:
        sys.exit(f"escherichia_check/skani.tsv: cannot map {row['Ref_file']} x {row['Query_file']}")
    bin_id = f"{m.group(1)}__{m.group(2)}"
    if bin_id not in ek_bins:
        sys.exit(f"escherichia_check/skani.tsv: {bin_id} not in bins_selected.tsv")
    b, r = ek_bins[bin_id], ek_refs[acc]
    ani.add("Escherichia", "escherichia.check_skani", {
        "bin_id": bin_id, "target": b["host_group"], "host": b["host"], "sample_id": b["sample_id"],
        "subject_kind": "reference", "subject_id": acc, "species": r["species"], "strain": r["strain"],
        "assembly_level": r["assembly_level"], "reported": "yes", "ani": row["ANI"],
        "align_fraction_query": row["Align_fraction_query"], "align_fraction_reference": row["Align_fraction_ref"]})
for row in read("escherichia.pathotype_ani"):
    b = ek_bins.get(row["bin_id"], {})
    ani.add("Escherichia", "escherichia.pathotype_ani",
            {"target": b.get("host_group", ""), "host": b.get("host", ""), "sample_id": b.get("sample_id", ""),
             "subject_kind": "reference", "reported": "yes", **row},
            {"refseq_accession": "subject_id", "organism": "species", "panel_group": "group",
             "af_bin": "align_fraction_query", "af_reference": "align_fraction_reference"})

# ---------------------------------------------------------------- trees
os.makedirs(out_trees, exist_ok=True)
for leftover in os.listdir(out_trees):
    os.remove(os.path.join(out_trees, leftover))
tree_names = {}
for c in CHECKS:
    dest = f"{c['name']}_core_gene_tree_{TAG}.nwk"
    shutil.copyfile(FILES[f"{c['name']}.tree"], os.path.join(out_trees, dest))
    tree_names[c["name"]] = f"{os.path.basename(out_trees.rstrip('/'))}/{dest}"


def newick_tips(path):
    with open(path) as handle:
        text = handle.read().strip()
    # A tip is a label right after '(' or ',' and before ':' / ',' / ')'.
    return re.findall(r"[(,]([^(),:;]+)", text)


trees = Sheet("trees", ["tree_file", "tip", "genome_id", "kind", "label", "group", "species", "strain", "target",
                        "host", "sister_tips", "sister_group", "sister_support", "nearest_reference_tip",
                        "nearest_reference_species", "patristic_to_nearest", "core_genes", "note"])
for name in STANDARD:
    tips = read(f"{name}.tree_tips")
    placed = {r["bin_id"]: r for r in read(f"{name}.tree_summary")}
    nwk = newick_tips(FILES[f"{name}.tree"])
    if sorted(nwk) != sorted(r["tip"] for r in tips):
        sys.exit(f"{name}: tree_tips.tsv and core_gene_tree.nwk list different tips")
    for row in tips:
        p = placed.pop(row["genome_id"], {})
        p = {k: v for k, v in p.items() if k not in ("bin_id", "target", "host")}
        trees.add(label(name), f"{name}.tree_tips", {"tree_file": tree_names[name], **row, **p})
    for bin_id, p in placed.items():  # a bin that was summarised but is not a tip of the tree
        trees.add(label(name), f"{name}.tree_summary", {"tree_file": tree_names[name], "genome_id": bin_id, **p},
                  {"bin_id": "genome_id"})
ep = {r["genome_id"]: r for r in read("escherichia.pathotype_table")}
nwk = newick_tips(FILES["escherichia.tree"])
eg = read("escherichia.pathotype_genomes")
if sorted(nwk) != sorted(r["genome_id"] for r in eg):
    sys.exit("escherichia_pathotype: genomes.tsv and core_gene_tree.nwk list different tips")
for row in eg:
    p = ep[row["genome_id"]]
    trees.add("Escherichia", "escherichia.pathotype_genomes", {
        "tree_file": tree_names["escherichia"], "tip": row["genome_id"], **{k: v for k, v in row.items() if k != "fasta"},
        **{k: p[k] for k in ("tree_nearest_tips", "tree_nearest_clade_size", "tree_alignment_columns",
                             "tree_gap_fraction")}}, {"panel_group": "group"})
for row in trees.rows:
    row.pop("fasta", None)
trees.extra = [c for c in trees.extra if c != "fasta"]

# ---------------------------------------------------------------- typing
typing = Sheet("typing", ["genome_id", "kind", "label", "species", "target", "host", "scheme", "sequence_type",
                          "clonal_complex", "loci_called", "alleles", "note"])
# Escherichia: MLST and phylogroup of the six bins (escherichia_check); serotype and intimin of all 68 genomes
# of the pathotype panel (escherichia_pathotype). One row per genome.
ek_mlst = {r["bin_id"]: r for r in read("escherichia.check_mlst")}
ek_pg = {r["bin_id"]: r for r in read("escherichia.check_phylogroup")}
ek_int = {r["genome_id"]: r for r in read("escherichia.pathotype_intimin")}
for row in read("escherichia.pathotype_serotype"):
    g = row["genome_id"]
    out = dict(row)
    if g in ek_mlst:
        m = ek_mlst[g]
        out.update({"scheme": m["scheme"], "sequence_type": m["st"], "loci_called": m["loci_called"],
                    "alleles": m["alleles"]})
    if g in ek_pg:
        out.update({"phylogroup": ek_pg[g]["phylogroup"], "phylogroup_profile": ek_pg[g]["profile"]})
    i = ek_int[g]
    out.update({k: i[k] for k in ("intimin_subtype", "nearest_subtype", "identity", "coverage", "reference")})
    out = {("intimin_" + k if k in ("nearest_subtype", "identity", "coverage", "reference") else k): v
           for k, v in out.items()}
    sources = ["escherichia.pathotype_serotype", "escherichia.pathotype_intimin"]
    sources += ["escherichia.check_mlst", "escherichia.check_phylogroup"] if g in ek_mlst else []
    typing.add("Escherichia", sources[0], out)
    typing.rows[-1]["source_table"] = "; ".join(src(k) for k in sources)
missing = set(ek_mlst) - {r["genome_id"] for r in typing.rows}
if missing:
    sys.exit(f"escherichia_check MLST bins missing from the pathotype serotype table: {sorted(missing)}")
for key in ("campylobacter.mlst", "campylobacter.mlst_panel"):
    for row in read(key):
        typing.add("Campylobacter", key, row)
vsum = {r["bin_id"]: r for r in read("vibrio.typing_summary")}
for row in read("vibrio.typing_mlst"):
    out = dict(row)
    out["loci_called"] = out.pop("loci_called_exactly")
    out["loci_called_note"] = "loci called exactly"
    s = vsum.pop(row["genome_id"], None)
    keys = ["vibrio.typing_mlst"]
    if s:
        keys.append("vibrio.typing_summary")
        out.update({k: s[k] for k in ("mlst_call", "cluster_bp", "cluster_fragments", "serogroup_call",
                                      "serogroup_note", "closest_reference_cluster", "closest_cluster_covered_frac",
                                      "marker_clusters", "cluster_orfs", "cluster_orfs_without_reference_homologue")})
    typing.add("Vibrio", keys[0], out, {"group": "target"})
    typing.rows[-1]["source_table"] = "; ".join(src(k) for k in keys)
if vsum:
    sys.exit(f"vibrio_typing typing_summary bins without an MLST row: {sorted(vsum)}")

# ---------------------------------------------------------------- markers
markers = Sheet("markers", ["genome_id", "kind", "marker", "marker_group", "call", "identity", "coverage", "contig",
                            "note"])
gene = {"gene": "marker", "gene_group": "marker_group", "present": "call"}
for row in read("escherichia.check_genes"):
    markers.add("Escherichia", "escherichia.check_genes", {"kind": "bin", **row}, {**gene, "bin_id": "genome_id"})
for row in read("escherichia.pathotype_markers"):
    markers.add("Escherichia", "escherichia.pathotype_markers", row, gene)
# markers_long.tsv already holds the T6SS genes of t6ss_hits.tsv, so that file is not read again.
for row in read("campylobacter.markers_long"):
    markers.add("Campylobacter", "campylobacter.markers_long", row, gene)
for row in read("campylobacter.amr"):
    markers.add("Campylobacter", "campylobacter.amr", {"call": "yes" if row["method"] else "no", **row},
                {"determinant": "marker", "class": "marker_group"})
vms = {(r["bin_id"], r["marker"]): r for r in read("vibrio.marker_summary")}
for row in read("vibrio.marker_calls"):
    out = dict(row)
    s = vms.pop((row["subject_id"], row["marker"]), None)
    if s:
        out.update({k: s[k] for k in ("island_cds_present", "island_cds_total", "references_present",
                                      "references_searched", "reference_groups_present", "unassembled_verdict",
                                      "estimated_missing_bp")})
    markers.add("Vibrio", "vibrio.marker_calls", out,
                {"subject_id": "genome_id", "subject_role": "kind", "kind": "marker_kind", "identity_pct": "identity",
                 "covered_frac": "coverage"})
    if s:
        markers.rows[-1]["source_table"] += "; " + src("vibrio.marker_summary")
if vms:
    sys.exit(f"vibrio_markers marker_summary rows without a marker call: {sorted(vms)[:5]}")

# ---------------------------------------------------------------- genome sizes
sizes = Sheet("genome sizes", ["genome_id", "kind", "label", "species", "strain", "group", "assembly_level",
                               "contigs", "size_bp", "size_mb", "checkm2_completeness", "checkm2_contamination",
                               "gc_percent", "genes", "genes_per_mb", "contig_n50_bp"])


def mb(bp):
    return f"{int(bp) / 1e6:.2f}" if bp not in ("", None) else ""


for name in STANDARD:
    for row in read(f"{name}.bins_selected"):
        sizes.add(label(name), f"{name}.bins_selected",
                  {"genome_id": row["bin_id"], "kind": "bin", "label": f"{row['sample_id']} {row['bin']}",
                   "species": row["gtdb_species"], "group": row["target"], "contigs": row["contigs"],
                   "size_bp": row["size_bp"], "size_mb": mb(row["size_bp"]),
                   "checkm2_completeness": row["checkm2_completeness"],
                   "checkm2_contamination": row["checkm2_contamination"], "host": row["host"],
                   "quality": row["quality"], "mean_depth": row["mean_depth"]})
    for row in read(f"{name}.ref_meta"):
        sizes.add(label(name), f"{name}.ref_meta",
                  {"genome_id": row["refseq_accession"], "kind": "reference",
                   "label": f"{row['species']} {row['strain']}".strip(), "species": row["species"],
                   "strain": row["strain"], "group": row["group"], "assembly_level": row["assembly_level"],
                   "contigs": row["contigs"], "size_bp": row["size_bp"], "size_mb": mb(row["size_bp"])})
for row in read("escherichia.genome_sizes"):
    out = {k: v for k, v in row.items() if k != "size_mb"}
    out["size_bp"] = out.pop("bp")
    out["size_mb"] = mb(out["size_bp"])
    b = ek_bins.get(row["genome_id"])
    if b:
        out.update({"checkm2_completeness": b["checkm2_completeness"],
                    "checkm2_contamination": b["checkm2_contamination"], "host": b["host"],
                    "quality": b["quality"], "mean_depth": b["mean_depth"], "species": b["gtdb_species"]})
    sizes.add("Escherichia", "escherichia.genome_sizes", out, {"panel_group": "group"})
    if b:
        sizes.rows[-1]["source_table"] += "; " + src("escherichia.check_bins")

SHEETS = [panels, ani, trees, typing, markers, sizes]

# ---------------------------------------------------------------- README sheet
readme = [["Supplementary Table S13", "Genome-level checks of the binned pathogen groups"],
          ["built from commit", TAG],
          ["checks", "; ".join(c["label"] for c in CHECKS)],
          ["tree files", f"{os.path.basename(out_trees.rstrip('/'))}/ (Newick, one per check)"],
          [],
          ["sheet", "rows", "content"]]
DESCR = {
    "panels": "every row of the reference panel configs (config/*_references.tsv); Escherichia has two: the 11 "
              "species references of escherichia_check and the 62-genome pathotype panel",
    "ANI": "skani ANI of every bin to every panel genome; `reported` = no where skani reports nothing (below its "
           "screen); Campylobacter also has bin-to-bin rows (subject_kind = bin)",
    "trees": "one row per tip of each core-gene tree, bin placement (sister tips, support, nearest reference, "
             "patristic distance) beside the bin tips; Escherichia placement from escherichia_pathotype",
    "typing": "MLST (Escherichia bins, Campylobacter bins/reads/panel, Vibrio bin and panel), E. coli phylogroup, "
              "serotype and intimin subtype, V. cholerae serogroup; checks without a typing step have no rows",
    "markers": "one row per genome x marker gene: Escherichia LEE/virulence panels, Campylobacter virulence, "
               "capsule, LOS, T6SS and AMR determinants, Vibrio toxin/island markers",
    "genome sizes": "contigs and size of every bin and panel genome; GC, genes and N50 where the check measured "
                    "them (Escherichia)",
}
for sh in SHEETS:
    readme.append([sh.name, str(len(sh.rows)), DESCR[sh.name]])
readme += [[], ["source tables"]]
for key in sorted(FILES):
    readme.append([key, FILES[key]])

# ---------------------------------------------------------------- xlsx writer
# An exponent needs its sign, so an all-digit-and-e identifier such as a commit hash (`12e4567`) stays text.
NUM = re.compile(r"^-?(\d+\.?\d*|\.\d+)([eE][-+]\d+)?$")


def col_letter(i):
    s = ""
    i += 1
    while i:
        i, r = divmod(i - 1, 26)
        s = chr(65 + r) + s
    return s


ILLEGAL = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")


def cell(ref, value, bold=False, text_only=False):
    value = "" if value is None else str(value)
    if value == "":
        return ""
    style = ' s="1"' if bold else ""
    # Leading zeros, accession-like and very long digit strings stay text.
    if not bold and not text_only and NUM.match(value) and not re.match(r"^-?0\d", value) and len(value) < 16 \
            and math.isfinite(float(value)):
        return f'<c r="{ref}"{style}><v>{value}</v></c>'
    if len(value) > 32767:
        sys.exit(f"cell {ref}: {len(value)} characters, above the xlsx limit")
    text = escape(ILLEGAL.sub("", value))
    return f'<c r="{ref}"{style} t="inlineStr"><is><t xml:space="preserve">{text}</t></is></c>'


def sheet_xml(rows, header=True):
    widths = {}
    out = []
    for r, row in enumerate(rows):
        # The README sheet is text throughout (the build tag can be all digits).
        cells = "".join(cell(f"{col_letter(c)}{r + 1}", v, bold=header and r == 0, text_only=not header)
                        for c, v in enumerate(row))
        out.append(f'<row r="{r + 1}">{cells}</row>')
        for c, v in enumerate(row):
            widths[c] = max(widths.get(c, 0), min(len(str(v or "")), 60))
    cols = "".join(f'<col min="{c + 1}" max="{c + 1}" width="{max(w, 6) + 2}" customWidth="1"/>'
                   for c, w in sorted(widths.items()))
    pane = ('<sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" '
            'state="frozen"/></sheetView></sheetViews>') if header else ""
    return ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
            f'{pane}<cols>{cols}</cols><sheetData>{"".join(out)}</sheetData></worksheet>')


tables = [("README", readme, False)]
for sh in SHEETS:
    cols = sh.columns()
    tables.append((sh.name, [cols] + [[row.get(c, "") for c in cols] for row in sh.rows], True))

os.makedirs(os.path.dirname(out_xlsx) or ".", exist_ok=True)
tmp = out_xlsx + ".part"
FIXED = (1980, 1, 1, 0, 0, 0)  # fixed member timestamps: the same inputs give the same bytes


def put(z, name, data):
    info = zipfile.ZipInfo(name, FIXED)
    info.compress_type = zipfile.ZIP_DEFLATED
    z.writestr(info, data)


with zipfile.ZipFile(tmp, "w") as z:
    n = len(tables)
    put(z, "[Content_Types].xml",
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        '<Override PartName="/xl/workbook.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
        '<Override PartName="/xl/styles.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
        + "".join(f'<Override PartName="/xl/worksheets/sheet{i + 1}.xml" '
                  'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
                  for i in range(n)) + "</Types>")
    put(z, "_rels/.rels",
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/'
        'officeDocument" Target="xl/workbook.xml"/></Relationships>')
    put(z, "xl/workbook.xml",
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets>'
        + "".join(f'<sheet name="{escape(name)}" sheetId="{i + 1}" r:id="rId{i + 1}"/>'
                  for i, (name, _, _) in enumerate(tables)) + "</sheets></workbook>")
    put(z, "xl/_rels/workbook.xml.rels",
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        + "".join(f'<Relationship Id="rId{i + 1}" '
                  'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
                  f'Target="worksheets/sheet{i + 1}.xml"/>' for i in range(n))
        + f'<Relationship Id="rId{n + 1}" '
          'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" '
          'Target="styles.xml"/></Relationships>')
    put(z, "xl/styles.xml",
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        '<fonts count="2"><font><sz val="11"/><name val="Calibri"/></font>'
        '<font><b/><sz val="11"/><name val="Calibri"/></font></fonts>'
        '<fills count="2"><fill><patternFill patternType="none"/></fill>'
        '<fill><patternFill patternType="gray125"/></fill></fills>'
        '<borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>'
        '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
        '<cellXfs count="2"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>'
        '<xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyFont="1"/></cellXfs>'
        '<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>'
        '</styleSheet>')
    for i, (name, rows, header) in enumerate(tables):
        put(z, f"xl/worksheets/sheet{i + 1}.xml", sheet_xml(rows, header))
os.replace(tmp, out_xlsx)

for sh in SHEETS:
    print(f"{sh.name}\t{len(sh.rows)} rows\t{len(sh.columns())} columns")
