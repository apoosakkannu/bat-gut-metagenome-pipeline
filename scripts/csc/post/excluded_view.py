"""Patch 10b: a filtered view of one post set, so the first manuscript's set-level scripts can be rerun without the
bins patch 10 leaves out (docs/csc/post/p10b_excluded_view.md).

Patch 10 filters the tables that list bins or contigs row by row. Tables that count bins or contigs per sample, per
host group or per gene (S1 / Table 1, S11a, the acquired-gene chain, the level comparison, the virulence families by
host group) cannot be corrected that way; they are rerun here with the scripts that made them, unchanged, reading a
view of the set instead of the set:

  view   <post set dir O> <stage3f dir> <excluded dir> <samples sheet> <view dir>
         <view dir>/O     every entry of O as a symlink, except
                            stage3m_binning/  bins.tsv tables without the left-out bins, summary.tsv recounted,
                                              runs/<run>/refined_bins/ with symlinks to the kept bin FASTA files only
                            contig_domain/    contig_domain.tsv and contig_domain_labels.tsv.gz without the left-out
                                              contigs
                            stage3c_assembly*/ hits tables without the left-out contigs (other entries symlinked)
                            bin_function_table/bin_function_table.tsv, funcgen/funcgen_bins.tsv  without the bins
                            context.json      a copy whose paths into O point into the view
                          and EMPTY real folders for the steps rerun here (resistome_curated, level_comparison,
                          acquired_tables, intrinsic_genes_card, virulence_families), so a rerun can never write into
                          the set itself.
         <view dir>/stage3f/runs/<run>  symlinks, except the contig hit tables (blastn_<db>/hits.tsv.gz,
                          phibase_genes/hits.tsv.gz) of the runs with a left-out contig, rewritten without it.
  summary <bins.tsv> <bins.tsv filtered> <summary.tsv> <out summary.tsv>
         stage3m's per-run summary recounted from the filtered bins (bins, high / medium / low, binned bp). It stops
         unless the same count on the UNFILTERED bins reproduces summary.tsv exactly.
  present <acquired_v3_animal_genes.tsv> <unit,unit> <note tsv> <step>
         the units of a fixed list that still have an acquired call in the rerun (see present()).
  s11a   <S11a> <S11b> <S11b filtered> <out S11a>
         S11a's bin columns (bins, bins_high/medium/low, bins_mimag_high, bin_gtdb_genera, bin_gtdb_names) recounted
         from the filtered S11b with supplement_s11.py's own rules; every other column is copied. It stops unless
         the same count on the UNFILTERED S11b reproduces S11a exactly.

Standard library only.
"""
import csv
import gzip
import json
import os
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from excluded_bins import load_left  # noqa: E402

csv.field_size_limit(1 << 30)
RERUN_DIRS = ["resistome_curated", "level_comparison", "acquired_tables", "intrinsic_genes_card", "virulence_families"]


class Names:
    """Every name an animal goes by in config/csc/samples.tsv (its sheet sample and its SRA runs) -> the sheet sample.
    The same keys as patch 10's excluded_bins.Animals, without its diet-group check (not needed to find a bin)."""

    def __init__(self, sheet_path):
        self.meta = {}
        for r in rd(sheet_path):
            for key in [r["sample"]] + [x for x in r.get("runs", "").replace(",", ";").split(";") if x.strip()]:
                self.meta[key.strip()] = {"sample": r["sample"]}

    def sample(self, *names):
        for n in names:
            if n and n in self.meta:
                return self.meta[n]["sample"]
        return None


def rd(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


def write(path, cols, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    op = gzip.open if path.endswith(".gz") else open
    with op(path + ".part", "wt", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)


def link(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if os.path.lexists(dst):
        os.remove(dst)
    os.symlink(os.path.abspath(src), dst)


def filter_lines(src, dst, drop):
    """Copy a TSV (plain or gz, with or without header) keeping the lines for which drop(fields, header) is False."""
    op = gzip.open if src.endswith(".gz") else open
    n_in = n_out = 0
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    with op(src, "rt", newline="") as h, op(dst + ".part", "wt", newline="") as o:
        header = None
        for line in h:
            f = line.rstrip("\r\n").split("\t")
            if header is None and drop.header:
                header = f
                o.write(line)
                continue
            n_in += 1
            if drop(f, header):
                n_out += 1
            else:
                o.write(line)
    os.replace(dst + ".part", dst)
    return n_in, n_out


class ContigDrop:
    """Drop the line of a left-out contig: `run_col` / `contig_col` by header name, or a fixed run and a field index
    (headerless screen tables), with an optional gene -> contig suffix strip (prodigal `<contig>_<n>`)."""

    def __init__(self, animals, left_contigs, run_col=None, contig_col=None, run=None, index=None, strip_gene=False):
        self.animals, self.left = animals, left_contigs
        self.run_col, self.contig_col, self.run, self.index, self.strip = run_col, contig_col, run, index, strip_gene
        self.header = run_col is not None

    def __call__(self, f, header):
        if self.header:
            i, j = header.index(self.run_col), header.index(self.contig_col)
            run, contig = f[i], f[j]
        else:
            run, contig = self.run, f[self.index] if len(f) > self.index else ""
        if self.strip:
            contig = contig.rsplit("_", 1)[0]
        s = self.animals.sample(run)
        return s is not None and (s, contig) in self.left


class BinDrop:
    def __init__(self, animals, left_bins, run_col, bin_col):
        self.animals, self.left, self.run_col, self.bin_col, self.header = animals, left_bins, run_col, bin_col, True

    def __call__(self, f, header):
        if self.bin_col == "bin_id":
            run, _, b = f[header.index("bin_id")].rpartition("__")
        else:
            run, b = f[header.index(self.run_col)], f[header.index(self.bin_col)]
        s = self.animals.sample(run)
        return s is not None and (s, b) in self.left


# ---- summary -------------------------------------------------------------------------------------------------
SUMMARY_COUNTS = ["bins", "high_quality_bins", "medium_quality_bins", "low_quality_bins", "binned_bp",
                  "binned_bp_high_quality"]


def recount(bins):
    out = {}
    for b in bins:
        c = out.setdefault(b["run_accession"], dict.fromkeys(SUMMARY_COUNTS, 0))
        c["bins"] += 1
        c[f"{b['quality']}_quality_bins"] = c.get(f"{b['quality']}_quality_bins", 0) + 1
        c["binned_bp"] += int(b["size_bp"])
        if b["quality"] == "high":
            c["binned_bp_high_quality"] += int(b["size_bp"])
    return out


def summary(bins_path, filtered_path, summary_path, out):
    rows = rd(summary_path)
    with open(summary_path) as h:
        cols = h.readline().rstrip("\n").split("\t")
    check = recount(rd(bins_path))
    bad = [(r["run_accession"], k) for r in rows for k in SUMMARY_COUNTS if k in r
           and str(check.get(r["run_accession"], dict.fromkeys(SUMMARY_COUNTS, 0))[k]) != str(r[k])]
    if bad:
        sys.exit(f"the recount does not reproduce {summary_path} on the unfiltered bins: {bad[:5]}; not rewriting it")
    new = recount(rd(filtered_path))
    changed = 0
    for r in rows:
        c = new.get(r["run_accession"], dict.fromkeys(SUMMARY_COUNTS, 0))
        before = [str(r.get(k)) for k in SUMMARY_COUNTS]
        r.update({k: c[k] for k in SUMMARY_COUNTS if k in r})
        changed += before != [str(r.get(k)) for k in SUMMARY_COUNTS]
    write(out, cols, rows)
    print(f"{summary_path}: {len(rows)} runs, recount reproduces the unfiltered file; {changed} runs change -> {out}")


# ---- s11a ----------------------------------------------------------------------------------------------------
S11A_BIN_COLS = ["bins", "bins_high", "bins_medium", "bins_low", "bins_mimag_high", "bin_gtdb_genera", "bin_gtdb_names"]


def s11a_cols(s11b_rows):
    """supplement_s11.py's bin columns of S11a, per sample, from S11b rows (bins in bin-number order)."""
    out = {}
    for b in sorted(s11b_rows, key=lambda r: (r["sample"], int(r["bin"].split(".")[-1]))):
        c = out.setdefault(b["sample"], {"bins": 0, "bins_high": 0, "bins_medium": 0, "bins_low": 0,
                                         "bins_mimag_high": 0, "_genera": set(), "_names": []})
        c["bins"] += 1
        c[f"bins_{b['quality']}"] += 1
        c["bins_mimag_high"] += b["mimag_high"] == "yes"
        if b["in_analysis_set"] == "yes":
            c["_names"].append(f"{b['bin']} {b['gtdb_name']}")
            if b["gtdb_genus"]:
                c["_genera"].add(b["gtdb_genus"])
    for c in out.values():
        c["bin_gtdb_genera"] = "; ".join(sorted(c.pop("_genera")))
        c["bin_gtdb_names"] = "; ".join(c.pop("_names"))
    return out


def s11a(s11a_path, s11b_path, s11b_filtered, out):
    rows = rd(s11a_path)
    with open(s11a_path) as h:
        cols = h.readline().rstrip("\n").split("\t")
    empty = {"bins": 0, "bins_high": 0, "bins_medium": 0, "bins_low": 0, "bins_mimag_high": 0,
             "bin_gtdb_genera": "", "bin_gtdb_names": ""}
    check = s11a_cols(rd(s11b_path))
    bad = [(r["sample"], k) for r in rows for k in S11A_BIN_COLS
           if str(check.get(r["sample"], empty)[k]) != str(r[k])]
    if bad:
        sys.exit(f"the recount does not reproduce {s11a_path} on the unfiltered S11b: {bad[:5]}; not rewriting it")
    new = s11a_cols(rd(s11b_filtered))
    changed = 0
    for r in rows:
        before = [str(r[k]) for k in S11A_BIN_COLS]
        r.update(new.get(r["sample"], empty))
        changed += before != [str(r[k]) for k in S11A_BIN_COLS]
    write(out, cols, rows)
    print(f"{s11a_path}: {len(rows)} samples, recount reproduces the unfiltered S11a; {changed} samples change -> {out}")


# ---- present ---------------------------------------------------------------------------------------------------
def present(animal_genes, units, note, step):
    """The gene units of a fixed first-manuscript list (acquired_genes_v5 --exclude, acquired_v3_calls --units) that
    still have an acquired call (acquired_v3 = 1) once the left-out contigs are gone. Both scripts stop on a unit with
    no call (a typo guard); a unit whose every call sat on a left-out contig has nothing to exclude or to select, so it
    is dropped from the list for the rerun only, and written to <note>."""
    called = {r["gene_unit"] for r in rd(animal_genes) if r.get("acquired_v3") == "1"}
    want = [u for u in units.split(",") if u]
    keep, gone = [u for u in want if u in called], [u for u in want if u not in called]
    with open(note, "w") as h:
        h.write("step\tunit\tstate\n")
        for u in want:
            h.write(f"{step}\t{u}\t{'kept' if u in keep else 'no call left after the left-out contigs: dropped from the list'}\n")
    print(",".join(keep))


# ---- view ----------------------------------------------------------------------------------------------------
def view(O, s3f, excluded_dir, sheet, vdir):
    animals = Names(sheet)
    left_bins, left_contigs, _taxa = load_left(excluded_dir, animals)
    VO, VF = f"{vdir}/O", f"{vdir}/stage3f"
    for d in (VO, VF):
        if os.path.lexists(d):
            shutil.rmtree(d) if not os.path.islink(d) else os.remove(d)
    os.makedirs(VO)
    log = []

    special = {"stage3m_binning", "contig_domain", "bin_function_table", "funcgen", "context.json"}
    for name in sorted(os.listdir(O)):
        src = f"{O}/{name}"
        if name in RERUN_DIRS or name == "excluded_bins":
            continue
        if name in special or name.startswith("stage3c_assembly"):
            continue
        link(src, f"{VO}/{name}")
    for name in RERUN_DIRS:
        os.makedirs(f"{VO}/{name}")

    # context.json: paths into O point into the view
    ctx = json.load(open(f"{O}/context.json"))
    real_o = os.path.realpath(O)

    marker = f"/post/{os.path.basename(O.rstrip('/'))}/"

    def repoint(v):
        """A path into the set -> the same path in the view: by the set folder itself, or (a context written
        elsewhere, as on the stand-in) by its `post/<set>/` part."""
        if isinstance(v, str):
            for root in {O.rstrip("/"), real_o}:
                if v.startswith(root + "/"):
                    return os.path.abspath(VO) + v[len(root):]
            if v.startswith("/") and marker in v:
                return os.path.abspath(VO) + "/" + v.split(marker, 1)[1]
        return v
    new_ctx = {k: repoint(v) for k, v in ctx.items()}
    for key in ("bin_function_table", "level_comparison_genes"):
        if key in new_ctx and not os.path.abspath(new_ctx[key]).startswith(os.path.abspath(VO) + "/"):
            sys.exit(f"context.json {key} = {ctx[key]} does not point into the set {O}; cannot point it into the view")
    json.dump(new_ctx, open(f"{VO}/context.json", "w"), indent=1)

    # stage3m_binning: all/, analysis/all/, runs/<run>/ and analysis/runs/<run>/
    sb = f"{O}/stage3m_binning"
    for part in ("all", "analysis/all"):
        if not os.path.exists(f"{sb}/{part}/bins.tsv"):
            continue
        n = filter_lines(f"{sb}/{part}/bins.tsv", f"{VO}/stage3m_binning/{part}/bins.tsv",
                         BinDrop(animals, left_bins, "run_accession", "bin"))
        log.append((f"stage3m_binning/{part}/bins.tsv", *n))
        if not os.path.exists(f"{sb}/{part}/summary.tsv"):
            continue
        if part == "analysis/all" and open(f"{sb}/all/summary.tsv").read() == open(f"{sb}/{part}/summary.tsv").read():
            # binning_tables.py writes the same per-run summary (every bin of the run) for the analysis set
            shutil.copyfile(f"{VO}/stage3m_binning/all/summary.tsv", f"{VO}/stage3m_binning/{part}/summary.tsv")
            continue
        summary(f"{sb}/{part}/bins.tsv", f"{VO}/stage3m_binning/{part}/bins.tsv", f"{sb}/{part}/summary.tsv",
                f"{VO}/stage3m_binning/{part}/summary.tsv")
    for part in ("runs", "analysis/runs"):
        if not os.path.isdir(f"{sb}/{part}"):
            continue
        for run in sorted(os.listdir(f"{sb}/{part}")):
            src, dst = f"{sb}/{part}/{run}", f"{VO}/stage3m_binning/{part}/{run}"
            s = animals.sample(run)
            if not any(k[0] == s for k in left_bins):
                link(src, dst)
                continue
            os.makedirs(dst)
            for entry in sorted(os.listdir(src)):
                if entry == "bins.tsv":
                    filter_lines(f"{src}/bins.tsv", f"{dst}/bins.tsv", BinDrop(animals, left_bins, "run_accession", "bin"))
                elif entry == "refined_bins":
                    os.makedirs(f"{dst}/refined_bins")
                    for fa in sorted(os.listdir(f"{src}/refined_bins")):
                        if fa.endswith(".fa") and (s, fa[:-3]) in left_bins:
                            continue
                        link(os.path.realpath(f"{src}/refined_bins/{fa}"), f"{dst}/refined_bins/{fa}")
                else:
                    link(f"{src}/{entry}", f"{dst}/{entry}")
    for marker in (".runs_all_linked", "analysis/.runs_linked"):
        if os.path.exists(f"{sb}/{marker}"):
            shutil.copyfile(f"{sb}/{marker}", f"{VO}/stage3m_binning/{marker}")

    # contig_domain
    cd = f"{O}/contig_domain"
    os.makedirs(f"{VO}/contig_domain")
    for entry in sorted(os.listdir(cd)):
        if entry in ("contig_domain.tsv", "contig_domain_labels.tsv.gz"):
            n = filter_lines(f"{cd}/{entry}", f"{VO}/contig_domain/{entry}",
                             ContigDrop(animals, left_contigs, "run_accession", "contig"))
            log.append((f"contig_domain/{entry}", *n))
        else:
            link(f"{cd}/{entry}", f"{VO}/contig_domain/{entry}")

    # stage3c_assembly and its per-group splits: hits tables without the left-out contigs
    for name in sorted(os.listdir(O)):
        if not name.startswith("stage3c_assembly"):
            continue
        os.makedirs(f"{VO}/{name}")
        for entry in sorted(os.listdir(f"{O}/{name}")):
            src = f"{O}/{name}/{entry}"
            if entry.startswith("hits") and entry.endswith(".tsv"):
                with open(src) as h:
                    head = h.readline().rstrip("\n").split("\t")
                if "contig" in head and "run_accession" in head:
                    n = filter_lines(src, f"{VO}/{name}/{entry}",
                                     ContigDrop(animals, left_contigs, "run_accession", "contig"))
                    log.append((f"{name}/{entry}", *n))
                    continue
            link(src, f"{VO}/{name}/{entry}")

    # the bin tables the reruns read
    for rel in ("bin_function_table/bin_function_table.tsv", "funcgen/funcgen_bins.tsv"):
        d = os.path.dirname(rel)
        os.makedirs(f"{VO}/{d}", exist_ok=True)
        for entry in sorted(os.listdir(f"{O}/{d}")):
            if f"{d}/{entry}" == rel:
                n = filter_lines(f"{O}/{rel}", f"{VO}/{rel}", BinDrop(animals, left_bins, None, "bin_id"))
                log.append((rel, *n))
            else:
                link(f"{O}/{d}/{entry}", f"{VO}/{d}/{entry}")

    # stage3f: the contig hit tables of the runs with a left-out contig
    os.makedirs(f"{VF}/runs")
    for entry in sorted(os.listdir(s3f)):
        if entry != "runs":
            link(f"{s3f}/{entry}", f"{VF}/{entry}")
    touched = {s for s, _c in left_contigs}
    for run in sorted(os.listdir(f"{s3f}/runs")):
        src, dst = f"{s3f}/runs/{run}", f"{VF}/runs/{run}"
        s = animals.sample(run)
        if s not in touched:
            link(src, dst)
            continue
        os.makedirs(dst)
        for entry in sorted(os.listdir(src)):
            hits = f"{src}/{entry}/hits.tsv.gz"
            if (entry.startswith("blastn_") or entry == "phibase_genes") and os.path.exists(hits):
                os.makedirs(f"{dst}/{entry}")
                for e2 in sorted(os.listdir(f"{src}/{entry}")):
                    if e2 != "hits.tsv.gz":
                        link(f"{src}/{entry}/{e2}", f"{dst}/{entry}/{e2}")
                n = filter_lines(hits, f"{dst}/{entry}/hits.tsv.gz",
                                 ContigDrop(animals, left_contigs, run=run, index=0,
                                            strip_gene=entry == "phibase_genes"))
                log.append((f"stage3f/runs/{run}/{entry}/hits.tsv.gz", *n))
            else:
                link(f"{src}/{entry}", f"{dst}/{entry}")

    # Never let a rerun write into the set: the rerun folders must be real, empty and inside the view.
    for name in RERUN_DIRS:
        p = f"{VO}/{name}"
        if os.path.islink(p) or os.listdir(p):
            sys.exit(f"{p} is not an empty real folder")
    write(f"{vdir}/view_filtered.tsv", ["table", "rows", "left_out"],
          [{"table": t, "rows": a, "left_out": b} for t, a, b in log])
    print(f"view {vdir}: {len(left_bins)} bins and {len(left_contigs)} contigs left out; "
          f"{len(log)} tables filtered (view_filtered.tsv)")


if __name__ == "__main__":
    cmd, args = (sys.argv[1], sys.argv[2:]) if len(sys.argv) > 1 else ("", [])
    fn, n = {"view": (view, 5), "summary": (summary, 4), "s11a": (s11a, 4), "present": (present, 4)}.get(cmd, (None, -1))
    if fn is None or len(args) != n:
        sys.exit(__doc__)
    fn(*args)
