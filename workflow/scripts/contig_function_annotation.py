"""CAZyme family and KEGG KO annotation of the proteins on bacterial contigs >= 1.5 kb (rule `contig_function_annotation`).

Usage:
  contig_function_annotation.py select SETTINGS_JSON LABELS ASM_DIR OUT_FAA OUT_SELECTED
  contig_function_annotation.py tables SETTINGS_JSON S1 SELECTED EMAPPER_ANNOTATIONS
                                       OUT_GENES OUT_CAZY OUT_KOS OUT_SUMMARY

select: per run, the MEGAHIT contigs of at least `min_contig_bp` whose results/contig_domain label is in `domains`,
and the Stage 3c pyrodigal proteins on them (gene id `<contig>_<n>`). Writes one combined FASTA with ids
`<run>__<gene>` and a table of the selected genes (a kept contig without genes gets one row with an empty gene). Fails on a contig without a label or a gene whose contig is
not in the assembly.

tables: joins the eggNOG-mapper annotations back to the selected genes. CAZy families come from the `CAZy` column,
KOs from `KEGG_ko` (the `ko:` prefix dropped); a gene with several families or KOs counts once for each. Per-sample
tables give genes and genes per Mb of selected contig bases, over all kept domains and over Kraken2 Bacteria only.
"""

import collections
import csv
import gzip
import json
import sys

CAZY_CLASSES = ["GH", "GT", "PL", "CE", "AA", "CBM"]
SEP = "__"


def cazy_class(fam):
    for c in sorted(CAZY_CLASSES, key=len, reverse=True):
        if fam.startswith(c):
            return c
    return "other"


def read_labels(path, runs):
    labels = collections.defaultdict(dict)
    with gzip.open(path, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["run_accession"] in runs:
                labels[r["run_accession"]][r["contig"]] = r["domain"]
    return labels


def contig_lengths(path):
    lengths = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                fields = line[1:].split()
                lengths[fields[0]] = int(next(f for f in fields if f.startswith("len=")).split("=")[1])
    return lengths


def select(cfg, labels_path, asm_dir, out_faa, out_selected):
    runs = cfg["runs"]
    labels = read_labels(labels_path, set(runs))
    min_bp, domains = cfg["min_contig_bp"], set(cfg["domains"])
    with open(out_faa, "w") as faa, open(out_selected, "w", newline="") as sel:
        w = csv.writer(sel, delimiter="\t", lineterminator="\n")
        w.writerow(["run_accession", "contig", "contig_bp", "domain", "gene", "query"])
        for run in runs:
            lengths = contig_lengths(f"{asm_dir}/{run}/megahit/asm/{run}.contigs.fa")
            missing = set(lengths) - set(labels[run])
            if missing:
                sys.exit(f"{run}: {len(missing)} contigs without a domain label, e.g. {sorted(missing)[0]}")
            keep = {c for c, n in lengths.items() if n >= min_bp and labels[run][c] in domains}
            n_genes, write, with_genes = 0, False, set()
            with open(f"{asm_dir}/{run}/genes/{run}.faa") as fh:
                for line in fh:
                    if line.startswith(">"):
                        gene = line[1:].split()[0]
                        contig = gene.rsplit("_", 1)[0]
                        if contig not in lengths:
                            sys.exit(f"{run}: gene {gene} on contig {contig} missing from the assembly")
                        write = contig in keep
                        if write:
                            query = f"{run}{SEP}{gene}"
                            faa.write(f">{query}\n")
                            w.writerow([run, contig, lengths[contig], labels[run][contig], gene, query])
                            n_genes += 1
                            with_genes.add(contig)
                    elif write:
                        faa.write(line)
            # Kept contigs without a predicted gene: an empty gene row, so their bases count in genes per Mb.
            for contig in sorted(keep - with_genes):
                w.writerow([run, contig, lengths[contig], labels[run][contig], "", ""])
            print(f"{run}\t{len(keep)} contigs\t{n_genes} genes", file=sys.stderr)


def split_field(value, prefix=""):
    if value in ("", "-"):
        return []
    return sorted({v[len(prefix):] if v.startswith(prefix) else v for v in value.split(",")})


def tables(cfg, s1_path, selected_path, ann_path, out_genes, out_cazy, out_kos, out_summary):
    with open(s1_path) as fh:
        s1 = {r["run_accession"]: r for r in csv.DictReader(fh, delimiter="\t")}
    ann = {}
    with open(ann_path) as fh:
        header = None
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#query"):
                header = line[1:].rstrip("\n").split("\t")
                continue
            r = dict(zip(header, line.rstrip("\n").split("\t")))
            ann[r["query"]] = r

    contig_bp = collections.defaultdict(lambda: collections.Counter())  # run -> scope -> bp
    seen_contigs = set()
    summary = collections.defaultdict(collections.Counter)
    cazy = collections.defaultdict(collections.Counter)  # (run, family) -> scope -> genes
    kos = collections.defaultdict(collections.Counter)
    with open(selected_path) as fh, gzip.open(out_genes, "wt", newline="") as og:
        w = csv.writer(og, delimiter="\t", lineterminator="\n")
        w.writerow(["run_accession", "contig", "contig_bp", "domain", "gene", "eggnog_hit", "seed_ortholog",
                    "max_annot_lvl", "preferred_name", "description", "kegg_ko", "cazy_families", "cazy_classes"])
        for r in csv.DictReader(fh, delimiter="\t"):
            run, domain = r["run_accession"], r["domain"]
            scopes = ["all", "bacteria"] if domain == "bacteria" else ["all"]
            if (run, r["contig"]) not in seen_contigs:
                seen_contigs.add((run, r["contig"]))
                for s in scopes:
                    contig_bp[run][s] += int(r["contig_bp"])
                    summary[run][f"contigs_{s}"] += 1
            if not r["gene"]:
                continue
            a = ann.get(r["query"])
            fams = split_field(a["CAZy"]) if a else []
            ko_list = split_field(a["KEGG_ko"], "ko:") if a else []
            for s in scopes:
                summary[run][f"genes_{s}"] += 1
                summary[run][f"eggnog_genes_{s}"] += a is not None
                summary[run][f"ko_genes_{s}"] += bool(ko_list)
                summary[run][f"cazy_genes_{s}"] += bool(fams)
                for f in fams:
                    cazy[(run, f)][s] += 1
                for k in ko_list:
                    kos[(run, k)][s] += 1
            w.writerow([run, r["contig"], r["contig_bp"], domain, r["gene"], int(a is not None),
                        a["seed_ortholog"] if a else "", a["max_annot_lvl"] if a else "",
                        a["Preferred_name"] if a else "", a["Description"] if a else "", ",".join(ko_list),
                        ",".join(fams), ",".join(sorted({cazy_class(f) for f in fams}))])

    def per_mb(n, run, scope):
        bp = contig_bp[run][scope]
        return f"{n / bp * 1e6:.3f}" if bp else "NA"

    def sample_cols(run):
        r = s1.get(run, {})
        return [run, r.get("sample_id", ""), r.get("host", "")]

    for path, counts, key_cols in ((out_cazy, cazy, ["cazy_family", "cazy_class"]), (out_kos, kos, ["ko"])):
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["run_accession", "sample_id", "host", *key_cols, "genes", "genes_per_mb",
                        "genes_bacteria", "genes_per_mb_bacteria"])
            for (run, key), c in sorted(counts.items()):
                keys = [key, cazy_class(key)] if len(key_cols) == 2 else [key]
                w.writerow([*sample_cols(run), *keys, c["all"], per_mb(c["all"], run, "all"),
                            c["bacteria"], per_mb(c["bacteria"], run, "bacteria")])

    with open(out_summary, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        cols = ["contigs", "contig_bp", "genes", "eggnog_genes", "ko_genes", "cazy_genes"]
        w.writerow(["run_accession", "sample_id", "host", *cols, *[f"{c}_bacteria" for c in cols]])
        for run in cfg["runs"]:
            vals = []
            for s in ("all", "bacteria"):
                vals += [summary[run][f"contigs_{s}"], contig_bp[run][s], summary[run][f"genes_{s}"],
                         summary[run][f"eggnog_genes_{s}"], summary[run][f"ko_genes_{s}"],
                         summary[run][f"cazy_genes_{s}"]]
            w.writerow([*sample_cols(run), *vals])


if __name__ == "__main__":
    mode, cfg = sys.argv[1], json.loads(sys.argv[2])
    if mode == "select":
        select(cfg, *sys.argv[3:7])
    elif mode == "tables":
        tables(cfg, *sys.argv[3:10])
    else:
        sys.exit(f"unknown mode {mode}")
