"""Pantoea ananatis contigs: the contigs of docs/plant_taxa_contig_hits.tsv whose best ANIb match is a
Pantoea ananatis reference, with their genes and their relation to the Stage 3m Pantoea bins.

Subcommands (one per rule in workflow/rules/pananatis_contigs.smk):

  seqs   <hits.tsv> <asm_dir> '<settings json>' <out.fa> <out selected.tsv>
         The selected contigs in one FASTA, every sequence renamed <run>__<contig>.
  genes  <contigs.fa> <out.faa> <out genes.tsv> <out.gff>
         pyrodigal metagenomic gene calling (the contigs are unbinned fragments, too little sequence to train
         a single-genome model). Protein ids: <run>__<contig>_<n>.
  table  <hits.tsv> <ref_meta.tsv> <gtdbtk.summary.tsv> <bin_all_dir> <bin_analysis_dir>
         <genes.tsv> <eggnog.annotations.tsv> <anib_dir> <asm_dir> '<settings json>' <out.tsv>
         One row per selected contig: sample, host, length, depth, Kraken2 label, Stage 3m bin, ANIb and
         aligned fraction against every Pantoea reference of the screen, the bin relation, the genes and the
         Stage 3c geNomad plasmid and virus scores (blank where geNomad has no row for the contig).
"""

import collections
import csv
import gzip
import json
import os
import pathlib
import sys


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def fasta(path):
    name, seq = None, []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        for line in handle:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            elif name is not None:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def selected(hits_tsv, settings):
    """The hit rows whose best match is the configured genus and species, in the table's own order."""
    s = json.loads(settings)
    return [r for r in read_tsv(hits_tsv)
            if r["best_genus"] == s["genus"] and r["best_species"] == s["species"]]


def cmd_seqs(hits_tsv, asm_dir, settings, out_fa, out_selected):
    rows = selected(hits_tsv, settings)
    want = collections.defaultdict(set)
    for r in rows:
        want[r["run_accession"]].add(r["contig"])
    seqs = {}
    for run in sorted(want):
        for name, seq in fasta(f"{asm_dir}/{run}/megahit/asm/{run}.contigs.fa"):
            if name in want[run]:
                seqs[(run, name)] = seq
    missing = [(run, c) for run, cs in want.items() for c in cs if (run, c) not in seqs]
    assert not missing, missing
    with open(out_fa, "w") as handle:
        for r in rows:
            key = (r["run_accession"], r["contig"])
            handle.write(f">{r['run_accession']}__{r['contig']}\n{seqs[key]}\n")
    with open(out_selected, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"seqs: {len(rows)} contigs in {len(want)} runs")


def cmd_genes(contigs_fa, out_faa, out_genes, out_gff):
    import pyrodigal  # only the gene-calling rule has the pyrodigal environment

    recs = list(fasta(contigs_fa))
    finder = pyrodigal.GeneFinder(meta=True)
    n = 0
    with open(out_faa, "w") as fp, open(out_genes, "w") as ft, open(out_gff, "w") as fg:
        ft.write("run_accession\tcontig\tprotein\tgene_index\tstart\tend\tstrand\tpartial\ttranslation_table\n")
        fg.write("##gff-version  3\n")
        for name, seq in recs:
            run, contig = name.split("__", 1)
            gs = finder.find_genes(seq.encode())
            gs.write_translations(fp, sequence_id=name)
            for i, g in enumerate(gs, 1):
                pid = f"{name}_{i}"
                strand = "+" if g.strand == 1 else "-"
                partial = f"{int(g.partial_begin)}{int(g.partial_end)}"
                ft.write(f"{run}\t{contig}\t{pid}\t{i}\t{g.begin}\t{g.end}\t{strand}\t{partial}\t"
                         f"{g.translation_table}\n")
                fg.write(f"{name}\tpyrodigal_v{pyrodigal.__version__}\tCDS\t{g.begin}\t{g.end}\t{g.score:.1f}\t"
                         f"{strand}\t0\tID={pid};partial={partial};transl_table={g.translation_table}\n")
            n += len(gs)
    print(f"genes: {n} genes on {len(recs)} contigs (pyrodigal {pyrodigal.__version__}, meta mode)")


def bin_members(run_dir):
    """contig -> bin for the refined bins of one Stage 3m run directory (none when the run was not binned)."""
    out = {}
    d = pathlib.Path(run_dir) / "refined_bins"
    if d.is_dir():
        for fa in sorted(d.glob("*.fa")):
            for name, _ in fasta(fa):
                out[name] = fa.name[:-3]
    return out


def read_eggnog(path):
    """query -> annotation row of an eggNOG-mapper annotations file (## comments, header line `#query`)."""
    with open(path, newline="") as handle:
        lines = [ln for ln in handle if not ln.startswith("##")]
    rows = csv.DictReader(lines, delimiter="\t")
    rows.fieldnames = [f.lstrip("#") for f in (rows.fieldnames or [])]
    return {r["query"]: r for r in rows}


def clean(value):
    """An eggNOG field as a short token: `-` and empty mean no annotation."""
    value = (value or "").strip()
    return "" if value in ("", "-") else value


def gene_tokens(genes, ann):
    """`<n>:<start>-<end><strand>:<name>:<KO>` per gene of one contig, and the description list."""
    tokens, descriptions, named = [], [], []
    for g in genes:
        a = ann.get(g["protein"], {})
        name = clean(a.get("Preferred_name"))
        ko = clean(a.get("KEGG_ko")).split(",")[0].replace("ko:", "")
        strand = g["strand"]
        tokens.append(f"{g['gene_index']}:{g['start']}-{g['end']}{strand}:{name or '-'}:{ko or '-'}")
        descriptions.append(f"{g['gene_index']}:{clean(a.get('Description')) or 'no eggNOG annotation'}")
        if name:
            named.append(name)
    return tokens, descriptions, named


def cmd_table(hits_tsv, ref_meta, gtdbtk, bin_all, bin_analysis, genes_tsv, eggnog, anib_dir, asm_dir,
              settings, out_tsv):
    s = json.loads(settings)
    rows = selected(hits_tsv, settings)
    refs = [r for r in read_tsv(ref_meta) if r["genus"] == s["genus"]]
    refs.sort(key=lambda r: r["refseq_accession"])

    # GTDB-Tk species of every Stage 3m bin, and the bins of the configured genus per run.
    gtdb, genus_bins = {}, collections.defaultdict(list)
    for r in read_tsv(gtdbtk):
        run, _, b = r["user_genome"].partition("__")
        gtdb[(run, b)] = r["classification"]
        if f";g__{s['genus']};" in r["classification"] + ";":
            genus_bins[run].append(b)

    genes = collections.defaultdict(list)
    for g in read_tsv(genes_tsv):
        genes[(g["run_accession"], g["contig"])].append(g)
    ann = read_eggnog(eggnog)

    # ANIb of every selected contig against every reference of the genus, where minimap2 found a candidate pair.
    anib = {}
    for run in sorted({r["run_accession"] for r in rows}):
        for a in read_tsv(f"{anib_dir}/{run}/anib.tsv"):
            anib[(run, a["contig"], a["refseq_accession"])] = a

    # Stage 3c geNomad aggregated scores of the selected contigs.
    genomad = {}
    for run in sorted({r["run_accession"] for r in rows}):
        path = f"{asm_dir}/{run}/genomad/gn/{run}.contigs_aggregated_classification/" \
               f"{run}.contigs_aggregated_classification.tsv"
        for g in read_tsv(path):
            genomad[(run, g["seq_name"])] = g

    out, counts = [], collections.Counter()
    for r in rows:
        run, contig = r["run_accession"], r["contig"]
        quality = {}
        if os.path.exists(f"{bin_analysis}/runs/{run}/bins.tsv"):
            quality = {q["bin"]: q["quality"] for q in read_tsv(f"{bin_analysis}/runs/{run}/bins.tsv")}
        b = bin_members(f"{bin_analysis}/runs/{run}").get(contig, "")
        low = "" if b else bin_members(f"{bin_all}/runs/{run}").get(contig, "")
        in_bin = b or low
        pantoea_bins = sorted(genus_bins.get(run, []))
        if in_bin and in_bin in pantoea_bins:
            relation = f"in_{s['genus'].lower()}_bin"
        elif pantoea_bins:
            relation = f"next_to_{s['genus'].lower()}_bin"
        else:
            relation = f"no_{s['genus'].lower()}_bin_in_run"
        counts[relation] += 1
        gs = sorted(genes[(run, contig)], key=lambda g: int(g["gene_index"]))
        tokens, descriptions, named = gene_tokens(gs, ann)
        row = dict(
            run_accession=run, sample_id=r["sample_id"], host=r["host"], batch=r["batch"], group=r["group"],
            contig=contig, length_bp=r["length_bp"], mean_depth=r["mean_depth"],
            kraken2_label=r["kraken2_label"], kraken2_taxid=r["kraken2_taxid"],
            bin=b, bin_quality=quality.get(b, ""), low_quality_bin=low,
            bin_gtdb_classification=gtdb.get((run, in_bin), ""),
            bin_relation=relation,
            genus_bins_in_run=";".join(f"{x} [{gtdb.get((run, x), '').rsplit(';s__', 1)[-1]}]"
                                       for x in pantoea_bins),
            best_accession=r["best_accession"], best_anib_ani=r["anib_ani"],
            best_anib_aligned_fraction=r["anib_aligned_fraction"],
            genes_n=len(gs), genes_named_n=len(named),
            genes=";".join(tokens), gene_products=";".join(descriptions))
        for ref in refs:
            acc, label = ref["refseq_accession"], f"{ref['species']}_{ref['refseq_accession']}"
            hit = anib.get((run, contig, acc))
            row[f"ani_{label}"] = hit["ani"] if hit else ""
            row[f"aligned_fraction_{label}"] = hit["aligned_fraction"] if hit else ""
            row[f"fragments_{label}"] = hit["fragments"] if hit else ""
        g = genomad.get((run, contig), {})
        row["genomad_plasmid_score"] = g.get("plasmid_score", "")
        row["genomad_virus_score"] = g.get("virus_score", "")
        out.append(row)
    cols = list(out[0])
    with open(out_tsv, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print(f"table: {len(out)} contigs, {sum(int(r['genes_n']) for r in out)} genes, "
          + ", ".join(f"{k} {v}" for k, v in sorted(counts.items())))


if __name__ == "__main__":
    cmds = {"seqs": cmd_seqs, "genes": cmd_genes, "table": cmd_table}
    cmds[sys.argv[1]](*sys.argv[2:])
