"""The three bat Escherichia coli bins against each other, against the bird bins and against the
pinned references, target `docs/bat_ecoli_trio_ani`.

Asked of the three Nathusius bat E. coli bins of the Stage 3m analysis set:

  * SRR31861040__bin.3  (bat 5574F)
  * SRR31861042__bin.1  (bat 5572F)
  * SRR31861043__bin.2  (bat BA05380)

what their pairwise ANI and aligned fraction are, what they are against the four pinned reference
genomes already in config/escherichia_pathotype_references.tsv (Nissle 1917, CFT073, ECOR53, ECOR54),
how contiguous each bin is, whether the three differ in the genes of the H7 flagellar antigen cluster,
and how all of that compares with the three bird E. coli bins (wood pigeon SRR31860993__bin.1, mallard
SRR31861009__bin.16, blackbird SRR31861030__bin.1).

Nothing is re-searched and no existing result is overwritten. The bin-against-bin ANI is the one new
measurement: skani over the six existing bin FASTAs, with the `--medium --robust` of
`escherichia_pathotype` but `--min-af 0` instead of `--min-af 15`, so that no pair is dropped from the
table by the reporting filter (the ANI estimate itself does not depend on that filter). Everything else
is read as the earlier rules left it:

  * ANI to the references, contigs and size   results/escherichia_pathotype/ani.tsv,
                                              results/escherichia_check/escherichia_check.tsv
  * the serotype call                         results/escherichia_pathotype/serotype.tsv,
                                              results/escherichia_pathotype/work/serotype_hits.tsv
  * the flagellar genes                       results/funcgen/eggnog/eggnog.annotations.tsv,
                                              results/funcgen/runs/<run>/genes.tsv
  * host and sample names                     metadata/prjna1204523_biosample_metadata.tsv

N50 is computed from the bin FASTAs (the binning tables record contigs and size but not N50); the contig
count is printed beside the one escherichia_check.tsv already holds, so a disagreement would be visible.

The public bat run (results/public_bats) is neither read nor written.

Usage: python -I workflow/scripts/bat_ecoli_trio_ani.py <skani binary> <outdir>
"""

import os
import subprocess
import sys

BINS = [
    # bin_id, run, bin, group, label
    ("SRR31861040__bin.3", "SRR31861040", "bin.3", "bat", "bat 5574F"),
    ("SRR31861042__bin.1", "SRR31861042", "bin.1", "bat", "bat 5572F"),
    ("SRR31861043__bin.2", "SRR31861043", "bin.2", "bat", "bat BA05380"),
    ("SRR31860993__bin.1", "SRR31860993", "bin.1", "bird", "wood pigeon 8A"),
    ("SRR31861009__bin.16", "SRR31861009", "bin.16", "bird", "mallard F2"),
    ("SRR31861030__bin.1", "SRR31861030", "bin.1", "bird", "blackbird A810982"),
]
TRIO = [b[0] for b in BINS[:3]]
REFS = {
    "GCF_003546975.1": "Escherichia coli Nissle 1917",
    "GCF_000007445.1": "Escherichia coli CFT073",
    "GCF_002189745.1": "Escherichia coli ECOR53",
    "GCF_002189715.1": "Escherichia coli ECOR54",
}
SKANI_ARGS = ["--medium", "--robust", "--min-af", "0"]
# The flagellar regulon as eggNOG names it; the H antigen determinant is the fliC block of region II.
FLAG_PREFIXES = ("flg", "flh", "fli", "mot", "che")
H_CLUSTER = ["fliY", "fliZ", "fliA", "fliC", "fliD", "fliS", "fliT"]

RESULTS = "results"
BIN_DIR = f"{RESULTS}/stage3m_binning/analysis/runs"


def fasta(bin_id):
    _, run, b, _, _ = next(x for x in BINS if x[0] == bin_id)
    return f"{BIN_DIR}/{run}/refined_bins/{b}.fa"


def read_tsv(path, comment=None):
    with open(path) as fh:
        header = None
        for line in fh:
            if comment and line.startswith(comment):
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                header = parts
                continue
            yield dict(zip(header, parts))


def contig_stats(path):
    lengths, n = [], 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if n:
                    lengths.append(n)
                n = 0
            else:
                n += len(line.strip())
    if n:
        lengths.append(n)
    lengths.sort(reverse=True)
    total = sum(lengths)
    n50 = n90 = 0
    running = 0
    for x in lengths:
        running += x
        if not n50 and running >= total * 0.5:
            n50 = x
        if not n90 and running >= total * 0.9:
            n90 = x
            break
    return len(lengths), total, n50, lengths[0], n90


def run_skani(skani, outdir):
    listing = os.path.join(outdir, "bins.list")
    with open(listing, "w") as fh:
        fh.write("".join(f"{os.path.abspath(fasta(b[0]))}\n" for b in BINS))
    raw = os.path.join(outdir, "skani_bin_vs_bin.tsv")
    version = subprocess.run([skani, "--version"], capture_output=True, text=True).stdout.strip()
    subprocess.run(
        ["nice", "-n", "19", skani, "dist", "--ql", listing, "--rl", listing, "-t", "2"]
        + SKANI_ARGS + ["-o", raw],
        check=True, capture_output=True, text=True,
    )
    os.remove(listing)
    by_path = {os.path.abspath(fasta(b[0])): b[0] for b in BINS}
    pairs = {}
    for row in read_tsv(raw):
        q, r = by_path[row["Query_file"]], by_path[row["Ref_file"]]
        pairs[(q, r)] = (float(row["ANI"]), float(row["Align_fraction_query"]),
                         float(row["Align_fraction_ref"]))
    return pairs, version


def main():
    skani, outdir = sys.argv[1], sys.argv[2]
    os.makedirs(outdir, exist_ok=True)

    meta = {r["sra_run_accession"]: r for r in read_tsv("metadata/prjna1204523_biosample_metadata.tsv")}
    check = {r["bin_id"]: r for r in read_tsv(f"{RESULTS}/escherichia_check/escherichia_check.tsv")}
    sero = {r["genome_id"]: r for r in read_tsv(f"{RESULTS}/escherichia_pathotype/serotype.tsv")}

    # --- assemblies -----------------------------------------------------------------------------
    with open(os.path.join(outdir, "bin_assemblies.tsv"), "w") as fh:
        fh.write("bin_id\tlabel\thost\tsample_name\tgroup\tquality\tcompleteness\tcontamination\t"
                 "contigs\tcontigs_escherichia_check\tsize_bp\tlongest_contig_bp\tn50_bp\tn90_bp\t"
                 "phylogroup\tmlst_st\tmlst_loci_called\n")
        for bin_id, run, _, group, label in BINS:
            n, total, n50, longest, n90 = contig_stats(fasta(bin_id))
            c, m = check[bin_id], meta[run]
            fh.write("\t".join(str(x) for x in [
                bin_id, label, m["host"], m["sample_name"], group, c["quality"],
                c["checkm2_completeness"], c["checkm2_contamination"], n, c["contigs"], total,
                longest, n50, n90, c["phylogroup"], c["mlst_st"], c["mlst_loci_called"]]) + "\n")

    # --- bin against bin ------------------------------------------------------------------------
    pairs, version = run_skani(skani, outdir)
    label = {b[0]: b[4] for b in BINS}
    group = {b[0]: b[3] for b in BINS}
    with open(os.path.join(outdir, "bin_vs_bin_ani.tsv"), "w") as fh:
        fh.write("query_bin\tquery_label\tquery_group\treference_bin\treference_label\t"
                 "reference_group\tcomparison\tani\taf_query\taf_reference\n")
        for q, _, _, _, _ in BINS:
            for r, _, _, _, _ in BINS:
                if q == r:
                    continue
                ani, afq, afr = pairs[(q, r)]
                kind = ("bat-bat" if group[q] == group[r] == "bat" else
                        "bird-bird" if group[q] == group[r] == "bird" else "bat-bird")
                fh.write("\t".join(str(x) for x in [
                    q, label[q], group[q], r, label[r], group[r], kind, f"{ani:.2f}",
                    f"{afq:.2f}", f"{afr:.2f}"]) + "\n")

    with open(os.path.join(outdir, "bin_vs_bin_ani_matrix.tsv"), "w") as fh:
        fh.write("ani_upper_af_of_row_genome_lower\t" + "\t".join(label[b[0]] for b in BINS) + "\n")
        for q, _, _, _, _ in BINS:
            cells = []
            for r, _, _, _, _ in BINS:
                if q == r:
                    cells.append("-")
                else:
                    ani, afq, _ = pairs[(q, r)]
                    cells.append(f"{ani:.2f}/{afq:.1f}")
            fh.write(label[q] + "\t" + "\t".join(cells) + "\n")

    # --- against the four pinned references -----------------------------------------------------
    with open(os.path.join(outdir, "bin_vs_reference_ani.tsv"), "w") as fh:
        fh.write("bin_id\tlabel\tgroup\trefseq_accession\treference\tani\taf_bin\taf_reference\n")
        rows = [r for r in read_tsv(f"{RESULTS}/escherichia_pathotype/ani.tsv")
                if r["refseq_accession"] in REFS and r["bin_id"] in label]
        order = {b[0]: i for i, b in enumerate(BINS)}
        rows.sort(key=lambda r: (order[r["bin_id"]], -float(r["ani"])))
        for r in rows:
            fh.write("\t".join([r["bin_id"], label[r["bin_id"]], group[r["bin_id"]],
                                r["refseq_accession"], REFS[r["refseq_accession"]],
                                r["ani"], r["af_bin"], r["af_reference"]]) + "\n")

    # --- flagellar genes ------------------------------------------------------------------------
    names, descr = {}, {}
    wanted = tuple(f"{b[0]}__" for b in BINS)
    for row in read_tsv(f"{RESULTS}/funcgen/eggnog/eggnog.annotations.tsv", comment="##"):
        q = row["#query"]
        if q.startswith(wanted):
            names[q] = row["Preferred_name"]
            descr[q] = row["Description"]
    coords = {}
    for bin_id, run, b, _, _ in BINS:
        for row in read_tsv(f"{RESULTS}/funcgen/runs/{run}/genes.tsv"):
            if row["bin"] == b:
                coords[row["protein"]] = (row["contig"], int(row["start"]), int(row["end"]),
                                          row["strand"])

    present = {b[0]: {} for b in BINS}
    for q, name in names.items():
        if name and name.startswith(FLAG_PREFIXES):
            present[q.rsplit("__", 1)[0]].setdefault(name, []).append(q)
    every = sorted({g for p in present.values() for g in p})
    with open(os.path.join(outdir, "flagellar_genes.tsv"), "w") as fh:
        fh.write("gene\tin_h7_cluster\t" + "\t".join(label[b[0]] for b in BINS) +
                 "\tbat_bins_with_gene\tdiffers_among_bat_bins\n")
        for g in every:
            calls = [1 if g in present[b[0]] else 0 for b in BINS]
            bats = sum(calls[:3])
            fh.write("\t".join(str(x) for x in
                               [g, "yes" if g in H_CLUSTER else "no"] + calls +
                               [f"{bats}/3", "yes" if 0 < bats < 3 else "no"]) + "\n")

    # The fliC neighbourhood, gene by gene along the contig that carries fliC.
    with open(os.path.join(outdir, "flic_contig_neighbourhood.tsv"), "w") as fh:
        fh.write("bin_id\tlabel\tcontig\tgenes_on_contig\tfliC_start\tfliC_end\tfliC_strand\t"
                 "gene_order\th7_cluster_genes_on_this_contig\n")
        for bin_id, _, _, _, lab in BINS:
            for q in present[bin_id].get("fliC", []):
                c, s, e, strand = coords[q]
                on = sorted((coords[p][1], names.get(p) or "-")
                            for p in coords if p.startswith(bin_id + "__") and coords[p][0] == c)
                order = [n for _, n in on]
                fh.write("\t".join(str(x) for x in [
                    bin_id, lab, c, len(on), s, e, strand, " ".join(order),
                    " ".join(g for g in order if g in H_CLUSTER)]) + "\n")

    # --- serotype -------------------------------------------------------------------------------
    hits = [r for r in read_tsv(f"{RESULTS}/escherichia_pathotype/work/serotype_hits.tsv")
            if r["genome_id"] in label and r["db_symbol"].startswith("fliC-")]
    best = {}
    for r in hits:
        k = r["genome_id"]
        if k not in best or float(r["identity"]) > float(best[k]["identity"]):
            best[k] = r
    with open(os.path.join(outdir, "serotype.tsv"), "w") as fh:
        fh.write("bin_id\tlabel\tgroup\tserotype_called\tO_antigen\tO_identity\tO_loci\t"
                 "H_antigen\tH_identity\tH_loci\tH_other\tbest_fliC_allele\tbest_fliC_accession\t"
                 "best_fliC_identity\tbest_fliC_coverage\tfliC_contig\tfliC_contig_start\t"
                 "fliC_contig_end\tfliC_alleles_matched\n")
        for bin_id, _, _, grp, lab in BINS:
            s = sero[bin_id]
            b = best.get(bin_id)
            n = sum(1 for r in hits if r["genome_id"] == bin_id)
            fh.write("\t".join([
                bin_id, lab, grp, s["serotype_called"], s["O_antigen"], s["O_identity"],
                s["O_loci"], s["H_antigen"], s["H_identity"], s["H_loci"], s["H_other"],
                b["db_symbol"] if b else "", b["accession"] if b else "",
                b["identity"] if b else "", b["coverage"] if b else "",
                b["contig"] if b else "", b["contig_start"] if b else "",
                b["contig_end"] if b else "", str(n)]) + "\n")

    # --- the fliC sequences of the three bat bins, compared directly ------------------------------
    def contig_seq(path, ctg):
        out, on = [], False
        with open(path) as fh2:
            for line in fh2:
                if line.startswith(">"):
                    on = line[1:].split()[0] == ctg
                elif on:
                    out.append(line.strip())
        return "".join(out).upper()

    seqs = {}
    for bin_id in TRIO:
        b = best[bin_id]
        seqs[bin_id] = contig_seq(fasta(bin_id), b["contig"])[
            int(b["contig_start"]) - 1:int(b["contig_end"])]
    with open(os.path.join(outdir, "flic_h7_pairwise.tsv"), "w") as fh:
        fh.write("bin_a\tlabel_a\tbin_b\tlabel_b\tbp_compared\tmismatches\tidentity_pct\tnote\n")
        for i, a in enumerate(TRIO):
            for b in TRIO[i + 1:]:
                sa, sb = seqs[a], seqs[b]
                n = min(len(sa), len(sb))
                # BA05380's fliC runs off the 5' end of its contig, so the shared 3' end is compared.
                xa, xb = sa[-n:], sb[-n:]
                mm = sum(1 for x, y in zip(xa, xb) if x != y)
                note = ("full length both" if len(sa) == len(sb) == 1758
                        else "truncated by the contig edge; 3'-anchored over the shared length")
                fh.write("\t".join(str(x) for x in [
                    a, label[a], b, label[b], n, mm, f"{100 * (n - mm) / n:.3f}", note]) + "\n")
    with open(os.path.join(outdir, "flic_h7.fna"), "w") as fh:
        for bin_id in TRIO:
            fh.write(f">{bin_id} {label[bin_id]} fliC-H7 "
                     f"{best[bin_id]['contig']}:{best[bin_id]['contig_start']}-"
                     f"{best[bin_id]['contig_end']} {len(seqs[bin_id])}bp\n{seqs[bin_id]}\n")

    print(f"skani: {version}; args: {' '.join(SKANI_ARGS)}")
    print(f"wrote {outdir}")


if __name__ == "__main__":
    main()
