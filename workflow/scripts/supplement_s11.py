"""Supplementary Table S11, public bat diet metagenomes: the finished samples of the public_bats module.

Outputs (all under supplement/):
- S11a_public_bat_samples.tsv: one row per sample: source project with its BioProject title, submitter, SRA
  release date and publication (docs/bat_diet_selection/bioprojects.tsv), BioSample, SRA runs, host species, diet,
  captivity and country (docs/bat_diet_selection.tsv), quality-filtered read pairs, assembly size, contigs, N50 and
  longest contig, host (eukaryotic) and bacterial shares of the assembly, bins by CheckM2 quality, the bacterial
  genera of the assembly and the GTDB names of the high- and medium-quality bins.
- S11b_public_bat_bins.tsv: one row per refined bin: CheckM2 quality and size, GTDB-Tk classification, lowest
  defined GTDB rank and name, closest reference and ANI.
- S11_columns.tsv: column dictionary of both.

Bacterial genera: Kraken2 (NCBI taxonomy, the Stage 3d index) on every contig; a contig counts for the genus at or
above its taxon, and a genus is listed when its contigs hold at least `min_genus_pct` % of the bp assigned to
Bacteria. Bin quality tiers are those of `binning.quality` (CheckM2), the same calls as the sample summaries; the
GTDB name columns of S11a cover the `binning.analysis_qualities` tiers only (low-quality bins enter no analysis), S11b
lists every bin.

usage: supplement_s11.py @<settings file> <s11a> <s11b> <columns>
"""
import csv
import gzip
import json
import sys
from collections import defaultdict

S = json.load(open(sys.argv[1][1:]))
OUT_A, OUT_B, OUT_COLS = sys.argv[2:5]
RES = S["results"]
RANKS = ["d", "p", "c", "o", "f", "g", "s"]
RANK_NAMES = dict(zip(RANKS, ["domain", "phylum", "class", "order", "family", "genus", "species"]))


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="raise")
        w.writeheader()
        w.writerows(rows)


def tier(comp, cont):
    for name in ("high", "medium"):
        q = S["quality"][name]
        if comp >= q["completeness"] and cont <= q["contamination"]:
            return name
    return "low"


def gtdb_lowest(classification):
    """Lowest defined rank of a GTDB string and its name with the rank prefix (e.g. `g__Asaia`)."""
    parts = [p for p in classification.split(";") if len(p) > 3 and p[1:3] == "__"]
    if not parts or classification.startswith("Unclassified"):
        return "unclassified", classification or "unclassified"
    last = parts[-1]
    return RANK_NAMES[last[0]], last


def kraken_genera(report_path):
    """taxid -> genus name for every taxon at or below a genus, and the set of taxids under Bacteria."""
    genus_of, bacteria, stack = {}, set(), []
    with open(report_path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rank, taxid, raw = f[3], f[4], f[5]
            level = len(raw) - len(raw.lstrip(" "))
            name = raw.strip()
            while stack and stack[-1][0] >= level:
                stack.pop()
            stack.append((level, taxid, rank, name))
            if any(t == "2" for _, t, _, _ in stack):
                bacteria.add(taxid)
            genus = next((n for _, _, r, n in reversed(stack) if r == "G"), None)
            if genus:
                genus_of[taxid] = genus
    return genus_of, bacteria


projects = {r["project"]: r for r in read(S["bioprojects"])}
selection = defaultdict(list)
for r in read(S["selection"]):
    selection[r["sample_alias"]].append(r)

rows_a, rows_b = [], []
for sample in S["samples"]:
    sheet = S["sample_sheet"][sample]
    sel = selection[sample]
    if len(sel) != 1:
        sys.exit(f"{sample}: {len(sel)} rows in {S['selection']}, expected 1")
    sel = sel[0]
    if sel["project"] != sheet["project"] or sel["run_accession"].split(",") != sheet["runs"]:
        sys.exit(f"{sample}: project / runs differ between {S['selection']} and public_bats.samples")
    if sheet["project"] not in projects:
        sys.exit(f"{sample}: project {sheet['project']} not in {S['bioprojects']}")
    proj = projects[sheet["project"]]
    summ = read(f"{RES}/{sample}/summary.tsv")[0]

    # Bins: CheckM2 quality + GTDB-Tk.
    checkm2 = read(f"{RES}/{sample}/bins/refined_bins.checkm2.tsv")
    gtdb = {r["user_genome"]: r for r in read(f"{RES}/{sample}/gtdbtk/gtdbtk.summary.tsv")}
    if set(gtdb) != {f"{sample}__{r['Name']}" for r in checkm2}:
        sys.exit(f"{sample}: GTDB-Tk genomes differ from the CheckM2 bins")
    tiers = defaultdict(int)
    names, genera = [], []
    for c in sorted(checkm2, key=lambda r: int(r["Name"].split(".")[-1])):
        comp, cont = float(c["Completeness"]), float(c["Contamination"])
        q = tier(comp, cont)
        tiers[q] += 1
        tiers["mimag_high"] += comp > 90 and cont < 5
        g = gtdb[f"{sample}__{c['Name']}"]
        rank, name = gtdb_lowest(g["classification"])
        if g.get("closest_genome_ani", "N/A") not in ("N/A", ""):
            ani, ani_src, ref = g["closest_genome_ani"], "closest_genome", g["closest_genome_reference"]
        elif g.get("closest_placement_ani", "N/A") not in ("N/A", ""):
            ani, ani_src, ref = g["closest_placement_ani"], "closest_placement", g["closest_placement_reference"]
        else:
            ani, ani_src, ref = "", "none", ""
        genus = next((p[3:] for p in g["classification"].split(";") if p.startswith("g__") and len(p) > 3), "")
        rows_b.append({
            "sample": sample, "bin_id": f"{sample}__{c['Name']}", "bin": c["Name"], "quality": q,
            "in_analysis_set": "yes" if q in S["analysis_qualities"] else "no",
            "completeness": c["Completeness"], "contamination": c["Contamination"],
            "mimag_high": "yes" if comp > 90 and cont < 5 else "no",
            "size_bp": c["Genome_Size"], "contigs": c["Total_Contigs"], "contig_n50": c["Contig_N50"],
            "gc_content": c["GC_Content"],
            "gtdb_classification": g["classification"], "gtdb_lowest_rank": rank, "gtdb_name": name,
            "gtdb_genus": genus, "gtdb_closest_reference": ref, "gtdb_ani": ani, "gtdb_ani_source": ani_src,
            "gtdb_method": g.get("classification_method", ""), "gtdb_warnings": g.get("warnings", ""),
        })
        if q in S["analysis_qualities"]:
            names.append(f"{c['Name']} {name}")
            if genus:
                genera.append(genus)
    for t in ("high", "medium", "low", "mimag_high"):
        if tiers[t] != int(summ[f"bins_{t}"]):
            sys.exit(f"{sample}: {tiers[t]} {t} bins here, summary.tsv says {summ[f'bins_{t}']}")

    # Bacterial genera of the assembly (Kraken2 per contig, by bp).
    genus_of, bacteria = kraken_genera(f"{RES}/{sample}/kraken2/report.txt")
    genus_bp, bact_bp, total_bp = defaultdict(int), 0, 0
    with gzip.open(f"{RES}/{sample}/contig_labels.tsv.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            n = int(r["length"])
            total_bp += n
            if r["kraken2_taxid"] in bacteria:
                bact_bp += n
                if r["kraken2_taxid"] in genus_of:
                    genus_bp[genus_of[r["kraken2_taxid"]]] += n
    if total_bp != int(summ["total_bp"]):
        sys.exit(f"{sample}: contig labels hold {total_bp} bp, summary.tsv {summ['total_bp']}")
    listed = [(g, 100 * bp / bact_bp) for g, bp in sorted(genus_bp.items(), key=lambda x: (-x[1], x[0]))
              if bact_bp and 100 * bp / bact_bp >= S["min_genus_pct"]]

    rows_a.append({
        "sample": sample, "group": sheet["group"], "project": sheet["project"],
        "study_title": proj["study_title"], "submitter": proj["submitter"], "release_date": proj["release_date"],
        "linked_publication": proj["linked_publication"], "linked_publication_basis": proj["linked_publication_basis"],
        "biosample": sel["biosample"],
        "sra_runs": ",".join(sheet["runs"]), "host_species": sel["host_species"], "diet": sel["diet"],
        "wild_captive": sel["wild_captive"], "country": sel["country"], "instrument": sel["instrument"],
        "read_pairs_kept": summ["read_pairs_kept"], "assembly_bp": summ["total_bp"], "contigs": summ["contigs"],
        "n50": summ["n50"], "longest_contig": summ["longest"], "contigs_ge_1500": summ["contigs_ge_1500"],
        "host_eukaryotic_bp_pct": summ.get("host_eukaryote_bp_pct", summ.get("eukaryotic_bp_pct")),
        "bacterial_bp_pct": round(100 * bact_bp / total_bp, 2) if total_bp else 0,
        "unclassified_bp_pct": summ["unclassified_bp_pct"], "mapped_reads_pct": summ["mapped_reads_pct"],
        "bins": len(checkm2), "bins_high": tiers["high"], "bins_medium": tiers["medium"], "bins_low": tiers["low"],
        "bins_mimag_high": tiers["mimag_high"],
        "bacterial_genera_n": len(genus_bp),
        "bacterial_genera": "; ".join(f"{g} ({p:.1f}%)" for g, p in listed),
        "bin_gtdb_genera": "; ".join(sorted(set(genera))),
        "bin_gtdb_names": "; ".join(names),
    })

min_pct = S["min_genus_pct"]
an = " and ".join(S["analysis_qualities"])
q = S["quality"]
SEL = S["selection"]
BP = S["bioprojects"]
SUMM = "results/public_bats/<sample>/summary.tsv"
CM2 = "results/public_bats/<sample>/bins/refined_bins.checkm2.tsv"
GT = "results/public_bats/<sample>/gtdbtk/gtdbtk.summary.tsv"
KR = "results/public_bats/<sample>/contig_labels.tsv.gz + kraken2/report.txt"
tier_def = (f"high = completeness >= {q['high']['completeness']} % and contamination <= "
            f"{q['high']['contamination']} %; medium = completeness >= {q['medium']['completeness']} % and "
            f"contamination <= {q['medium']['contamination']} %; low = the rest (CheckM2, binning.quality)")
A_COLS = [
    ("sample", "Sample name in the source project (SRA sample alias); the key of S11a and S11b.", SEL),
    ("group", "test = fruit- or nectar-eating bat; control = insect-eating bat.", "config public_bats.samples"),
    ("project", "Source BioProject of the reads.", SEL),
    ("study_title", "BioProject title (NCBI BioProject record).", BP),
    ("submitter", "Submitting institution: owner organisation of the BioProject submission, with a participant "
     "organisation in brackets where the record names one.", BP),
    ("release_date", "Public release date of the project's runs in NCBI SRA (RunInfo ReleaseDate), YYYY-MM-DD.", BP),
    ("linked_publication", "PMID and DOI of the article reporting the data. No BioProject or SRA record links a "
     "publication; see linked_publication_basis.", BP),
    ("linked_publication_basis", "How the article was matched: accession cited in the article (ENA cross-reference "
     "from Europe PMC) or, where the article gives no accession, submitting institution and study design.", BP),
    ("biosample", "BioSample accession.", SEL),
    ("sra_runs", "SRA runs downloaded and merged for the sample.", SEL),
    ("host_species", "Bat species as given in the BioSample record.", SEL),
    ("diet", "Diet of the host species: frugivory, nectarivory or insectivory.", SEL),
    ("wild_captive", "Wild or captive host, as stated (or not) in the record.", SEL),
    ("country", "Country and region of sampling.", SEL),
    ("instrument", "Sequencing instrument.", SEL),
    ("read_pairs_kept", "Read pairs after fastp quality filtering (the assembly input).", SUMM),
    ("assembly_bp", "Total length of the MEGAHIT contigs (>= 200 bp), bp. No host removal.", SUMM),
    ("contigs", "Number of contigs.", SUMM),
    ("n50", "Contig N50, bp.", SUMM),
    ("longest_contig", "Longest contig, bp.", SUMM),
    ("contigs_ge_1500", "Contigs of at least 1,500 bp (the binning minimum).", SUMM),
    ("host_eukaryotic_bp_pct", "Share of assembled bp on contigs Kraken2 places under Eukaryota (host label; the "
     "Kraken2 index has human as its only eukaryote, so bat contigs are mostly unclassified).", SUMM),
    ("bacterial_bp_pct", "Share of assembled bp on contigs Kraken2 places under Bacteria.", KR),
    ("unclassified_bp_pct", "Share of assembled bp on contigs Kraken2 leaves unclassified.", SUMM),
    ("mapped_reads_pct", "Quality-filtered reads mapped back to the contigs (bowtie2), %.", SUMM),
    ("bins", "metaWRAP refined bins (-c 50 -x 10 in CheckM1), all quality tiers.", CM2),
    ("bins_high", f"Bins of high quality: {tier_def}.", CM2),
    ("bins_medium", "Bins of medium quality (see bins_high).", CM2),
    ("bins_low", "Bins of low quality (see bins_high); in no analysis.", CM2),
    ("bins_mimag_high", "Bins with completeness > 90 % and contamination < 5 % (MIMAG high-quality thresholds "
     "without the rRNA/tRNA criteria); a subset of the tiers above.", CM2),
    ("bacterial_genera_n", "Bacterial genera (NCBI taxonomy) with at least one contig assigned by Kraken2.", KR),
    ("bacterial_genera", f"Bacterial genera holding >= {min_pct} % of the bp Kraken2 assigns to Bacteria, largest "
     "first, with that share in brackets. A contig counts for the genus at or above its Kraken2 taxon; contigs "
     "assigned above genus count for no genus.", KR),
    ("bin_gtdb_genera", f"Distinct GTDB genera of the {an}-quality bins (GTDB-Tk 2.4.1, release 220); bins without "
     "a genus are left out.", GT),
    ("bin_gtdb_names", f"Each {an}-quality bin with its lowest defined GTDB rank and name (s__ species, g__ genus, "
     "f__ family ...), in bin order. Every bin is in S11b.", GT),
]
B_COLS = [
    ("sample", "Sample name; joins S11a.", CM2),
    ("bin_id", "Bin identifier, `<sample>__<bin>` (the GTDB-Tk genome name).", GT),
    ("bin", "metaWRAP refined bin name.", CM2),
    ("quality", f"Quality tier: {tier_def}.", CM2),
    ("in_analysis_set", f"yes for {an}-quality bins, the bins every downstream analysis uses.", "binning.analysis_qualities"),
    ("completeness", "CheckM2 completeness, %.", CM2),
    ("contamination", "CheckM2 contamination, %.", CM2),
    ("mimag_high", "yes when completeness > 90 % and contamination < 5 %.", CM2),
    ("size_bp", "Bin size, bp.", CM2),
    ("contigs", "Contigs in the bin.", CM2),
    ("contig_n50", "Contig N50 of the bin, bp.", CM2),
    ("gc_content", "GC content (fraction).", CM2),
    ("gtdb_classification", "GTDB-Tk classify_wf classification (release 220, --skip_ani_screen, as the Stage 3m "
     "bins); an empty rank (e.g. `s__`) means no assignment at that rank.", GT),
    ("gtdb_lowest_rank", "Lowest rank with a name in gtdb_classification.", GT),
    ("gtdb_name", "Name at gtdb_lowest_rank, with the GTDB rank prefix.", GT),
    ("gtdb_genus", "GTDB genus; empty when the bin has none.", GT),
    ("gtdb_closest_reference", "GTDB reference genome behind gtdb_ani.", GT),
    ("gtdb_ani", "ANI to the closest GTDB reference genome, %: closest_genome_ani when GTDB-Tk reports it (within "
     "the species radius), else closest_placement_ani; empty when neither exists.", GT),
    ("gtdb_ani_source", "closest_genome, closest_placement or none: which GTDB-Tk column gtdb_ani comes from.", GT),
    ("gtdb_method", "GTDB-Tk classification_method.", GT),
    ("gtdb_warnings", "GTDB-Tk warnings (N/A = none).", GT),
]
write(OUT_A, [c for c, _, _ in A_COLS], rows_a)
write(OUT_B, [c for c, _, _ in B_COLS], rows_b)
write(OUT_COLS, ["table", "column", "description", "source"],
      [{"table": t, "column": c, "description": d, "source": s}
       for t, cols in (("S11a_public_bat_samples.tsv", A_COLS), ("S11b_public_bat_bins.tsv", B_COLS))
       for c, d, s in cols])
print(f"S11a {len(rows_a)} samples, S11b {len(rows_b)} bins: {', '.join(S['samples'])}")
