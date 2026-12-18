"""Virulence gene families: build the clustering input, then call each family per contig and per bin.

Subcommands
-----------
proteins <phibase_faa> <phibase_meta> <settings_json> <out_faa> <out_members>
    One protein FASTA of every reference sequence of the four databases, ids rewritten to `<db>|<reference id>`:

      * vfdb / victors / ecoli_vf: the abricate nucleotide CDS FASTAs named in `settings["database_fasta"]`,
        translated in frame 1 with the standard genetic code. A trailing stop is dropped and an internal stop
        becomes `X`, so DIAMOND sees one uninterrupted protein per reference.
      * phibase: `phibase_faa`, restricted to the entries whose source organism is bacterial
        (phibase_domain.Taxonomy on the NCBI dump, the same call virulence_lens.py makes, so the two agree).

    `out_members` is one row per kept reference sequence:
        database, reference_id, gene, source_species, reference_length_aa

table <stage3f_dir> <binning_dir> <sample_sheet> <runs_file> <clusters> <members> <contig_labels> <plant_hits>
      <bin_function> <phibase_meta> <settings_json> <out_table> <out_host_group> <out_bin_flags>
    Call the families on the existing Stage 3f hit tables. Nothing is recomputed: the hit tables are read as the
    Stage 3f steps left them.

    Calling rule, per contig (bacterial contigs only, the contig-domain filter of Table 6 v4):

      1. VFDB branch: a vfdb member of the family hit with pident >= settings["vfdb_min_identity"] over an
         alignment >= settings["vfdb_min_coverage"] percent of the reference length (slen). Sufficient alone.
      2. Agreement branch: at least settings["min_other_databases"] of phibase / victors / ecoli_vf find a member
         of the family on that contig, each at its own route's existing cut-off:
           * victors / ecoli_vf, the Stage 3f contig rule the lens tables use: blastn identity >= 90 %,
             alignment >= 80 % of the reference length;
           * phibase, the Stage 3f gene-call rule: blastp identity >= 80 % over >= 60 aa, the gene call's contig
             being the pyrodigal id's prefix.
      3. A contig that satisfies both branches is one call, labelled `vfdb`; the databases that supported it are
         listed either way, so the agreement evidence behind a VFDB call is not lost.

    Lens of a call: the lens of its best-scoring supporting hit on that contig (bitscore), `shared` when the best
    hits tie across different lenses. A phibase reference takes its PHI-base host label (virulence_lens_common
    .host_label); a vfdb / victors / ecoli_vf reference takes the lens of its source species
    (config/virulence_species_lens.tsv). Bitscores are compared within a contig and across routes, so a blastp
    bitscore can decide against a blastn one; the lens is a label of the reference, never of the sample.
    Source species are kept as a list per call, over every supporting hit.

    Plant lens, stricter than either branch: the family must have a phibase member AND the contig must be
    assigned to a plant-pathogen taxon by the Stage 3n plant-taxa contig screen. The plant-lens rows are a strict
    subset of the all-hits rows.

    Bins: a call is lifted to a bin when its contig belongs to one of the bacterial analysis bins
    (`bin_function` gtdb_domain == Bacteria, the 509 of the 517 high- and medium-quality bins).

    Three tables:
      * `out_table`       one row per family: its databases, gene names, source species, branch, and its contig /
                          bin / sample counts per host group, all-hits and plant lens.
      * `out_host_group`  one row per host group and one for all animals: samples, families, families by branch
                          and by lens, contigs, bins, and the plant-lens counts.
      * `out_bin_flags`   one row per bacterial analysis bin: its families and its human / animal / plant lens
                          flags with the family lists behind them.
"""
import csv
import glob
import gzip
import json
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from virulence_source_species import source, ref_id  # noqa: E402
from phibase_domain import Taxonomy, protein_domains, read_phibase_headers  # noqa: E402
from virulence_lens_common import gene_name, host_label, species_lens  # noqa: E402
from contig_domain_common import excluded_contigs  # noqa: E402

csv.field_size_limit(10**9)

DBS = ("vfdb", "victors", "ecoli_vf")
# The Stage 3f contig rule the lens tables apply to the blastn routes, and the PHI-base gene-call rule.
BLASTN_MIN_IDENTITY, BLASTN_MIN_COVERAGE = 90.0, 80.0
PHI_MIN_IDENTITY, PHI_MIN_ALN = 80.0, 60
LENSES = ("human", "animal", "plant", "shared", "generic", "unknown")
HOST_GROUPS = ("mallard", "nathusius_bat", "blackbird", "wood_pigeon")  # the `batch` of the sample sheet

CODONS = {}
for _i, _b1 in enumerate("TCAG"):
    for _j, _b2 in enumerate("TCAG"):
        for _k, _b3 in enumerate("TCAG"):
            CODONS[_b1 + _b2 + _b3] = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[
                _i * 16 + _j * 4 + _k]


def j(xs):
    return ";".join(sorted(xs, key=str.lower))


def translate(seq):
    """Frame 1 of one CDS: trailing stop dropped, internal stops as X."""
    seq = seq.upper().replace("U", "T")
    aa = [CODONS.get(seq[i:i + 3], "X") for i in range(0, len(seq) - len(seq) % 3, 3)]
    while aa and aa[-1] == "*":
        aa.pop()
    return "".join("X" if a == "*" else a for a in aa)


def read_fasta(path):
    name, chunks = None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].rstrip("\n"), []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


# --------------------------------------------------------------------------- proteins


def build_proteins(phibase_faa, phibase_meta, settings, out_faa, out_members):
    members, seen = [], set()
    with open(out_faa, "w") as faa:
        for db in DBS:
            for header, seq in read_fasta(settings["database_fasta"][db]):
                rid = ref_id(header)
                key = (db, rid)
                if key in seen:
                    continue
                seen.add(key)
                protein = translate(seq)
                if not protein:
                    continue
                _genus, species, _basis = source(db, header)
                faa.write(f">{db}|{rid}\n{protein}\n")
                members.append({"database": db, "reference_id": rid, "gene": gene_name(header),
                                "source_species": species, "reference_length_aa": len(protein)})

        tax = Taxonomy(settings["taxonomy_nodes"], settings["taxonomy_names"])
        bacterial = {p for p, domains in protein_domains(phibase_faa, None, None, tax).items()
                     if "Bacteria" in domains}
        species_of, _taxid_of, _phen = read_phibase_headers(phibase_faa)
        gene_of = {}
        for header, _seq in read_fasta(phibase_faa):
            f = header.split("#")
            if len(f) >= 3:
                gene_of.setdefault(f[0].strip(), f[2].split("__")[0].strip())
        for header, seq in read_fasta(phibase_faa):
            protein_id = header.split("#")[0].strip()
            if protein_id not in bacterial or ("phibase", protein_id) in seen:
                continue
            seen.add(("phibase", protein_id))
            aa = seq.replace("*", "")
            faa.write(f">phibase|{protein_id}\n{aa}\n")
            members.append({"database": "phibase", "reference_id": protein_id,
                            "gene": gene_of.get(protein_id, ""),
                            "source_species": j({n.replace("_", " ") for n in species_of.get(protein_id, ())}),
                            "reference_length_aa": len(aa)})

    cols = ["database", "reference_id", "gene", "source_species", "reference_length_aa"]
    with open(out_members, "w", newline="") as out:
        w = csv.DictWriter(out, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(members)
    per_db = Counter(m["database"] for m in members)
    print(f"reference sequences: {len(members)}  " + "  ".join(f"{d}={per_db[d]}" for d in sorted(per_db)))


# --------------------------------------------------------------------------- table


def host_group(row):
    """The host group of the sample, the `batch` the rest of the manuscript tables key on.

    The blanks are their own group, so a control never joins a bird or bat count.
    """
    if row.get("group") == "control" or row.get("sample_id", "").startswith("Blank"):
        return "blank"
    return row.get("batch", "")


def build_table(stage3f_dir, binning_dir, sample_sheet, runs_file, clusters, members_path, contig_labels,
                plant_hits, bin_function, phibase_meta, settings, out_table, out_host_group, out_bin_flags):
    drop = excluded_contigs(contig_labels)
    samples = {r["run_accession"]: r for r in csv.DictReader(open(sample_sheet, newline=""), delimiter="\t")}
    runs = [l.strip() for l in open(runs_file) if l.strip()]

    # --- families -----------------------------------------------------------
    family_of = {}  # `<db>|<reference id>` -> family id (the cluster representative)
    for line in open(clusters):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2:
            family_of[f[1]] = f[0]
    fam_dbs, fam_genes, fam_species, fam_n = (defaultdict(set), defaultdict(set), defaultdict(set), Counter())
    ref_gene, ref_species = {}, {}
    for m in csv.DictReader(open(members_path, newline=""), delimiter="\t"):
        key = f"{m['database']}|{m['reference_id']}"
        fam = family_of.get(key, key)
        family_of.setdefault(key, fam)
        fam_dbs[fam].add(m["database"])
        fam_n[fam] += 1
        if m["gene"]:
            fam_genes[fam].add(m["gene"])
        for s in m["source_species"].split(";"):
            if s.strip():
                fam_species[fam].add(s.strip())
        ref_gene[key] = m["gene"]
        ref_species[key] = {s.strip() for s in m["source_species"].split(";") if s.strip()}

    # --- lens of a reference ------------------------------------------------
    sp_lens = species_lens(settings["species_lens"])
    phi_lens = {}
    for row in csv.DictReader(open(phibase_meta, newline=""), delimiter="\t"):
        phi_lens[row["protein_id"]] = host_label(row)

    def lens_of(key):
        db, rid = key.split("|", 1)
        if db == "phibase":
            return phi_lens.get(rid, "generic")
        for s in sorted(ref_species.get(key, ())):
            hit = sp_lens.get(s.lower())
            if hit and hit != "not_bacterial":
                return hit
        return "unknown"

    # --- contig -> bin, restricted to the bacterial analysis bins -----------
    wanted_bins = {r["bin_id"] for r in csv.DictReader(open(bin_function, newline=""), delimiter="\t")
                   if r["gtdb_domain"] == "Bacteria"}
    bin_of, bin_row = {}, {}
    for r in csv.DictReader(open(bin_function, newline=""), delimiter="\t"):
        if r["bin_id"] in wanted_bins:
            bin_row[r["bin_id"]] = r
    for fa in sorted(glob.glob(f"{binning_dir}/runs/*/refined_bins/*.fa")):
        run = fa.split("/runs/")[1].split("/")[0]
        bid = f"{run}__{os.path.basename(fa)[:-3]}"
        if bid not in wanted_bins:
            continue
        with open(fa) as handle:
            for line in handle:
                if line.startswith(">"):
                    bin_of[(run, line[1:].split()[0])] = bid

    # --- the contigs of the plant-taxa screen -------------------------------
    plant_contigs = set()
    for r in csv.DictReader(open(plant_hits, newline=""), delimiter="\t"):
        plant_contigs.add((r["run_accession"], r["contig"]))

    # --- the calls ----------------------------------------------------------
    # (run, contig, family) -> {"vfdb": bool, "other": set, "best": (bitscore, {lens}), "species": set}
    calls = {}

    def record(run, contig, key, bitscore, strong_vfdb):
        fam = family_of.get(key)
        if fam is None:
            return
        db = key.split("|", 1)[0]
        call = calls.get((run, contig, fam))
        if call is None:
            call = calls[(run, contig, fam)] = {"vfdb": False, "other": set(), "best": (-1.0, set()),
                                                "species": set()}
        if db == "vfdb":
            call["vfdb"] = call["vfdb"] or strong_vfdb
        else:
            call["other"].add(db)
        call["species"] |= ref_species.get(key, set())
        best, lenses = call["best"]
        lens = lens_of(key)
        if bitscore > best:
            call["best"] = (bitscore, {lens})
        elif bitscore == best:
            lenses.add(lens)

    skipped = Counter()
    for run in runs:
        dropped = drop.get(run, set())
        for db in DBS:
            path = f"{stage3f_dir}/runs/{run}/blastn_{db}/hits.tsv.gz"
            if not os.path.exists(path):
                skipped[f"missing blastn_{db}"] += 1
                continue
            with gzip.open(path, "rt") as handle:
                for line in handle:
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 12:
                        continue
                    contig = f[0]
                    if contig in dropped:
                        continue
                    try:
                        pident, aln, slen, bits = float(f[2]), int(f[3]), int(f[5]), float(f[11])
                    except ValueError:
                        continue
                    if not slen:
                        continue
                    cov = 100.0 * aln / slen
                    key = f"{db}|{ref_id(f[1])}"
                    if db == "vfdb":
                        strong = pident >= settings["vfdb_min_identity"] and cov >= settings["vfdb_min_coverage"]
                        if strong:
                            record(run, contig, key, bits, True)
                    elif pident >= BLASTN_MIN_IDENTITY and cov >= BLASTN_MIN_COVERAGE:
                        record(run, contig, key, bits, False)
        path = f"{stage3f_dir}/runs/{run}/phibase_genes/hits.tsv.gz"
        if not os.path.exists(path):
            skipped["missing phibase_genes"] += 1
            continue
        with gzip.open(path, "rt") as handle:
            for line in handle:
                f = line.rstrip("\n").split("\t")
                if len(f) < 12:
                    continue
                contig = f[0].rsplit("_", 1)[0]
                if contig in dropped:
                    continue
                try:
                    pident, aln, bits = float(f[2]), int(f[3]), float(f[11])
                except ValueError:
                    continue
                if pident < PHI_MIN_IDENTITY or aln < PHI_MIN_ALN:
                    continue
                record(run, contig, f"phibase|{f[1].split('#')[0].strip()}", bits, False)

    # --- apply the rule -----------------------------------------------------
    min_other = int(settings["min_other_databases"])
    phibase_families = {fam for fam, dbs in fam_dbs.items() if "phibase" in dbs}
    kept = {}  # (run, contig, family) -> {"branch", "lens", "dbs", "species", "plant"}
    for (run, contig, fam), call in calls.items():
        vfdb = call["vfdb"]
        agreement = len(call["other"]) >= min_other
        if not (vfdb or agreement):
            continue
        lenses = call["best"][1]
        lens = next(iter(lenses)) if len(lenses) == 1 else "shared"
        dbs = set(call["other"]) | ({"vfdb"} if vfdb else set())
        kept[(run, contig, fam)] = {
            "branch": "vfdb" if vfdb else "agreement",
            "lens": lens,
            "dbs": dbs,
            "species": call["species"],
            "plant": fam in phibase_families and (run, contig) in plant_contigs,
        }

    # --- aggregate ----------------------------------------------------------
    groups = {run: host_group(row) for run, row in samples.items()}
    fam_rows = defaultdict(lambda: {"contigs": set(), "bins": set(), "runs": set(), "branches": set(),
                                    "lenses": set(), "dbs": set(), "species": set(),
                                    "hg_contigs": defaultdict(set), "hg_bins": defaultdict(set),
                                    "hg_runs": defaultdict(set),
                                    "p_contigs": set(), "p_bins": set(), "p_runs": set(),
                                    "p_hg_contigs": defaultdict(set), "p_hg_bins": defaultdict(set),
                                    "p_hg_runs": defaultdict(set)})
    bin_fams = defaultdict(lambda: defaultdict(set))  # bin -> lens (or "all"/"plant") -> families
    for (run, contig, fam), call in kept.items():
        hg = groups.get(run, "")
        bid = bin_of.get((run, contig))
        row = fam_rows[fam]
        row["contigs"].add((run, contig))
        row["runs"].add(run)
        row["branches"].add(call["branch"])
        row["lenses"].add(call["lens"])
        row["dbs"] |= call["dbs"]
        row["species"] |= call["species"]
        row["hg_contigs"][hg].add((run, contig))
        row["hg_runs"][hg].add(run)
        if bid:
            row["bins"].add(bid)
            row["hg_bins"][hg].add(bid)
            bin_fams[bid]["all"].add(fam)
            bin_fams[bid][call["lens"]].add(fam)
        if call["plant"]:
            row["p_contigs"].add((run, contig))
            row["p_runs"].add(run)
            row["p_hg_contigs"][hg].add((run, contig))
            row["p_hg_runs"][hg].add(run)
            if bid:
                row["p_bins"].add(bid)
                row["p_hg_bins"][hg].add(bid)
                bin_fams[bid]["plant_lens"].add(fam)

    # --- virulence_families.tsv --------------------------------------------
    cols = ["family_id", "databases", "n_reference_sequences", "gene_names", "source_species",
            "call_branch", "supporting_databases", "lenses", "contigs", "bins", "samples", "animals"]
    for hg in HOST_GROUPS + ("blank",):
        cols += [f"{hg}_contigs", f"{hg}_bins", f"{hg}_samples"]
    cols += ["plant_lens_contigs", "plant_lens_bins", "plant_lens_samples"]
    for hg in HOST_GROUPS:
        cols += [f"plant_lens_{hg}_contigs", f"plant_lens_{hg}_bins", f"plant_lens_{hg}_samples"]
    with open(out_table, "w", newline="") as out:
        w = csv.DictWriter(out, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for fam in sorted(fam_rows, key=str.lower):
            r = fam_rows[fam]
            branch = "both" if len(r["branches"]) > 1 else next(iter(r["branches"]))
            row = {"family_id": fam, "databases": j(fam_dbs.get(fam, ())),
                   "n_reference_sequences": fam_n.get(fam, 0), "gene_names": j(fam_genes.get(fam, ())),
                   "source_species": j(r["species"]), "call_branch": branch,
                   "supporting_databases": j(r["dbs"]), "lenses": j(r["lenses"]),
                   "contigs": len(r["contigs"]), "bins": len(r["bins"]), "samples": len(r["runs"]),
                   "animals": len({x for x in r["runs"] if groups.get(x) != "blank"}),
                   "plant_lens_contigs": len(r["p_contigs"]), "plant_lens_bins": len(r["p_bins"]),
                   "plant_lens_samples": len(r["p_runs"])}
            for hg in HOST_GROUPS + ("blank",):
                row[f"{hg}_contigs"] = len(r["hg_contigs"].get(hg, ()))
                row[f"{hg}_bins"] = len(r["hg_bins"].get(hg, ()))
                row[f"{hg}_samples"] = len(r["hg_runs"].get(hg, ()))
            for hg in HOST_GROUPS:
                row[f"plant_lens_{hg}_contigs"] = len(r["p_hg_contigs"].get(hg, ()))
                row[f"plant_lens_{hg}_bins"] = len(r["p_hg_bins"].get(hg, ()))
                row[f"plant_lens_{hg}_samples"] = len(r["p_hg_runs"].get(hg, ()))
            w.writerow(row)

    # --- virulence_families_by_host_group.tsv -------------------------------
    hg_cols = ["host_group", "samples", "contigs_with_a_call", "bins_with_a_call", "families",
               "families_vfdb_branch", "families_agreement_branch", "families_both_branches"]
    hg_cols += [f"families_{l}_lens" for l in LENSES]
    hg_cols += ["plant_lens_families", "plant_lens_contigs", "plant_lens_bins", "plant_lens_samples",
                "family_list_plant_lens"]
    hg_rows = []
    for hg in list(HOST_GROUPS) + ["blank", "all animals"]:
        runs_in = {r for r, g in groups.items() if (g != "blank" if hg == "all animals" else g == hg)}
        sel = {k: v for k, v in kept.items() if k[0] in runs_in}
        by_fam = defaultdict(set)
        lens_fams = defaultdict(set)
        plant_fams, plant_contig_set, plant_bin_set, plant_runs = set(), set(), set(), set()
        contigs, bins_, fams = set(), set(), set()
        for (run, contig, fam), call in sel.items():
            fams.add(fam)
            contigs.add((run, contig))
            by_fam[fam].add(call["branch"])
            lens_fams[call["lens"]].add(fam)
            bid = bin_of.get((run, contig))
            if bid:
                bins_.add(bid)
            if call["plant"]:
                plant_fams.add(fam)
                plant_contig_set.add((run, contig))
                plant_runs.add(run)
                if bid:
                    plant_bin_set.add(bid)
        row = {"host_group": hg, "samples": len({x[0] for x in sel}),
               "contigs_with_a_call": len(contigs), "bins_with_a_call": len(bins_), "families": len(fams),
               "families_vfdb_branch": sum(1 for b in by_fam.values() if b == {"vfdb"}),
               "families_agreement_branch": sum(1 for b in by_fam.values() if b == {"agreement"}),
               "families_both_branches": sum(1 for b in by_fam.values() if len(b) > 1),
               "plant_lens_families": len(plant_fams), "plant_lens_contigs": len(plant_contig_set),
               "plant_lens_bins": len(plant_bin_set), "plant_lens_samples": len(plant_runs),
               "family_list_plant_lens": j(plant_fams)}
        for l in LENSES:
            row[f"families_{l}_lens"] = len(lens_fams.get(l, ()))
        hg_rows.append(row)
    with open(out_host_group, "w", newline="") as out:
        w = csv.DictWriter(out, hg_cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(hg_rows)

    # --- virulence_families_bin_flags.tsv -----------------------------------
    bf_cols = ["bin_id", "run_accession", "sample_id", "host_group", "bin", "quality", "gtdb_genus",
               "checkm2_completeness", "families",
               "human_lens_flag", "human_lens_families", "animal_lens_flag", "animal_lens_families",
               "plant_lens_flag", "plant_lens_families",
               "family_list_human_lens", "family_list_animal_lens", "family_list_plant_lens"]
    with open(out_bin_flags, "w", newline="") as out:
        w = csv.DictWriter(out, bf_cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for bid in sorted(bin_row):
            r = bin_row[bid]
            f = bin_fams.get(bid, {})
            human, animal, plant = f.get("human", set()), f.get("animal", set()), f.get("plant_lens", set())
            w.writerow({
                "bin_id": bid, "run_accession": r["run_accession"], "sample_id": r["sample_id"],
                "host_group": groups.get(r["run_accession"], r.get("host_group", "")), "bin": r["bin"],
                "quality": r["quality"], "gtdb_genus": r.get("gtdb_genus", ""),
                "checkm2_completeness": r.get("checkm2_completeness", ""),
                "families": len(f.get("all", ())),
                "human_lens_flag": int(bool(human)), "human_lens_families": len(human),
                "animal_lens_flag": int(bool(animal)), "animal_lens_families": len(animal),
                "plant_lens_flag": int(bool(plant)), "plant_lens_families": len(plant),
                "family_list_human_lens": j(human), "family_list_animal_lens": j(animal),
                "family_list_plant_lens": j(plant)})

    print(f"runs: {len(runs)}  bacterial analysis bins: {len(bin_row)}")
    print(f"candidate (contig, family) pairs: {len(calls)}  calls: {len(kept)}")
    print(f"families called: {len(fam_rows)} of {len(set(family_of.values()))} clustered families")
    branch_counts = Counter("both" if len(r["branches"]) > 1 else next(iter(r["branches"]))
                            for r in fam_rows.values())
    print("families by branch: " + "  ".join(f"{k}={v}" for k, v in sorted(branch_counts.items())))
    print("calls by lens: " + "  ".join(f"{k}={v}" for k, v in
                                        sorted(Counter(c["lens"] for c in kept.values()).items())))
    print(f"plant-lens calls: {sum(1 for c in kept.values() if c['plant'])}")
    if skipped:
        print("missing hit tables: " + "  ".join(f"{k}={v}" for k, v in sorted(skipped.items())))


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    cmd, args = argv[1], argv[2:]
    if cmd == "proteins":
        phibase_faa, phibase_meta, settings, out_faa, out_members = args
        build_proteins(phibase_faa, phibase_meta, json.loads(settings), out_faa, out_members)
    elif cmd == "table":
        (stage3f_dir, binning_dir, sample_sheet, runs_file, clusters, members, contig_labels, plant_hits,
         bin_function, phibase_meta, settings, out_table, out_host_group, out_bin_flags) = args
        build_table(stage3f_dir, binning_dir, sample_sheet, runs_file, clusters, members, contig_labels,
                    plant_hits, bin_function, phibase_meta, json.loads(settings), out_table, out_host_group,
                    out_bin_flags)
    else:
        sys.exit(f"unknown subcommand: {cmd}")


if __name__ == "__main__":
    main(sys.argv)
