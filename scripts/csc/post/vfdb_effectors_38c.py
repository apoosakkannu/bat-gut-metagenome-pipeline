"""Patch 38c (scripts/csc/post/rules/p38c_vfdb_effectors.smk; Anbu, 2026-12-17): group B3, toxins and effectors.
CHECK ONLY: patches 38 and 38b stay exactly as they are, nothing of the paper is rebuilt, and every output is a
new file.

Why: group B2 of patch 38b still holds the capsule and surface genes of commensal strains (Capsule, K1 capsule,
Ibes, AslA, LPS, Vi antigen, TraJ), so it cannot carry the claim "toxins and effectors". B3 is one more group,
fixed before the result was looked at:

    a hit is in B3 if its VFDB category is `Exotoxin`, or if its category is `Effector delivery system` and the
    `component` column of config/csc/post/vfdb_secretion_systems.tsv says effector - the secreted proteins, not
    the machine - or if its virulence factor is one of the twelve secreted toxins Anbu named among that
    category's single proteins (his addition of 17 December, after reading the first cut).

Nothing else, and no gene name anywhere: the rule is config/csc/post/vfdb_b3_rule.tsv, which holds category rows
read off two columns and named rows that decide one virulence factor each, every one with its reason. A named row
must use a name config/csc/post/vfdb_secretion_systems.tsv holds with that same component, or the run stops. The
six single proteins that stay out are the adhesins Intimin, YadA and LigA and the enzymes IgA1 protease, LasA and
LasB, and the check row `single_protein_hits_left_out_of_b3` counts exactly those.

usage:
  vfdb_effectors_38c.py lens   VFDB_FASTA GENE_CATEGORIES GENE_VF_NAMES SPECIES_LENS B3_RULE REVIEW SETTINGS OUT
  vfdb_effectors_38c.py tables LENS_CONTIGS GENE_CATEGORIES GENE_VF_NAMES GENE_LENS SURFACE_GENES \
                               SPECIES_NO_LENS B3_RULE S14T S4_BINS BIN_SPECIES_MAP LENS_BY_BIN S12BF S12BH \
                               TAXA_BY_ANIMAL SAMPLES SAMPLES_DIR SETTINGS OUT

lens    Two things that need the sequence file, in one pass over its headers.

        (1) The host lens of every gene name. The lens assignment is the pipeline's own, the one Tables S14k and
        S14l count: the VFDB, Victors and E. coli sets carry no host annotation per entry, so
        workflow/scripts/virulence_lens.py gives each of their references the lens of its SOURCE SPECIES, read out
        of the FASTA header (`source` of virulence_source_species.py) and looked up in the SET's species-to-lens
        table (`species_lens` of virulence_lens_common.py): stage3f_virulence_lens/virulence_species_lens.tsv of
        rule post_species_lens, the first manuscript's config/virulence_species_lens.tsv plus the rows of
        config/csc/post/virulence_species_lens_review.tsv, which is the table Tables S14k and S14l read (patch 38d;
        before it this step read the first manuscript's rows alone). Both functions are imported here, not copied, so a hit cannot
        get a different lens than the paper gives it. Their vocabulary is human / animal / shared / unknown, with
        `not_bacterial` for the references the lens tables leave out. The species-to-lens table was written from
        the species the first manuscript's HITS fell on, and virulence_lens.py looks a reference up only when it
        has a hit, so most of the database's references name a species it never had to judge: such a reference
        takes the lens `unknown`, the label the table itself uses for a species it cannot place, and the species
        are listed in full in Table S14af rather than stopping the run (Anbu, 17 December). The one place the two
        rules could differ is a hit whose gene has no lensed reference at all, which virulence_lens.py stops on;
        that is a check row of S14af, and 0 there means they cannot differ on any hit of this run.
        There is no plant and no generic lens for a VFDB hit, because plant and generic exist only on the
        PHI-base route, which annotates the host of each entry. Table S14ac writes Anbu's five labels all the
        same, the two that cannot occur with 0 hits and a note, so the vocabulary is visible rather than quietly
        missing, and it gives each lens over every counted hit beside its B3 figure.

        A hit of Table S14m is one GENE NAME on one contig, not one reference sequence, so a gene whose references
        carry more than one lens has to be resolved to one: the lens of the most reference sequences wins, a tie
        goes to the label that sorts first, and `lens_basis`, `lens_all` and `lens_ambiguous` say what happened.
        Two check rows count those genes and their B3 hits.

        (2) The genes of the seven virulence-factor names Anbu asked to review, with the description their own
        headers carry. The gene list comes from the database, never from the review file.
  vfdb_gene_lens.tsv      gene, category, vf_name, component, in_b3 with its reason, the lens, the three lens
                          ambiguity columns and `lens_from` with the references whose species has no lens
  vfdb_surface_genes.tsv  the genes of the review names with their reference count and header description
  vfdb_species_no_lens.tsv  every source species the set's species-to-lens table has no row for, in full, with
                          its reference sequences and its gene names; Table S14af joins the hits onto it

tables  The hits are Table S14m's, exactly as in patches 38 and 38b (one gene name of `contig_vfdb_column` on one
        contig). Nothing is derived again: the categories and groups are patch 38's mapping, the VF name,
        component and `exclude_from_b2` are patch 38b's, and the bins and species of the pathogen question are
        patch 29's bin_species_map and patch 30's own `groups` and `bins_by_taxid`, imported rather than copied.
  vfdb_b3_membership.tsv      S14z   the rule (its category rows and its named rows, each named row beside the
                                     description the VFDB header itself carries), and every virulence-factor name
                                     of the two B categories with whether it is in B3 and why
  vfdb_group_b3.tsv           S14aa  B3 beside A, the rest of B2 (`other virulence`), the removed secretion
                                     systems and `neither`, with the ten most frequent B3 genes and the checks
  vfdb_b3_vf_names.tsv        S14ab  one row per B3 virulence-factor name, as Table S14x: genes, hits, contigs,
                                     animals of the 270, bins, hits per Mb and the GTDB genera of the bins
  vfdb_b3_by_lens.tsv         S14ac  B3 split by the host lens of the reference gene, with the ten most frequent
                                     genes of each lens and the check that the lenses add up to B3
  vfdb_b3_pathogen_species.tsv S14ad B3 hits on the contigs of the counted human-pathogen and animal-pathogen
                                     species of Tables S12bf and S12bh: the species and bins carrying at least one
  vfdb_species_without_lens.tsv S14af the source species with no lens, in full: reference sequences, gene
                                     names, hits, B3 hits and the check that no hit of this run falls on a gene
                                     with no lensed reference, which is where Tables S14k and S14l would stop
  vfdb_surface_gene_review.tsv S14ae the genes of the seven capsule and surface names with their hits, animals,
                                     bin genera and whether the reference has a housekeeping function - REVIEW
                                     ONLY, it changes no group

Standard library only; reads only, writes into OUT.
"""
import csv
import importlib.util
import json
import os
import sys
from collections import Counter, defaultdict

csv.field_size_limit(10 ** 9)
HERE = os.path.dirname(os.path.abspath(__file__))
# The first manuscript's lens helpers, so a VFDB hit gets the lens Tables S14k and S14l give it.
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "workflow", "scripts"))


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P38B = load("vfdb_secretion_38b")
P38 = P38B.P38
P14 = P38.P14
P12 = P38.P12
P30 = load("bin_groups_30")
read, write, fmt = P12.read, P12.write, P12.fmt
HEADER_RE = P38B.HEADER_RE
UNASSIGNED = P38B.UNASSIGNED
ANY = "*"
# Anbu's vocabulary of 17 December. The first four can occur on a VFDB hit; `plant` and `generic` exist only on
# the PHI-base route, and are written with 0 hits and a note so the table answers the question it was asked.
LENS_ORDER = ["human", "animal", "shared", "unknown", "not_bacterial", "plant", "generic"]
LENS_IMPOSSIBLE = {
    "plant": "no VFDB reference can carry this lens: plant is a PHI-base host label, and a VFDB hit takes the "
             "lens of its reference's source species (human / animal / shared / unknown)",
    "generic": "no VFDB reference can carry this lens: generic is the PHI-base label for an entry that records "
               "no host, and a VFDB hit takes the lens of its reference's source species",
}
DEFAULTS = {**P38B.DEFAULTS, "b3_rule_tsv": "", "review_tsv": "", "top_b3_genes": 10, "max_genera": 12,
            "review_vf_names": ["Capsule", "K1 capsule", "Ibes", "AslA", "LPS", "Vi antigen", "TraJ"],
            "combined_calls": ["established", "emerging"], "pathogen_calls": ["established", "emerging"],
            "pathogen_host_groups": ["human", "animal"], "expected": {}}


# A reference whose source species the lens table does not hold. The label is the paper's own `unknown` (the
# vocabulary has no sixth value), and `lens_from` keeps the two origins of `unknown` apart so the split can be
# read: a species the table judged unknown, or a species the table never judged at all.
NO_LENS_LABEL = "unknown"
NO_SPECIES = "(no species in the header)"
NO_LENS_NOTE = ("the set's species-to-lens table has no row for this species, so its references take the lens "
                "`unknown`; the table holds the species the hits of the first manuscript and of this set fell on, "
                "and Tables S14k and S14l never look a reference up unless it has a hit")
LENS_FROM = {"species_lens_table": "every reference of this gene names a species the lens table holds",
             "no_species_lens": "no reference of this gene names a species the lens table holds, so the gene is "
                                "`unknown` by default and not by judgement",
             "both": "some references name a species the lens table holds and some do not; the majority rule "
                     "decides the gene over both kinds"}


def lens_from(references, without):
    if not references or not without:
        return "species_lens_table"
    return "no_species_lens" if without == references else "both"


def die(msg):
    sys.exit(f"vfdb_effectors_38c: {msg}")


# ---- the rule --------------------------------------------------------------------------------------------------
def b3_rule(path, secretion_tsv=""):
    """({(category, component): row}, {(category, component, vf_name): row}).

    A row with an empty `vf_name` is the rule read off the two columns, and `component` may be `*`, which covers
    every component of the category. A row WITH a name decides that one virulence factor and overrides the
    category row for it (Anbu's named secreted toxins among the single proteins, 17 December). When
    `secretion_tsv` is given, every named row is checked against it: the name must exist there with that same
    component, so a misspelling or a name of another component stops the run instead of quietly deciding nothing.
    """
    rows = read(path)
    need = ["category", "component", "vf_name", "in_b3", "decided_by", "reason"]
    missing = [c for c in need if rows and c not in rows[0]]
    if missing:
        die(f"{path} has no column {missing}")
    by_cat, by_name = {}, {}
    for r in rows:
        name = (r["vf_name"] or "").strip()
        where = f"({r['category']}, {r['component']}" + (f", {name})" if name else ")")
        if r["in_b3"] not in ("yes", "no"):
            die(f"{path}: in_b3 of {where} is `{r['in_b3']}`, not yes or no")
        if not (r["reason"] or "").strip():
            die(f"{path}: {where} carries no reason")
        target = by_name if name else by_cat
        key = (r["category"], r["component"], name) if name else (r["category"], r["component"])
        if key in target:
            die(f"{path} lists {where} twice")
        target[key] = r
    if not by_cat:
        die(f"{path} holds no category rule row")
    if by_name and secretion_tsv:
        cfg = {x["vf_name"]: x for x in read(secretion_tsv)}
        for (cat, comp, name), r in sorted(by_name.items()):
            if name not in cfg:
                die(f"{path} decides the virulence factor `{name}`, but {secretion_tsv} does not list it; "
                    f"a named row must use a name the database's own file holds")
            if cfg[name]["component"] != comp:
                die(f"{path} decides `{name}` under component `{comp}`, but {secretion_tsv} files it as "
                    f"`{cfg[name]['component']}`")
    return by_cat, by_name


def decide(rule, category, component, vf_name, path):
    """The rule row for one gene: its own name first, then (category, component), then the category's `*` row."""
    by_cat, by_name = rule
    row = (by_name.get((category, component, vf_name))
           or by_cat.get((category, component))
           or by_cat.get((category, ANY)))
    if row is None:
        die(f"{path} has no row for category `{category}` with component `{component}` and none with `{ANY}`; "
            f"add it, so nothing is grouped silently")
    return row


# ---- lens ----------------------------------------------------------------------------------------------------
def lens(fasta, gene_categories, gene_vf_names, species_lens_tsv, rule_tsv, review_tsv, settings_json, out):
    from virulence_lens_common import species_lens                     # noqa: E402  (the paper's own lens table)
    from virulence_source_species import source                        # noqa: E402  (the paper's own header parse)
    st = {**DEFAULTS, **json.loads(settings_json)}
    rule = b3_rule(rule_tsv, st.get("secretion_tsv", ""))
    lens_of_species = species_lens(species_lens_tsv)
    cat_of = {r["gene"]: r for r in read(gene_categories)}
    vf_of = {r["gene"]: r for r in read(gene_vf_names)}
    if not cat_of or not vf_of:
        die("patch 38's gene mapping or patch 38b's VF-name mapping is empty; run their steps first")
    review_names = set(st["review_vf_names"])
    # the names the rule decides one by one (Anbu's secreted toxins): their own header description is collected
    # too, so Table S14z can show the database's annotation beside each named decision.
    named_rule = {k[2] for k in rule[1]}
    wanted = review_names | named_rule

    per_gene_lens = defaultdict(Counter)        # gene -> lens label -> reference sequences
    per_gene_nolens = Counter()                 # gene -> references whose species the lens table does not hold
    surface = defaultdict(lambda: {"references": 0, "descriptions": Counter()})
    refs, unknown_species = 0, Counter()
    unknown_species_genes = defaultdict(set)
    with open(fasta, newline="") as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            refs += 1
            title = line[1:].rstrip("\n")
            gene = P38.gene_name(title)
            _genus, species, _basis = source("vfdb", title)
            label = lens_of_species.get((species or "").lower())
            if label is None:
                # The species-to-lens table was written from the species the first manuscript's hits actually
                # fell on, so most of the database's 4,592 references name a species it never had to judge. The
                # paper's own rule for a species it cannot judge is the label `unknown` (the table itself writes
                # `unknown` for Enterobacter chengduensis), and that is what such a reference gets here, counted
                # and listed by species in its own table rather than stopping the run (Anbu, 17 December).
                name = species or NO_SPECIES
                label = NO_LENS_LABEL
                unknown_species[name] += 1
                unknown_species_genes[name].add(gene)
                per_gene_nolens[gene] += 1
            per_gene_lens[gene][label] += 1
            m = HEADER_RE.search(title)
            vf = m.group(1).strip() if m else ""
            if vf in wanted:
                s = surface[(vf, gene)]
                s["references"] += 1
                s["descriptions"][header_description(title)] += 1
    if not refs:
        die(f"{fasta} holds no sequence")

    os.makedirs(out, exist_ok=True)
    # Every source species the lens table does not hold, the FULL list with its reference sequences and gene
    # names; the tables step joins the hits onto it and numbers the result (Table S14af).
    ncols = ["row_type", "species", "references", "share_of_references_pct", "genes", "lens_given", "gene_names",
             "note"]
    nrows = [{"row_type": "species", "species": sp, "references": n,
              "share_of_references_pct": fmt(100.0 * n / refs, "{:.2f}"),
              "genes": len(unknown_species_genes[sp]), "lens_given": NO_LENS_LABEL,
              "gene_names": ";".join(sorted(unknown_species_genes[sp])),
              "note": NO_LENS_NOTE}
             for sp, n in sorted(unknown_species.items(), key=lambda kv: (-kv[1], kv[0]))]
    nrows.append({"row_type": "total", "species": f"{len(unknown_species)} species with no row in "
                                                  f"{species_lens_tsv}",
                  "references": sum(unknown_species.values()),
                  "share_of_references_pct": fmt(100.0 * sum(unknown_species.values()) / refs, "{:.2f}"),
                  "genes": len({g for gs in unknown_species_genes.values() for g in gs}),
                  "lens_given": NO_LENS_LABEL, "gene_names": "NA",
                  "note": f"of the {refs} reference sequences of the database; one gene name can appear under "
                          f"several species, so the species rows do not add up to this gene count"})
    write(f"{out}/vfdb_species_no_lens.tsv", ncols, nrows)

    rows = []
    for gene in sorted(cat_of):
        info, vinfo = cat_of[gene], vf_of.get(gene, {})
        component = vinfo.get("component", "not_in_the_split_category")
        vf = vinfo.get("vf_name", "not_mapped")
        r = decide(rule, info["category"], component, vf, rule_tsv)
        counts = per_gene_lens.get(gene, Counter())
        if counts:
            best = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
            label = best[0][0]
            tied = [v for v, n in counts.items() if n == best[0][1]]
            basis = "single" if len(counts) == 1 else ("first_label" if len(tied) > 1 else "majority")
            allv = ";".join(f"{v}={n}" for v, n in best)
        else:
            label, basis, allv = "no_lens", "no_reference_sequence", "NA"
        rows.append({"gene": gene, "category": info["category"], "group": info["group"],
                     "vf_name": vinfo.get("vf_name", "not_mapped"), "component": component,
                     "exclude_from_b2": vinfo.get("exclude_from_b2", "no"), "in_b3": r["in_b3"],
                     "b3_rule_component": r["component"], "b3_rule_vf_name": r["vf_name"],
                     "b3_rule_is_named": "yes" if (r["vf_name"] or "").strip() else "no",
                     "b3_decided_by": r["decided_by"],
                     "b3_reason": r["reason"], "lens": label, "lens_basis": basis, "lens_all": allv,
                     "lens_labels": len(counts), "lens_ambiguous": "yes" if len(counts) > 1 else "no",
                     "references": sum(counts.values()),
                     "references_without_a_species_lens": per_gene_nolens.get(gene, 0),
                     "lens_from": lens_from(sum(counts.values()), per_gene_nolens.get(gene, 0))})
    cols = ["gene", "category", "group", "vf_name", "component", "exclude_from_b2", "in_b3", "b3_rule_component",
            "b3_rule_vf_name", "b3_rule_is_named", "b3_decided_by", "b3_reason", "lens", "lens_basis", "lens_all", "lens_labels", "lens_ambiguous",
            "references", "references_without_a_species_lens", "lens_from"]
    write(f"{out}/vfdb_gene_lens.tsv", cols, rows)

    rev = review_rows(review_tsv, st) if review_tsv and review_tsv != "-" else {}
    scols = ["vf_name", "gene", "references", "header_description", "descriptions", "listed_for",
             "in_review_file"]
    srows = [{"vf_name": vf, "gene": g, "references": s["references"],
              "header_description": s["descriptions"].most_common(1)[0][0],
              "descriptions": len(s["descriptions"]),
              "listed_for": ";".join([x for x in (("review" if vf in review_names else ""),
                                                  ("named_b3_rule" if vf in named_rule else "")) if x]),
              "in_review_file": "yes" if (vf, g) in rev else "no"}
             for (vf, g), s in sorted(surface.items(), key=lambda kv: (kv[0][0], -kv[1]["references"], kv[0][1]))]
    write(f"{out}/vfdb_surface_genes.tsv", scols, srows)

    inb3 = [r for r in rows if r["in_b3"] == "yes"]
    print(f"lens: {refs} reference sequences, {len(rows)} gene names of patch 38's mapping; "
          f"{len(inb3)} of them in B3")
    by_cat = Counter(r["category"] for r in inb3)
    for c, n in by_cat.most_common():
        print(f"  B3 from `{c}`: {n} gene names")
    for label, n in Counter(r["lens"] for r in inb3).most_common():
        print(f"  B3 gene names with lens {label}: {n}")
    amb = [r for r in rows if r["lens_ambiguous"] == "yes"]
    print(f"  {len(amb)} gene names carry more than one lens over their reference sequences, "
          f"{sum(1 for r in amb if r['in_b3'] == 'yes')} of them in B3")
    nolens_refs = sum(unknown_species.values())
    print(f"  {nolens_refs} of {refs} reference sequences ({100.0 * nolens_refs / refs:.1f}%) name a source "
          f"species {species_lens_tsv} has no row for; all of them take the lens `{NO_LENS_LABEL}`, over "
          f"{len(unknown_species)} species, listed in full in vfdb_species_no_lens.tsv")
    print(f"  {sum(1 for r in rows if r['lens_from'] == 'no_species_lens')} gene names have no lensed reference "
          f"at all and {sum(1 for r in rows if r['lens_from'] == 'both')} have references of both kinds")
    print(f"  the rule decides {len(named_rule)} virulence factors by name; their descriptions are collected too")
    print(f"  the seven review names hold "
          f"{sum(1 for r in srows if 'review' in r['listed_for'])} gene names, "
          f"{sum(1 for r in srows if 'review' in r['listed_for'] and r['in_review_file'] == 'no')} "
          f"of them with no row in the review file")
    for name in ("vfdb_gene_lens.tsv", "vfdb_surface_genes.tsv", "vfdb_species_no_lens.tsv"):
        print(f"-> {out}/{name}")


def header_description(title):
    """The free text the abricate VFDB header carries before the `[<VF name> ...]` block, best effort.

    The description is reported, never used to decide anything, so a header this does not split cleanly is
    returned whole rather than dropped.
    """
    m = HEADER_RE.search(title)
    head = title[:m.start()] if m else title
    tail = head.split("~~~")[-1].strip().lstrip("[").strip()
    # `<reference id> (<gene>) <product>` is the usual shape; drop the leading id and the gene in brackets.
    cut = tail.find(")")
    text = tail[cut + 1:].strip() if cut >= 0 else tail
    return " ".join((text or tail or "no description in the header").split())


def review_rows(path, st):
    rows = read(path)
    need = ["vf_name", "gene", "housekeeping", "function_class", "function", "decided_by", "reason"]
    missing = [c for c in need if rows and c not in rows[0]]
    if missing:
        die(f"{path} has no column {missing}")
    names = set(st["review_vf_names"])
    out = {}
    for r in rows:
        if r["vf_name"] not in names:
            die(f"{path}: `{r['vf_name']}` is not one of the review names {sorted(names)}")
        if r["housekeeping"] not in ("yes", "no", "partly"):
            die(f"{path}: housekeeping of {r['vf_name']}/{r['gene']} is `{r['housekeeping']}`, "
                f"not yes, no or partly")
        key = (r["vf_name"], r["gene"])
        if key in out:
            die(f"{path} lists {key[0]}/{key[1]} twice")
        out[key] = r
    return out


# ---- tables ----------------------------------------------------------------------------------------------------
def tables(contigs_path, gene_categories, gene_vf_names, gene_lens_path, surface_genes_path, species_no_lens_path,
           rule_tsv, s14t_path,
           s4_bins, bin_map, lens_by_bin, s12bf, s12bh, taxa_by_animal, samples_path, sdir, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    col = st["contig_vfdb_column"]
    b, split = st["group_b"], st["split_category"]
    rule = b3_rule(rule_tsv, st.get("secretion_tsv", ""))
    meta, _sets, sheet = P14.animals_of(taxa_by_animal, samples_path, sdir)
    animals = sorted(meta)
    cat_of = {r["gene"]: r for r in read(gene_categories)}
    vf_of = {r["gene"]: r for r in read(gene_vf_names)}
    lens_of = {r["gene"]: r for r in read(gene_lens_path)}
    if not cat_of or not vf_of or not lens_of:
        die("patch 38's mapping, patch 38b's VF names or this patch's lens step is empty")
    bin_row, genus_of = {}, {}
    for r in read(s4_bins):
        key = (r["run_accession"], r["bin"])
        genus_of[key] = r.get("gtdb_genus") or "no GTDB genus"
        bin_row[key] = r.get("bin_id") or f"{r['run_accession']}__{r['bin']}"

    # the counted pathogen species and their bins, patch 30's own two functions
    gr = P30.groups(s12bf, s12bh, st)
    # `-` for the S4 path: patch 30 reads it only for the bin size, which this patch does not use, and asking for
    # a size column here would tie the step to a column it never looks at.
    _kept, by_taxid, _unmapped, _size = P30.bins_by_taxid(bin_map, lens_by_bin, "-", st)
    host_groups = list(st["pathogen_host_groups"])
    bin_species = {}                      # bin_id -> [(group, taxid)]
    for (g, t) in gr:
        if g not in host_groups:
            continue
        for bid in by_taxid.get(t, []):
            bin_species.setdefault(bid, []).append((g, t))

    contigs = read(contigs_path)
    missing = [c for c in ("run_accession", "contig", "bin", col) if contigs and c not in contigs[0]]
    if missing:
        die(f"{contigs_path} has no column {missing}")

    gene_hits = Counter()
    gene_contigs, gene_animals, gene_bins = defaultdict(set), defaultdict(set), defaultdict(set)
    gene_genera = defaultdict(Counter)
    grp_hits, grp_per_animal = Counter(), defaultdict(Counter)
    grp_animals, grp_genes, grp_contigs = defaultdict(set), defaultdict(set), defaultdict(set)
    b3_gene_hits, b3_from, b3_lost = Counter(), Counter(), Counter()
    vf_hits, vf_per_animal = Counter(), defaultdict(Counter)
    vf_contigs, vf_animals, vf_bins, vf_genes = (defaultdict(set) for _ in range(4))
    vf_genera = defaultdict(Counter)
    lens_hits, lens_per_animal = Counter(), defaultdict(Counter)
    lens_animals, lens_genes, lens_contigs = defaultdict(set), defaultdict(set), defaultdict(set)
    lens_gene_hits = defaultdict(Counter)
    # the same lens over EVERY counted hit, not only the B3 ones, so the share of the 19,779 can be read beside
    # the share of B3 (Anbu, 17 December)
    all_lens_hits, all_lens_genes = Counter(), defaultdict(set)
    from_hits, b3_from_hits = Counter(), Counter()      # `lens_from` of the gene -> hits
    sp_hits, sp_bins, sp_genes = Counter(), defaultdict(set), defaultdict(set)
    sp_animals = defaultdict(set)
    # a bin can belong to a human-pathogen species AND an animal-pathogen species, so sp_hits double counts
    # across host groups; this counts each B3 hit on such a bin once.
    sp_hits_once = 0
    counted, outside = 0, 0
    for c in contigs:
        sr = sheet.get(c["run_accession"])
        if sr is None or sr["sample"] not in meta:
            outside += len(P14.split_hits(c[col]))
            continue
        sample = sr["sample"]
        key = (c["run_accession"], c["contig"])
        bin_key = (c["run_accession"], c["bin"]) if c["bin"] else None
        bid = bin_row.get(bin_key) if bin_key else None
        for name in P14.split_hits(c[col]):
            info = cat_of.get(name)
            vinfo = vf_of.get(name, {})
            linfo = lens_of.get(name, {})
            group = info["group"] if info else UNASSIGNED
            cat = info["category"] if info else UNASSIGNED
            vf = vinfo.get("vf_name", "not_mapped")
            component = vinfo.get("component", "not_in_the_split_category")
            counted += 1
            all_lens_hits[linfo.get("lens", "no_lens")] += 1
            all_lens_genes[linfo.get("lens", "no_lens")].add(name)
            from_hits[linfo.get("lens_from", "no_lens")] += 1
            gene_hits[name] += 1
            gene_contigs[name].add(key)
            gene_animals[name].add(sample)
            # B3 is decided on the hit's own category, component and virulence-factor name, by the rule file
            # and nothing else: the name's own row first, then the category and component rows.
            in_b3 = info is not None and decide(rule, cat, component, vf, rule_tsv)["in_b3"] == "yes"
            removed = group == b and vinfo.get("exclude_from_b2") == "yes"
            if in_b3:
                g3 = "B3"
                b3_from[cat if cat != split else f"{split} ({component})"] += 1
            elif group == b and removed:
                g3 = "removed_secretion_system"
            elif group == b:
                g3 = "other_virulence"
            else:
                g3 = group
            # the single proteins the rule leaves OUT of B3: the six adhesins and enzymes, once Anbu's twelve
            # named secreted toxins have been taken in. A named row makes this hit a B3 hit, so it is not lost.
            if group == b and component == "single_protein" and cat == split and not in_b3:
                b3_lost[name] += 1
            grp_hits[g3] += 1
            grp_per_animal[g3][sample] += 1
            grp_animals[g3].add(sample)
            grp_genes[g3].add(name)
            grp_contigs[g3].add(key)
            if in_b3:
                b3_gene_hits[name] += 1
                vk = (cat, vf)
                vf_hits[vk] += 1
                vf_contigs[vk].add(key)
                vf_animals[vk].add(sample)
                vf_genes[vk].add(name)
                vf_per_animal[vk][sample] += 1
                lb = linfo.get("lens", "no_lens")
                lens_hits[lb] += 1
                lens_per_animal[lb][sample] += 1
                lens_animals[lb].add(sample)
                lens_genes[lb].add(name)
                lens_contigs[lb].add(key)
                lens_gene_hits[lb][name] += 1
                b3_from_hits[linfo.get("lens_from", "no_lens")] += 1
                if bid and bin_species.get(bid):
                    sp_hits_once += 1
                for (g, t) in bin_species.get(bid, []) if bid else []:
                    sp_hits[(g, t)] += 1
                    sp_bins[(g, t)].add(bid)
                    sp_genes[(g, t)].add(name)
                    sp_animals[(g, t)].add(sample)
            if bin_key:
                gene_bins[name].add(bin_key)
                gene_genera[name][genus_of.get(bin_key, "bin not in Table S4")] += 1
                if in_b3:
                    vf_bins[(cat, vf)].add(bin_key)
                    vf_genera[(cat, vf)][genus_of.get(bin_key, "bin not in Table S4")] += 1

    os.makedirs(out, exist_ok=True)
    exp = st.get("expected") or {}
    top_n = int(st["top_b3_genes"])
    maxg = int(st["max_genera"])

    # ---- S14z: the rule, and every VF name of the two B categories with its decision ----------------------------
    zcols = ["row_type", "category", "component", "in_b3", "decided_by", "reason", "vf_name", "vf_family",
             "genes", "genes_with_a_hit", "hits", "animals", "header_description", "note"]
    desc_of_vf = {}
    for r in read(surface_genes_path):
        if "named_b3_rule" in (r.get("listed_for") or ""):
            desc_of_vf.setdefault(r["vf_name"], Counter())[r["header_description"]] += int(r["references"] or 0)
    zrows = []
    for r in read(rule_tsv):
        named = (r["vf_name"] or "").strip()
        zrows.append({"row_type": "named_rule" if named else "rule", "category": r["category"],
                      "component": r["component"], "vf_name": named, "in_b3": r["in_b3"],
                      "decided_by": r["decided_by"], "reason": r["reason"],
                      "header_description": (desc_of_vf[named].most_common(1)[0][0]
                                             if named and named in desc_of_vf else "NA"),
                      "note": ("the database's own description is beside the decision, so a named row can be "
                               "checked against the VFDB annotation" if named else
                               "the rule as it stands in the configuration file; nothing else decides B3")})
    by_vf = defaultdict(lambda: {"genes": set(), "hit_genes": set(), "hits": 0, "animals": set()})
    for gene, g in lens_of.items():
        if g["group"] != b:
            continue
        k = (g["category"], g["vf_name"], g["component"], vf_of.get(gene, {}).get("vf_family", "NA"),
             g["in_b3"], g["b3_reason"])
        by_vf[k]["genes"].add(gene)
        if gene_hits.get(gene):
            by_vf[k]["hit_genes"].add(gene)
            by_vf[k]["hits"] += gene_hits[gene]
            by_vf[k]["animals"] |= gene_animals[gene]
    for (cat, vf, comp, fam, in_b3, why), v in sorted(by_vf.items(), key=lambda kv: (kv[0][4] != "yes",
                                                                                     kv[0][0], -kv[1]["hits"],
                                                                                     kv[0][1])):
        zrows.append({"row_type": "vf_name", "category": cat, "vf_name": vf, "vf_family": fam, "component": comp,
                      "in_b3": in_b3, "reason": why, "genes": len(v["genes"]),
                      "genes_with_a_hit": len(v["hit_genes"]), "hits": v["hits"], "animals": len(v["animals"]),
                      "decided_by": "rule",
                      "note": "every virulence-factor name of the two group B categories, in B3 first"})
    fill(zrows, zcols)
    write(f"{out}/vfdb_b3_membership.tsv", zcols, zrows)

    # ---- S14aa: the groups, in the form of Table S14y -----------------------------------------------------------
    order = ["A", "B3", "other_virulence", "removed_secretion_system", "neither", UNASSIGNED]
    LABEL = {"A": "colonisation (patch 38, unchanged)", "B3": "toxins and effectors",
             "other_virulence": "the rest of group B2 (patch 38b) once B3 is taken out",
             "removed_secretion_system": "group B hits on an excluded secretion system (patch 38b), "
                                         "minus any that are in B3",
             "neither": "neither (patch 38, unchanged)", UNASSIGNED: "gene name with no VFDB category"}
    acols = ["row_type", "group", "label", "genes", "hits", "share_of_hits_pct", "contigs", "animals_with_a_hit",
             "animals", "per_mb_median", "per_mb_q1", "per_mb_q3", "per_mb_min", "per_mb_max", "per_mb_mean",
             "rank", "gene", "vf_name", "category", "lens", "bins", "item", "value", "expected", "agrees", "note"]
    arows = []
    for g in order + [x for x in grp_hits if x not in order]:
        if g not in grp_hits:
            continue
        arows.append({"row_type": "group", "group": g, "label": LABEL.get(g, g), "genes": len(grp_genes[g]),
                      "hits": grp_hits[g],
                      "share_of_hits_pct": fmt(100.0 * grp_hits[g] / counted, "{:.2f}") if counted else "NA",
                      "contigs": len(grp_contigs[g]), "animals_with_a_hit": len(grp_animals[g]),
                      "animals": len(animals), **P38.per_mb_stats(grp_per_animal[g], meta, animals)})
    for i, (gene, n) in enumerate(sorted(b3_gene_hits.items(), key=lambda kv: (-kv[1], kv[0]))[:top_n], start=1):
        g = lens_of.get(gene, {})
        arows.append({"row_type": "top_b3_gene", "group": "B3", "rank": i, "gene": gene,
                      "vf_name": g.get("vf_name", "not_mapped"), "category": g.get("category", UNASSIGNED),
                      "lens": g.get("lens", "no_lens"), "hits": n, "contigs": len(gene_contigs[gene]),
                      "animals_with_a_hit": len(gene_animals[gene]), "animals": len(animals),
                      "bins": len(gene_bins[gene]),
                      "share_of_hits_pct": fmt(100.0 * n / grp_hits["B3"], "{:.2f}") if grp_hits["B3"] else "NA",
                      "note": "share of the group B3 hits"})
    for src, n in b3_from.most_common():
        arows.append({"row_type": "b3_source", "group": "B3", "label": src, "hits": n,
                      "share_of_hits_pct": fmt(100.0 * n / grp_hits["B3"], "{:.2f}") if grp_hits["B3"] else "NA",
                      "note": "which half of the rule the B3 hits come from"})

    s14t = read(s14t_path)
    s14t_total = next((r["hits"] for r in s14t if r.get("row_type") == "total"), "NA")
    add_up = sum(grp_hits.values())
    b3_in_b2 = grp_hits["B3"] - sum(n for gene, n in b3_gene_hits.items()
                                    if vf_of.get(gene, {}).get("exclude_from_b2") == "yes")
    b3_in_removed = grp_hits["B3"] - b3_in_b2
    b2_total = b3_in_b2 + grp_hits["other_virulence"]
    removed_total = b3_in_removed + grp_hits["removed_secretion_system"]
    checks = [
        ("hits_total", add_up, s14t_total, f"A + B3 + other virulence + removed + neither + unassigned, "
                                           f"against the total row of {s14t_path}"),
        ("hits_total_vs_expected", add_up, exp.get("hits", "NA"), "Anbu's 19,779 of 17 December"),
        ("group_a_vs_expected", grp_hits["A"], exp.get("a", "NA"), "Anbu's check of patch 38b: A 11,922"),
        ("neither_vs_expected", grp_hits["neither"], exp.get("neither", "NA"),
         "Anbu's check of patch 38b: neither 56"),
        ("b2_rebuilt", b2_total, exp.get("b2", "NA"),
         "B2 of patch 38b rebuilt here as the B3 hits inside B2 plus `other virulence`; Anbu's 3,828"),
        ("removed_rebuilt", removed_total, exp.get("removed", "NA"),
         "the removed secretion-system hits of patch 38b rebuilt as the B3 hits inside them plus the rest; "
         "Anbu's 3,973"),
        ("b3_is_a_subset_of_b2", "yes" if b3_in_removed == 0 else "no", "NA",
         "no means B3 straddles B2 and the removed hits: the type VI secreted effectors left B2 with their "
         "family in patch 38b, and the B3 rule takes them back"),
        ("b3_hits_inside_b2", b3_in_b2, "NA", "B3 hits whose virulence factor stayed in B2"),
        ("b3_hits_inside_the_removed_secretion_systems", b3_in_removed, "NA",
         "B3 hits whose virulence factor was removed from B2 with its family"),
        ("animals_with_a_b3_hit", len(grp_animals["B3"]), "NA",
         f"of {len(animals)} animals, the answer the Results need"),
        ("b3_genes", len(grp_genes["B3"]), "NA", "distinct gene names with a B3 hit"),
        ("single_protein_hits_left_out_of_b3", sum(b3_lost.values()), "NA",
         "hits of the Effector delivery system category whose component is `single_protein` and whose virulence "
         "factor the rule does NOT name: the adhesins and enzymes Anbu left out on 17 December (Intimin, YadA, "
         "LigA, IgA1 protease, LasA, LasB). The secreted toxins among the single proteins are in B3 through "
         "their own rows of config/csc/post/vfdb_b3_rule.tsv"),
        ("single_protein_genes_left_out_of_b3", len(b3_lost), "NA",
         "the gene names behind the row above; Table S14z names them"),
        ("b3_hits_from_named_single_proteins", b3_from.get(f"{split} (single_protein)", 0), "NA",
         "B3 hits taken in by a named row of the rule file: Anbu's twelve secreted toxins among the single "
         "proteins. Without those rows these hits would sit in `other virulence`"),
        ("named_rule_rows_with_no_hit",
         sum(1 for r in zrows if r["row_type"] == "named_rule"
             and not any(x["row_type"] == "vf_name" and x["vf_name"] == r["vf_name"] and x["hits"]
                         for x in zrows)), "NA",
         "virulence factors the rule names that no hit of this run falls on; the decision still stands, it just "
         "changes nothing here"),
        ("b3_genes_with_more_than_one_lens", sum(1 for g in grp_genes["B3"]
                                                 if lens_of.get(g, {}).get("lens_ambiguous") == "yes"), "NA",
         "B3 gene names whose reference sequences do not all carry the same lens; the lens of the most "
         "references wins (Table S14ac)"),
        ("hits_outside_the_animals", outside, 0, "hits on runs that are not animals"),
    ]
    for item, value, expected, why in checks:
        agrees = "NA" if str(expected) in ("", "NA") else ("yes" if str(value) == str(expected) else "no")
        arows.append({"row_type": "check", "item": item, "value": value, "expected": expected, "agrees": agrees,
                      "note": why})
    fill(arows, acols)
    write(f"{out}/vfdb_group_b3.tsv", acols, arows)

    # ---- S14ab: per B3 virulence-factor name, in the form of Table S14x -----------------------------------------
    bcols = ["category", "vf_name", "vf_family", "component", "exclude_from_b2", "genes", "hits",
             "share_of_b3_hits_pct", "contigs", "animals", "animals_pct", "bins", "per_mb_median", "per_mb_q1",
             "per_mb_q3", "per_mb_min", "per_mb_max", "per_mb_mean", "bin_genera", "in_b2_or_removed"]
    brows = []
    for (cat, vf), n in sorted(vf_hits.items(), key=lambda kv: (kv[0][0], -kv[1], kv[0][1])):
        genes_here = vf_genes[(cat, vf)]
        ex = next((vf_of[g].get("exclude_from_b2", "no") for g in genes_here if g in vf_of), "no")
        fam = next((vf_of[g].get("vf_family", "NA") for g in genes_here if g in vf_of), "NA")
        comp = next((vf_of[g].get("component", "NA") for g in genes_here if g in vf_of), "NA")
        nan = len(vf_animals[(cat, vf)])
        brows.append({"category": cat, "vf_name": vf, "vf_family": fam, "component": comp, "exclude_from_b2": ex,
                      "genes": len(genes_here), "hits": n,
                      "share_of_b3_hits_pct": fmt(100.0 * n / grp_hits["B3"], "{:.2f}") if grp_hits["B3"] else "NA",
                      "contigs": len(vf_contigs[(cat, vf)]), "animals": nan,
                      "animals_pct": fmt(100.0 * nan / len(animals), "{:.1f}"), "bins": len(vf_bins[(cat, vf)]),
                      "bin_genera": ";".join(f"{g}={k}" for g, k in
                                             vf_genera[(cat, vf)].most_common(maxg)) or "no bin",
                      "in_b2_or_removed": "removed_secretion_system" if ex == "yes" else "B2",
                      **P38.per_mb_stats(vf_per_animal[(cat, vf)], meta, animals)})
    write(f"{out}/vfdb_b3_vf_names.tsv", bcols, brows)

    # ---- S14ac: B3 by the host lens of the reference gene -------------------------------------------------------
    ccols = ["row_type", "lens", "genes", "hits", "share_of_b3_hits_pct", "share_of_all_hits_pct", "contigs",
             "animals_with_a_hit",
             "animals", "per_mb_median", "per_mb_q1", "per_mb_q3", "per_mb_min", "per_mb_max", "per_mb_mean",
             "rank", "gene", "vf_name", "category", "bins", "item", "value", "expected", "agrees", "note"]
    crows = []
    seen = [l for l in LENS_ORDER if l in lens_hits] + sorted(set(lens_hits) - set(LENS_ORDER))
    for label in seen + [l for l in LENS_ORDER if l not in lens_hits]:
        crows.append({"row_type": "lens", "lens": label, "genes": len(lens_genes[label]), "hits": lens_hits[label],
                      "share_of_b3_hits_pct": fmt(100.0 * lens_hits[label] / grp_hits["B3"], "{:.2f}")
                      if grp_hits["B3"] else "NA",
                      "contigs": len(lens_contigs[label]), "animals_with_a_hit": len(lens_animals[label]),
                      "animals": len(animals),
                      "note": LENS_IMPOSSIBLE.get(label, "the lens of the reference gene's source species, the "
                                                         "assignment Tables S14k and S14l use"),
                      **P38.per_mb_stats(lens_per_animal[label], meta, animals)})
        for i, (gene, n) in enumerate(sorted(lens_gene_hits[label].items(),
                                             key=lambda kv: (-kv[1], kv[0]))[:top_n], start=1):
            g = lens_of.get(gene, {})
            crows.append({"row_type": "top_gene", "lens": label, "rank": i, "gene": gene,
                          "vf_name": g.get("vf_name", "not_mapped"), "category": g.get("category", UNASSIGNED),
                          "hits": n, "contigs": len(gene_contigs[gene]),
                          "animals_with_a_hit": len(gene_animals[gene]), "animals": len(animals),
                          "bins": len(gene_bins[gene]),
                          "share_of_b3_hits_pct": fmt(100.0 * n / lens_hits[label], "{:.2f}")
                          if lens_hits[label] else "NA",
                          "note": "share of the hits of this lens"})
    # the same lenses over every counted hit, so the share of Anbu's 19,779 is in the table beside the B3 share
    for label in [l for l in LENS_ORDER if l in all_lens_hits] + sorted(set(all_lens_hits) - set(LENS_ORDER)):
        crows.append({"row_type": "lens_all_hits", "lens": label, "genes": len(all_lens_genes[label]),
                      "hits": all_lens_hits[label],
                      "share_of_b3_hits_pct": "NA", "animals": len(animals),
                      "share_of_all_hits_pct": fmt(100.0 * all_lens_hits[label] / counted, "{:.2f}")
                      if counted else "NA",
                      "note": "this lens over every counted hit of Table S14m, not only the B3 ones"})
    lens_sum = sum(lens_hits.values())
    unk_b3, unk_all = lens_hits.get(NO_LENS_LABEL, 0), all_lens_hits.get(NO_LENS_LABEL, 0)
    for item, value, expected, why in [
            ("unknown_share_of_all_hits_pct", fmt(100.0 * unk_all / counted, "{:.2f}") if counted else "NA", "NA",
             f"{unk_all} of the {counted} counted hits carry the lens `unknown`"),
            ("unknown_share_of_b3_hits_pct", fmt(100.0 * unk_b3 / grp_hits['B3'], "{:.2f}")
             if grp_hits["B3"] else "NA", "NA",
             f"{unk_b3} of the {grp_hits['B3']} B3 hits carry the lens `unknown`"),
            ("b3_hits_on_a_gene_with_no_lensed_reference", b3_from_hits.get("no_species_lens", 0), "NA",
             "B3 hits whose gene has no reference at all of a species the lens table holds: `unknown` by "
             "default, not by judgement (Table S14af)"),
            ("b3_hits_on_a_gene_of_both_kinds", b3_from_hits.get("both", 0), "NA",
             "B3 hits whose gene mixes references of species the lens table holds and species it does not"),
            ("all_hits_on_a_gene_with_no_lensed_reference", from_hits.get("no_species_lens", 0), "NA",
             "the same over every counted hit"),
            ("lenses_add_up_to_b3", lens_sum, grp_hits["B3"], "the lenses add up to the B3 total"),
            ("b3_hits_with_no_lens", lens_hits.get("no_lens", 0), "NA",
             "B3 hits on a gene name with no reference sequence that carried a lens"),
            ("lens_labels_used", len([l for l in lens_hits if lens_hits[l]]), "NA",
             "how many of Anbu's labels actually occur; plant and generic cannot, see their rows")]:
        agrees = "NA" if str(expected) in ("", "NA") else ("yes" if str(value) == str(expected) else "no")
        crows.append({"row_type": "check", "item": item, "value": value, "expected": expected, "agrees": agrees,
                      "note": why})
    fill(crows, ccols)
    write(f"{out}/vfdb_b3_by_lens.tsv", ccols, crows)

    # ---- S14ad: B3 on the contigs of the counted pathogen species -----------------------------------------------
    dcols = ["row_type", "host_group", "call", "species", "taxid", "bins", "bins_with_a_b3_hit", "hits", "genes",
             "animals", "species_counted", "species_with_bins", "species_with_a_b3_hit", "item", "value",
             "expected", "agrees", "note"]
    drows = []
    for g in host_groups:
        tax = [t for (gg, t) in gr if gg == g]
        with_bins = [t for t in tax if by_taxid.get(t)]
        hit_sp = [t for t in tax if sp_hits.get((g, t))]
        drows.append({"row_type": "host_group", "host_group": g, "call": "any",
                      "species_counted": len(tax), "species_with_bins": len(with_bins),
                      "species_with_a_b3_hit": len(hit_sp),
                      "bins": len({b for t in with_bins for b in by_taxid.get(t, [])}),
                      "bins_with_a_b3_hit": len({b for t in tax for b in sp_bins.get((g, t), set())}),
                      "hits": sum(sp_hits.get((g, t), 0) for t in tax),
                      "genes": len({x for t in tax for x in sp_genes.get((g, t), set())}),
                      "animals": len({a for t in tax for a in sp_animals.get((g, t), set())}),
                      "note": "the counted species of this host group, the ones with at least one analysed bin, "
                              "and the ones whose bins carry at least one B3 hit"})
        for t in sorted(tax, key=lambda x: (-sp_hits.get((g, x), 0), gr[(g, x)]["species"].lower())):
            if not by_taxid.get(t):
                continue
            drows.append({"row_type": "species", "host_group": g, "call": gr[(g, t)]["call"],
                          "species": gr[(g, t)]["species"], "taxid": t, "bins": len(by_taxid.get(t, [])),
                          "bins_with_a_b3_hit": len(sp_bins.get((g, t), set())),
                          "hits": sp_hits.get((g, t), 0), "genes": len(sp_genes.get((g, t), set())),
                          "animals": len(sp_animals.get((g, t), set())),
                          "note": "a counted species with at least one analysed bin"})
    all_bins_hit = {b for k in sp_bins for b in sp_bins[k]}
    # Distinct species (patch 38d, Anbu 17 December): a species can be a counted human pathogen AND a counted
    # animal pathogen, and then it has one row per host group above, so a count over (host group, species) pairs
    # is a sum over the groups and counts it twice. The `_summed_over_host_groups` rows are those sums, which is
    # what the host-group rows add up to; the `_distinct` rows count each species and each bin once.
    groups_of = defaultdict(list)                    # taxid -> host groups it is counted in, in host-group order
    for g in host_groups:
        for (gg, t) in gr:
            if gg == g:
                groups_of[t].append(g)
    both = sorted((t for t, gs in groups_of.items() if len(gs) > 1),
                  key=lambda t: (-sp_hits.get((groups_of[t][0], t), 0), gr[(groups_of[t][0], t)]["species"].lower()))
    for t in both:
        g0 = groups_of[t][0]
        drows.append({"row_type": "species_in_both_host_groups", "host_group": ";".join(groups_of[t]),
                      "call": "; ".join(f"{g}: {gr[(g, t)]['call']}" for g in groups_of[t]),
                      "species": gr[(g0, t)]["species"], "taxid": t, "bins": len(by_taxid.get(t, [])),
                      "bins_with_a_b3_hit": len(sp_bins.get((g0, t), set())),
                      "hits": sp_hits.get((g0, t), 0), "genes": len(sp_genes.get((g0, t), set())),
                      "animals": len(sp_animals.get((g0, t), set())),
                      "note": "a species counted in more than one host group: it has a species row in each, so the "
                              "`_summed_over_host_groups` rows count it once per group; bins, bins with a B3 hit, "
                              "hits, genes and animals here are its own, counted once"})
    both_hits = sum(sp_hits.get((groups_of[t][0], t), 0) for t in both)
    summed_hits = sum(sp_hits.values())
    for item, value, expected, why in [
            ("species_with_a_b3_hit_summed_over_host_groups",
             sum(1 for (g, t) in gr if g in host_groups and sp_hits.get((g, t))), "NA",
             "counted human-pathogen and animal-pathogen species whose bins carry at least one B3 hit, SUMMED over "
             "the host groups: a species in both groups counts twice; the distinct count is the next row"),
            ("species_with_a_b3_hit_distinct",
             len({t for (g, t) in gr if g in host_groups and sp_hits.get((g, t))}), "NA",
             "the same species, each counted once"),
            ("species_with_bins_summed_over_host_groups",
             sum(1 for (g, t) in gr if g in host_groups and by_taxid.get(t)), "NA",
             "the denominator, counted species with at least one analysed bin, SUMMED over the host groups: a "
             "species in both groups counts twice; the distinct count is the next row"),
            ("species_with_bins_distinct", len({t for (g, t) in gr if g in host_groups and by_taxid.get(t)}), "NA",
             "the same species, each counted once"),
            ("bins_with_a_b3_hit_distinct", len(all_bins_hit), "NA",
             "distinct bins of those species with at least one B3 hit, each bin counted once although a bin of a "
             "species in both groups belongs to both"),
            ("species_in_both_host_groups", len(both), "NA",
             "counted species that are both a human and an animal pathogen, listed in the "
             "species_in_both_host_groups rows with their calls, bins and hits"),
            ("species_in_both_host_groups_with_bins", sum(1 for t in both if by_taxid.get(t)), "NA",
             "those with at least one analysed bin: the difference between species_with_bins_summed_over_host_groups "
             "and species_with_bins_distinct"),
            ("b3_hits_on_those_bins", sp_hits_once, "NA",
             "B3 hits on contigs binned into one of those species, each hit counted once; a hit on a contig "
             "with no bin cannot be counted here, which is why this is below the B3 total"),
            ("b3_hits_on_those_bins_summed_per_host_group", summed_hits, "NA",
             "the same hits summed over the host groups, which is what the species rows add up to: a bin whose "
             "species is both a human and an animal pathogen contributes to both"),
            ("b3_hits_on_bins_of_species_in_both_host_groups", both_hits, summed_hits - sp_hits_once,
             "the B3 hits on the bins of the species in both host groups, each counted once; expected is "
             "b3_hits_on_those_bins_summed_per_host_group minus b3_hits_on_those_bins (Anbu's 387 - 311 = 76 in "
             "job 4090192), so `agrees yes` says the whole gap between the two rows is these species and no bin "
             "is counted under two species"),
            ("b3_hits_total", grp_hits["B3"], "NA", "for comparison, every B3 hit")]:
        agrees = "NA" if str(expected) in ("", "NA") else ("yes" if str(value) == str(expected) else "no")
        drows.append({"row_type": "check", "item": item, "value": value, "expected": expected, "agrees": agrees,
                      "note": why})
    fill(drows, dcols)
    write(f"{out}/vfdb_b3_pathogen_species.tsv", dcols, drows)

    # ---- S14ae: the seven capsule and surface names, for review -------------------------------------------------
    rev = review_rows(st["review_tsv"], st) if st.get("review_tsv") else {}
    # S14ae is the REVIEW table: only the seven names, never the virulence factors the rule decides by name.
    surf = [r for r in read(surface_genes_path) if "review" in (r.get("listed_for") or "")]
    ecols = ["row_type", "vf_name", "gene", "category", "group", "in_b3", "references", "hits", "contigs",
             "animals", "animals_pct", "bins", "bin_genera", "housekeeping", "function_class", "function",
             "decided_by", "reason", "header_description", "item", "value", "note"]
    erows, matched = [], set()
    for r in sorted(surf, key=lambda x: (x["vf_name"], -int(x["references"] or 0), x["gene"])):
        key = (r["vf_name"], r["gene"])
        matched.add(key)
        jr = rev.get(key, {})
        g = lens_of.get(r["gene"], {})
        n = gene_hits.get(r["gene"], 0)
        erows.append({"row_type": "gene", "vf_name": r["vf_name"], "gene": r["gene"],
                      "category": g.get("category", UNASSIGNED), "group": g.get("group", UNASSIGNED),
                      "in_b3": g.get("in_b3", "no"), "references": r["references"], "hits": n,
                      "contigs": len(gene_contigs[r["gene"]]), "animals": len(gene_animals[r["gene"]]),
                      "animals_pct": fmt(100.0 * len(gene_animals[r["gene"]]) / len(animals), "{:.1f}"),
                      "bins": len(gene_bins[r["gene"]]),
                      "bin_genera": ";".join(f"{x}={k}" for x, k in
                                             gene_genera[r["gene"]].most_common(maxg)) or "no bin",
                      "housekeeping": jr.get("housekeeping", "not_assessed"),
                      "function_class": jr.get("function_class", "not_assessed"),
                      "function": jr.get("function", "not assessed; the header description is beside it"),
                      "decided_by": jr.get("decided_by", "NA"), "reason": jr.get("reason", "NA"),
                      "header_description": r["header_description"],
                      "note": "REVIEW ONLY: no group changes with this row"})
    for key, jr in sorted(rev.items()):
        if key in matched:
            continue
        erows.append({"row_type": "unmatched_review_row", "vf_name": key[0], "gene": key[1],
                      "housekeeping": jr["housekeeping"], "function_class": jr["function_class"],
                      "function": jr["function"], "decided_by": jr["decided_by"], "reason": jr["reason"],
                      "note": "the review file judges this gene, but the database files no reference sequence "
                              "under this virulence-factor name with this gene name"})
    for item, value, why in [
            ("genes_listed", len(surf), "gene names the database files under the seven names"),
            ("genes_assessed", sum(1 for r in erows if r["row_type"] == "gene"
                                   and r["housekeeping"] != "not_assessed"), "with a judgement in the review file"),
            ("genes_not_assessed", sum(1 for r in erows if r["row_type"] == "gene"
                                       and r["housekeeping"] == "not_assessed"), "with none"),
            ("genes_housekeeping_yes", sum(1 for r in erows if r["housekeeping"] == "yes"),
             "the reference protein's function is a housekeeping one"),
            ("genes_housekeeping_partly", sum(1 for r in erows if r["housekeeping"] == "partly"),
             "a precursor or envelope step shared with ordinary metabolism"),
            ("hits_on_housekeeping_or_partly",
             sum(int(r["hits"] or 0) for r in erows if r["row_type"] == "gene"
                 and r["housekeeping"] in ("yes", "partly")),
             "hits of the seven names on a gene whose reference has a housekeeping or shared function"),
            ("hits_on_the_seven_names", sum(int(r["hits"] or 0) for r in erows if r["row_type"] == "gene"),
             "every hit of the seven names, for comparison"),
            ("unmatched_review_rows", sum(1 for r in erows if r["row_type"] == "unmatched_review_row"),
             "rows of the review file with no gene of that name in the database")]:
        erows.append({"row_type": "check", "item": item, "value": value, "note": why})
    fill(erows, ecols)
    write(f"{out}/vfdb_surface_gene_review.tsv", ecols, erows)

    # ---- S14af: the source species the lens table does not hold, with their hits --------------------------------
    # The lens step wrote the species and their reference sequences; the hits are joined on here, through the
    # gene names those references carry. A gene name can carry references of several species, so a hit is counted
    # for every species whose references spell that gene: the species rows overlap, and the total row gives the
    # union, which does not.
    fcols = ["row_type", "species", "references", "share_of_references_pct", "genes", "genes_with_a_hit", "hits",
             "share_of_all_hits_pct", "b3_hits", "share_of_b3_hits_pct", "animals_with_a_hit", "animals",
             "lens_given", "gene_names", "item", "value", "expected", "agrees", "note"]
    frows, nolens_rows = [], read(species_no_lens_path)
    all_nolens_genes = set()
    for r in nolens_rows:
        if r["row_type"] != "species":
            continue
        genes = [g for g in (r["gene_names"] or "").split(";") if g]
        all_nolens_genes.update(genes)
        hit = [g for g in genes if gene_hits.get(g)]
        hits = sum(gene_hits.get(g, 0) for g in genes)
        b3h = sum(b3_gene_hits.get(g, 0) for g in genes)
        frows.append({"row_type": "species", "species": r["species"], "references": r["references"],
                      "share_of_references_pct": r["share_of_references_pct"], "genes": r["genes"],
                      "genes_with_a_hit": len(hit), "hits": hits,
                      "share_of_all_hits_pct": fmt(100.0 * hits / counted, "{:.2f}") if counted else "NA",
                      "b3_hits": b3h,
                      "share_of_b3_hits_pct": fmt(100.0 * b3h / grp_hits["B3"], "{:.2f}")
                      if grp_hits["B3"] else "NA",
                      "animals_with_a_hit": len({a for g in genes for a in gene_animals.get(g, set())}),
                      "animals": len(animals), "lens_given": r["lens_given"], "gene_names": r["gene_names"],
                      "note": r["note"]})
    frows.sort(key=lambda r: (-int(r["references"] or 0), r["species"]))
    union_hits = sum(gene_hits.get(g, 0) for g in all_nolens_genes)
    union_b3 = sum(b3_gene_hits.get(g, 0) for g in all_nolens_genes)
    tot = [r for r in nolens_rows if r["row_type"] == "total"]
    frows.append({"row_type": "total", "species": tot[0]["species"] if tot else "NA",
                  "references": tot[0]["references"] if tot else 0,
                  "share_of_references_pct": tot[0]["share_of_references_pct"] if tot else "NA",
                  "genes": len(all_nolens_genes),
                  "genes_with_a_hit": sum(1 for g in all_nolens_genes if gene_hits.get(g)),
                  "hits": union_hits,
                  "share_of_all_hits_pct": fmt(100.0 * union_hits / counted, "{:.2f}") if counted else "NA",
                  "b3_hits": union_b3,
                  "share_of_b3_hits_pct": fmt(100.0 * union_b3 / grp_hits["B3"], "{:.2f}")
                  if grp_hits["B3"] else "NA",
                  "animals_with_a_hit": len({a for g in all_nolens_genes for a in gene_animals.get(g, set())}),
                  "animals": len(animals), "lens_given": NO_LENS_LABEL, "gene_names": "NA",
                  "note": "the union over the species rows, counting each gene name and each hit once"})
    # The one row that says whether this patch and Tables S14k and S14l can disagree: those tables look a
    # reference up only when it has a hit, and stop if its species has no lens. A gene here with a hit whose
    # references ALL lack a lens is a hit they would have stopped on, so 0 means the two rules cannot differ on
    # any hit of this run.
    only_nolens_hits = sum(n for g, n in gene_hits.items()
                           if (lens_of.get(g, {}).get("lens_from") == "no_species_lens"))
    for item, value, expected, why in [
            ("species_without_a_lens", sum(1 for r in frows if r["row_type"] == "species"), "NA",
             "source species of the database that the set's species-to-lens table (stage3f_virulence_lens/"
             "virulence_species_lens.tsv, the one Tables S14k and S14l read) has no row for"),
            ("references_without_a_lens", tot[0]["references"] if tot else 0, "NA",
             "their reference sequences, all of them given the lens `unknown` here"),
            ("hits_on_a_gene_with_no_lensed_reference", only_nolens_hits, 0,
             "hits whose gene has no reference of a species the lens table holds; Tables S14k and S14l stop on "
             "such a hit, so 0 means this patch and those tables cannot disagree on any hit of this run"),
            ("b3_hits_on_a_gene_with_no_lensed_reference", b3_from_hits.get("no_species_lens", 0), "NA",
             "the same among the B3 hits"),
            ("b3_hits_on_a_gene_of_both_kinds", b3_from_hits.get("both", 0), "NA",
             "B3 hits whose gene mixes lensed and unlensed references, where the majority rule decides over "
             "both kinds"),
            ("unknown_share_of_all_hits_pct",
             fmt(100.0 * all_lens_hits.get(NO_LENS_LABEL, 0) / counted, "{:.2f}") if counted else "NA", "NA",
             "the lens `unknown` over every counted hit, both origins together"),
            ("unknown_share_of_b3_hits_pct",
             fmt(100.0 * lens_hits.get(NO_LENS_LABEL, 0) / grp_hits["B3"], "{:.2f}")
             if grp_hits["B3"] else "NA", "NA",
             "the lens `unknown` over the B3 hits, which is what the usefulness of the B3 lens split turns on")]:
        agrees = "NA" if str(expected) in ("", "NA") else ("yes" if str(value) == str(expected) else "no")
        frows.append({"row_type": "check", "item": item, "value": value, "expected": expected, "agrees": agrees,
                      "note": why})
    fill(frows, fcols)
    write(f"{out}/vfdb_species_without_lens.tsv", fcols, frows)

    # ---- what the log says --------------------------------------------------------------------------------------
    print(f"tables: {counted} hits on {len(animals)} animals ({outside} outside); S14t total {s14t_total}")
    for r in arows:
        if r["row_type"] == "group":
            print(f"  {r['group']} ({r['label']}): {r['hits']} hits ({r['share_of_hits_pct']} %), "
                  f"{r['animals_with_a_hit']} animals, per Mb median {r['per_mb_median']}")
    print(f"  B3 = {grp_hits['B3']}: {b3_in_b2} inside B2 and {b3_in_removed} inside the removed secretion "
          f"systems, so B3 is {'a subset of B2' if b3_in_removed == 0 else 'NOT a subset of B2'}")
    for src, n in b3_from.most_common():
        print(f"    from {src}: {n}")
    for r in crows:
        if r["row_type"] == "lens":
            print(f"  lens {r['lens']}: {r['hits']} hits, {r['animals_with_a_hit']} animals, "
                  f"per Mb median {r['per_mb_median']}")
    for r in drows:
        if r["row_type"] == "host_group":
            print(f"  {r['host_group']}: {r['species_with_a_b3_hit']} of {r['species_with_bins']} species with "
                  f"bins carry a B3 hit, on {r['bins_with_a_b3_hit']} of {r['bins']} bins")
    print(f"  lens `{NO_LENS_LABEL}`: {all_lens_hits.get(NO_LENS_LABEL, 0)} of the {counted} counted hits and "
          f"{lens_hits.get(NO_LENS_LABEL, 0)} of the {grp_hits['B3']} B3 hits")
    print(f"  {len(all_nolens_genes)} gene names carry a reference of a species with no lens; "
          f"{only_nolens_hits} hits fall on a gene with no lensed reference at all, "
          + ("so Tables S14k and S14l would not have stopped on any hit of this run"
             if not only_nolens_hits else "which is where Tables S14k and S14l would stop"))
    for rows in (arows, crows, drows, frows):
        for r in rows:
            if r["row_type"] == "check" and r["agrees"] == "no":
                print(f"  DIFFERENCE {r['item']}: {r['value']} here, {r['expected']} expected ({r['note']})")
    for name in ("vfdb_b3_membership.tsv", "vfdb_group_b3.tsv", "vfdb_b3_vf_names.tsv", "vfdb_b3_by_lens.tsv",
                 "vfdb_b3_pathogen_species.tsv", "vfdb_surface_gene_review.tsv",
                 "vfdb_species_without_lens.tsv"):
        print(f"-> {out}/{name}")


def fill(rows, cols):
    for r in rows:
        for c in cols:
            r.setdefault(c, "NA")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        die(__doc__)
    cmd, args = sys.argv[1], sys.argv[2:]
    if cmd == "lens" and len(args) == 8:
        lens(*args)
    elif cmd == "tables" and len(args) == 18:
        tables(*args)
    else:
        die(f"usage:\n{__doc__}")
