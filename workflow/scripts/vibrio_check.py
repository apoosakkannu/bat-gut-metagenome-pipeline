"""Vibrio genome check: the Vibrio cholerae bin of the Nathusius bat BA05554F against the pinned
reference panel of config/vibrio_references.tsv.

Subcommands (one per rule in workflow/rules/vibrio_check.smk):

  refs <references.tsv> <cache_dir> <out_dir> <ref_meta.tsv> '<settings json>'
       The 35 panel genomes. Unlike the Campylobacter panel file, config/vibrio_references.tsv already
       carries the md5 that was taken from each assembly's own md5checksums.txt when the panel was built,
       so the digest is a pin: a cached or freshly downloaded file is checked against the recorded md5
       and sha256 and the run stops on any mismatch, without trusting whatever NCBI serves today. The
       panel composition is checked against the group counts in the settings, so a silently shrunken
       panel stops the run instead of producing a thinner comparison.
  tips <genomes.tsv> <core_genes.tsv> <tree.nwk> '<settings json>' <tree_tips.tsv> <tree_summary.tsv>
       The tip labels of the core-gene tree and where the bin sits in it, read after the tree is rooted
       on the V. mimicus outgroup, with the unrooted reading and the nearest tips by patristic distance
       beside it.
  ani  <bins_selected.tsv> <ref_meta.tsv> <skani.tsv> '<settings json>' <ani_long.tsv> <ani_summary.tsv>
       One row per bin x panel genome, every pair present whether or not skani reported it, and a
       per-bin summary with the closest references and the per-group best ANI.

Everything else in the check is already written once and is reused rather than reimplemented, so a
change to the method lands in every check at the same time:

  bins, genomes                     workflow/scripts/campylobacter_check.py
  proteins, core, supermatrix       workflow/scripts/escherichia_pathotype.py (via campylobacter_check)
"""

import collections
import csv
import gzip
import hashlib
import json
import pathlib
import shutil
import sys
import urllib.request

# Same sibling-import note as campylobacter_check.py: the rules run this under `python -I`, which drops
# the script's own directory from sys.path, so that one directory is put back. It is this repository's
# own workflow/scripts, never a data or download directory.
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import campylobacter_check as cck  # noqa: E402

REF_META_COLS = ["ref_file", "refseq_accession", "assembly_name", "species", "strain", "assembly_level",
                 "group", "origin", "host", "isolation_source", "geo_loc_name", "collection_date",
                 "biosample_accession", "contigs", "size_bp", "md5", "sha256", "note"]
ANI_LONG_COLS = ["bin_id", "target", "host", "sample_id", "subject_id", "species", "strain", "group",
                 "origin", "assembly_level", "reported", "ani", "align_fraction_query",
                 "align_fraction_reference", "note"]
TREE_SUMMARY_COLS = ["bin_id", "target", "host", "sample_id", "sister_tips", "sister_group",
                     "sister_support", "nearest_reference_tip", "nearest_reference_species",
                     "nearest_reference_group", "nearest_reference_origin", "patristic_to_nearest",
                     "nearest_by_distance", "unrooted_sister_tips", "unrooted_sister_count",
                     "core_genes", "note"]
ANI_SUMMARY_COLS = ["bin_id", "target", "host", "sample_id", "checkm2_completeness",
                    "checkm2_contamination", "contigs", "size_bp", "mean_depth", "gtdb_species", "references_reported",
                    "references_total", "best_ani", "best_ani_subject", "best_ani_species",
                    "best_ani_strain", "best_ani_group", "best_ani_af_query", "closest_references",
                    "best_per_group", "species_boundary", "note"]


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def check_panel(rows, settings):
    """Stop unless the panel still holds the groups the comparison is built on."""
    groups = collections.Counter(r["group"] for r in rows)
    problems = []
    total = settings.get("expected_references")
    if total is not None and len(rows) != total:
        problems.append(f"{len(rows)} references, config expects {total}")
    for name, want in sorted(settings.get("min_per_group", {}).items()):
        if groups[name] < want:
            problems.append(f"group {name}: {groups[name]} references, at least {want} required")
    if problems:
        sys.exit("reference panel does not match the configured composition:\n  " + "\n  ".join(problems))
    print("panel groups:", dict(sorted(groups.items())))


def cmd_refs(references, cache, out_dir, ref_meta, settings):
    s = json.loads(settings)
    rows = cck.read_tsv(references)
    seen = collections.Counter(r["assembly_accession"] for r in rows)
    duplicates = sorted(a for a, n in seen.items() if n > 1)
    if duplicates:
        sys.exit(f"duplicate accessions in {references}: {duplicates}")
    check_panel(rows, s)
    out = pathlib.Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    meta = []
    for r in rows:
        acc, name = r["assembly_accession"], r["genomic_file"]
        dest = out / name
        cached = pathlib.Path(cache) / name if cache else None
        if cached and cached.is_file():
            shutil.copyfile(cached, dest)
            source = str(cached)
        else:
            source = f"{r['base_url'].rstrip('/')}/{name}"
            urllib.request.urlretrieve(source, dest)
            if cached:
                cached.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(dest, cached)
        # The panel file's md5 is the one NCBI published in md5checksums.txt when the panel was pinned.
        # Checking against it, rather than against whatever md5checksums.txt says now, is what makes the
        # panel a pin: the genome this run compares against is byte for byte the genome the panel named.
        got_md5, got_sha = cck.md5(dest), sha256_of(dest)
        if got_md5 != r["md5"]:
            sys.exit(f"md5 mismatch for {name}: {got_md5} != {r['md5']} (pinned)")
        if r.get("sha256") and got_sha != r["sha256"]:
            sys.exit(f"sha256 mismatch for {name}: {got_sha} != {r['sha256']} (pinned)")
        if r.get("bytes") and dest.stat().st_size != int(r["bytes"]):
            sys.exit(f"size mismatch for {name}: {dest.stat().st_size} != {r['bytes']} (pinned)")
        plain = out / f"{acc}.fna"
        with gzip.open(dest, "rb") as src, open(plain, "wb") as dst:
            shutil.copyfileobj(src, dst)
        contigs, size = cck.fasta_stats(plain)
        print(f"{acc}\t{r['strain']}\tmd5 ok {got_md5}\t{contigs} contigs\t{size} bp\t{source}")
        meta.append({**r, "ref_file": name, "refseq_accession": acc, "origin": r["source"],
                     "md5": got_md5, "sha256": got_sha, "contigs": contigs, "size_bp": size})
    cck.write_tsv(ref_meta, meta, REF_META_COLS)
    print("references:", len(meta))


def cmd_ani(selected_tsv, ref_meta, skani_tsv, settings, long_tsv, summary_tsv):
    """Completeness and ANI: every bin x panel pair, reported or not, and the per-bin summary."""
    s = json.loads(settings)
    bins = cck.read_tsv(selected_tsv)
    refs = cck.read_tsv(ref_meta)
    hits = cck.read_skani(skani_tsv)
    floor = s["skani_screen_identity"]
    boundary = s["species_boundary"]
    rows, summary = [], []
    for b in bins:
        stem = b["bin_id"]
        reported = []
        for ref in refs:
            h = hits.get((stem, ref["refseq_accession"]))
            row = {"bin_id": stem, "target": b["target"], "host": b["host"],
                   "sample_id": b["sample_id"], "subject_id": ref["refseq_accession"],
                   "species": ref["species"], "strain": ref["strain"], "group": ref["group"],
                   "origin": ref["origin"], "assembly_level": ref["assembly_level"]}
            if h is None:
                # skani screens out pairs below `skani_screen_identity`; the pair stays in the table with
                # an empty ANI so "not reported" is never read as "not compared".
                row.update({"reported": "no", "ani": "", "align_fraction_query": "",
                            "align_fraction_reference": "",
                            "note": f"below the skani screening threshold of {floor}% identity"})
            else:
                ani = float(h["ANI"])
                row.update({"reported": "yes", "ani": f"{ani:.4f}",
                            "align_fraction_query": h["Align_fraction_query"],
                            "align_fraction_reference": h["Align_fraction_ref"],
                            "note": "" if ani >= s["ani_trusted_identity"] else
                                    f"below {s['ani_trusted_identity']}% ANI, where skani's estimate is "
                                    "not reliable; treat as a lower bound"})
                reported.append((ani, ref, h))
            rows.append(row)
        reported.sort(key=lambda x: -x[0])
        best = reported[0] if reported else None
        per_group = {}
        for ani, ref, _ in reported:
            if ref["group"] not in per_group:
                per_group[ref["group"]] = ani
        top = reported[:s["report_top_n"]]
        same_species = [(a, r) for a, r, _ in reported if a >= boundary]
        if best is None:
            call = "no reference reported"
        elif best[0] >= boundary:
            species = sorted({r["species"].split(" str")[0] for _, r in same_species})
            call = (f"at or above the {boundary}% species boundary against "
                    f"{len(same_species)} of {len(refs)} panel genomes ({'; '.join(species)})")
        else:
            call = (f"below the {boundary}% species boundary against every panel genome; "
                    f"best {best[0]:.2f}% to {best[1]['species']}")
        summary.append({
            "bin_id": stem, "target": b["target"], "host": b["host"], "sample_id": b["sample_id"],
            "checkm2_completeness": b["checkm2_completeness"],
            "checkm2_contamination": b["checkm2_contamination"], "contigs": b["contigs"],
            "size_bp": b["size_bp"], "mean_depth": b.get("mean_depth", ""),
            "gtdb_species": b["gtdb_species"],
            "references_reported": len(reported), "references_total": len(refs),
            "best_ani": f"{best[0]:.4f}" if best else "",
            "best_ani_subject": best[1]["refseq_accession"] if best else "",
            "best_ani_species": best[1]["species"] if best else "",
            "best_ani_strain": best[1]["strain"] if best else "",
            "best_ani_group": best[1]["group"] if best else "",
            "best_ani_af_query": best[2]["Align_fraction_query"] if best else "",
            "closest_references": "; ".join(
                f"{r['strain'] or r['refseq_accession']} ({r['group']}) {a:.2f}%" for a, r, _ in top),
            "best_per_group": "; ".join(f"{g} {a:.2f}%" for g, a in sorted(per_group.items())),
            "species_boundary": boundary,
            "note": call,
        })
        print(f"{stem}\t{len(reported)}/{len(refs)} reported\tbest "
              f"{summary[-1]['best_ani'] or 'none'} {summary[-1]['best_ani_strain']}\t{call}")
    cck.write_tsv(long_tsv, rows, ANI_LONG_COLS)
    cck.write_tsv(summary_tsv, summary, ANI_SUMMARY_COLS)
    print("ani rows:", len(rows), "bins:", len(summary))


def outgroup_clade(root, outgroup_tips):
    """The node whose tip set is exactly the outgroup, or None if the outgroup is not monophyletic.

    A FastTree tree is unrooted, written with an arbitrary trifurcation, so the node a tip hangs from
    says nothing on its own. Either side of the outgroup branch defines the same split, so a node whose
    tips are the complement of the outgroup is the same answer seen from the other side.
    """
    want = set(outgroup_tips)
    everything = {t.name for t in root.tips()}
    stack = list(root.children)
    while stack:
        n = stack.pop()
        names = {t.name for t in n.tips()}
        if names == want or names == everything - want:
            return n
        stack.extend(n.children)
    return None


def reroot(root, node):
    """Re-root on the middle of the branch above `node` and return the new root.

    A branch carries the length and the support written at its lower end, so when the path from `node`
    up to the old root is reversed every branch hands its length and support to the node that becomes
    its new child. Nothing but the direction of those branches changes.
    """
    path = []
    n = node.parent
    while n is not None:
        path.append(n)
        n = n.parent
    new_root = cck.Node()
    carry_len, carry_sup = node.length / 2.0, node.support
    node.parent, node.length = new_root, node.length / 2.0
    new_root.children.append(node)
    previous = node
    for i, n in enumerate(path):
        n.children.remove(previous)
        parent = new_root if i == 0 else path[i - 1]
        parent.children.append(n)
        n.parent = parent
        n.length, n.support, carry_len, carry_sup = carry_len, carry_sup, n.length, n.support
        previous = n
    # The old root is now a node of degree one plus its remaining children; a node left with a single
    # child is a leftover of the rerooting, not a clade, so it is spliced out.
    last = path[-1] if path else None
    if last is not None and len(last.children) == 1:
        child = last.children[0]
        child.length += last.length
        child.parent = last.parent
        last.parent.children[last.parent.children.index(last)] = child
    return new_root


def cmd_tips(genomes_tsv, core_tsv, tree_nwk, settings, tips_tsv, summary_tsv):
    """Tip labels of the core-gene tree and where the bin sits in it, read on the rooted tree.

    The Campylobacter check reads the placement off the tree as FastTree writes it. That panel has no
    designated outgroup; this one does - V. mimicus is in the panel for exactly this - so the tree is
    rooted on it first. On the unrooted tree the bin's parent is whatever side of the arbitrary
    trifurcation it fell on, which here is half the panel; after rooting, the sister tips are the bin's
    actual closest relatives. Both readings are written out, so the rooting can be checked rather than
    taken on trust, and the nearest tips by patristic distance are written beside them because that
    ranking does not depend on the rooting at all.

    The root is named either as a panel group (`outgroup_group`) or, for a panel that has no group
    sitting outside the clade of interest, as an explicit list of panel accessions
    (`outgroup_genomes`), which takes precedence when it is set.
    """
    s = json.loads(settings)
    meta = {g["genome_id"]: g for g in cck.read_tsv(genomes_tsv)}
    bins_meta = {b["bin_id"]: b for b in cck.read_tsv(s["bins_selected"])}
    core = cck.read_tsv(core_tsv)
    root = cck.parse_newick(pathlib.Path(tree_nwk).read_text())
    names = [t.name for t in root.tips()]
    missing, extra = sorted(set(meta) - set(names)), sorted(set(names) - set(meta))
    if missing or extra:
        sys.exit(f"tree tips do not match the genome table; missing {missing}, unexpected {extra}")

    # Two ways to name the outgroup. `outgroup_group` is the original one and is what every check
    # written before the pathogen-group panels uses: a whole panel group sits outside the clade of
    # interest and the tree is rooted on it. Some panels have no such group - the Chlamydiaceae panel
    # carries its one out-of-genus genome inside an avian group, and the Enterococcus panel is a single
    # genus throughout - so `outgroup_genomes` names the root genomes by accession instead. It takes
    # precedence when it is set, and when it is not the behaviour is unchanged.
    if s.get("outgroup_genomes"):
        want = list(dict.fromkeys(s["outgroup_genomes"]))
        unknown = [a for a in want if a not in meta]
        if unknown:
            sys.exit(f"outgroup_genomes not in the panel: {unknown}")
        outgroup = [meta[a] for a in want]
        outgroup_label = "named outgroup"
    else:
        outgroup = [g for g in meta.values() if g["group"] == s["outgroup_group"]]
        if not outgroup:
            sys.exit(f"no genome of group {s['outgroup_group']!r} to root on")
        outgroup_label = s["outgroup_group"]
    unrooted_sisters = {}
    for bin_id in bins_meta:
        node = next(t for t in root.tips() if t.name == bin_id)
        unrooted_sisters[bin_id] = sorted(t.name for t in node.parent.tips() if t.name != bin_id)
    clade = outgroup_clade(root, [g["genome_id"] for g in outgroup])
    if clade is None:
        rooted, root_note = root, (f"the {outgroup_label} outgroup is not monophyletic in this "
                                   "tree; the placement below is read on the unrooted tree")
    else:
        rooted = reroot(root, clade)
        root_note = (f"rooted on the branch above the {len(outgroup)} {outgroup_label} genomes "
                     f"({', '.join(sorted(g['genome_id'] for g in outgroup))})")
    print(root_note)

    tips = rooted.tips()
    rows = []
    for t in tips:
        g = meta[t.name]
        b = bins_meta.get(t.name, {})
        rows.append({"tip": t.name, "genome_id": t.name, "kind": g["kind"], "label": g["label"],
                     "group": g["group"], "origin": g["origin"], "species": g["species"],
                     "strain": g["strain"], "target": b.get("target", ""), "host": b.get("host", "")})
    cck.write_tsv(tips_tsv, rows, cck.TIP_COLS)

    by_name = {t.name: t for t in tips}
    refs = [t for t in tips if meta[t.name]["kind"] == "reference"]
    summary = []
    for bin_id, b in sorted(bins_meta.items()):
        node = by_name[bin_id]
        sisters = [t for t in node.parent.tips() if t.name != bin_id] if node.parent else []
        distances = sorted(((cck.patristic(node, r), r) for r in refs), key=lambda x: x[0])
        nearest = distances[0][1] if distances else None
        groups = sorted({meta[t.name]["group"] for t in sisters})
        note = root_note
        if len(sisters) > s["max_sister_tips"]:
            note += (f"; {len(sisters)} sister tips, i.e. the bin sits on a poorly resolved branch "
                     "rather than beside a few close relatives")
        summary.append({
            "bin_id": bin_id, "target": b["target"], "host": b["host"], "sample_id": b["sample_id"],
            "sister_tips": "; ".join(f"{t.name} ({meta[t.name]['label']})" for t in sisters[:10]),
            "sister_group": "; ".join(groups),
            "sister_support": node.parent.support if node.parent else "",
            "nearest_reference_tip": nearest.name if nearest else "",
            "nearest_reference_species": meta[nearest.name]["species"] if nearest else "",
            "nearest_reference_group": meta[nearest.name]["group"] if nearest else "",
            "nearest_reference_origin": meta[nearest.name]["origin"] if nearest else "",
            "patristic_to_nearest": f"{distances[0][0]:.6f}" if nearest else "",
            "nearest_by_distance": "; ".join(
                f"{meta[r.name]['strain'] or r.name} ({meta[r.name]['group']}) {d:.6f}"
                for d, r in distances[:s["report_top_n"]]),
            "unrooted_sister_tips": "; ".join(unrooted_sisters[bin_id][:10]),
            "unrooted_sister_count": len(unrooted_sisters[bin_id]),
            "core_genes": len(core),
            "note": note,
        })
        print(f"{bin_id}\tsisters {summary[-1]['sister_group'] or 'none'}\tsupport "
              f"{summary[-1]['sister_support'] or 'na'}\tnearest "
              f"{summary[-1]['nearest_reference_species']}")
    cck.write_tsv(summary_tsv, summary, TREE_SUMMARY_COLS)
    print("tips:", len(rows), "core genes:", len(core))


COMMANDS = {"refs": cmd_refs, "ani": cmd_ani, "tips": cmd_tips,
            # Reused unchanged from the Campylobacter check and, through it, from the Escherichia
            # pathotype check (see the module docstring).
            "bins": cck.cmd_bins, "genomes": cck.cmd_genomes,
            "proteins": cck.ept.cmd_proteins, "core": cck.ept.cmd_core,
            "supermatrix": cck.ept.cmd_supermatrix}

if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in COMMANDS:
        sys.exit(f"usage: {sys.argv[0]} {{{'|'.join(COMMANDS)}}} ...")
    COMMANDS[sys.argv[1]](*sys.argv[2:])
