"""Plant taxa bin screen: Stage 3m bins against the reference genomes of config/plant_pathogen_taxa.tsv.

Subcommands (one per rule in workflow/rules/plant_taxa_screen.smk):

  refs   <taxa.tsv> <cache_dir> <out_dir> <ref_meta.tsv>
         Every taxa row with a `genomic_file`: copied from cache_dir when present, else fetched from the NCBI
         genomes FTP; md5 checked against the table; also written gunzipped as <acc>.fna for ANIb.
  bins   <bins.tsv> <bin_dir> '<settings json>' <bins.list> <selected.tsv>
         The bins to screen: `in_analysis_set` when bins.tsv has that column, otherwise CheckM2 completeness
         >= min_completeness and contamination <= max_contamination.
  anib   <skani.tsv> <ref_meta.tsv> <ref_dir> <bins.list> <blastn> <threads> '<settings json>' <tmp> <anib.tsv>
         Bins with a skani hit >= flag_ani, each against every reference of its best hit's genus.
  table  <selected.tsv> <skani.tsv> <ref_meta.tsv> <anib.tsv> '<settings json>' <out.tsv>
"""

import collections
import csv
import gzip
import hashlib
import json
import os
import pathlib
import shutil
import subprocess
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor

HOST_ORDER = ["Mallard", "Black bird", "Wood pigeon", "Nathusius bat"]
REF_META_COLS = ["ref_file", "genus", "species", "pathovar", "refseq_accession", "reported_plant_role"]
BIN_COLS = ["run_accession", "sample_id", "host", "batch", "bin", "contigs", "size_bp", "mean_depth",
            "checkm2_completeness", "checkm2_contamination", "checkm1_completeness", "checkm1_contamination",
            "quality", "kraken2_majority_genus", "kraken2_majority_genus_bp_share"]
COLS = BIN_COLS + [
    "skani_n_refs_reported", "skani_best_accession", "skani_best_genus", "skani_best_species",
    "skani_best_pathovar", "skani_best_ani", "skani_best_af_query", "skani_best_af_ref",
    "skani_best_reported_plant_role", "skani_best_role_class", "skani_flag_ge88",
    "skani_refs_ge88", "species_level_match_ge95",
    "anib_species_accession", "anib_species_ani", "anib_species_af", "anib_species_frags",
    "anib_skani_offset_species", "anib_best_in_genus_accession", "anib_best_in_genus_species",
    "anib_best_in_genus_ani", "anib_best_in_genus_af", "anib_genus_refs_compared",
    "anib_confirms_ge95"]


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, cols):
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def bin_key(path):
    """<run>__<bin> from .../runs/<run>/refined_bins/<bin>.fa"""
    p = pathlib.Path(path)
    return f"{p.parts[-3]}__{p.name[:-3]}"


def cmd_refs(taxa, cache, out_dir, ref_meta):
    out = pathlib.Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    meta = []
    for r in read_tsv(taxa):
        name = r["genomic_file"]
        if not name:
            print(f"no genome: {r['genus']} {r['species']} ({r['refseq_accession']})")
            continue
        dest = out / name
        cached = pathlib.Path(cache) / name if cache else None
        if cached and cached.is_file():
            shutil.copyfile(cached, dest)
            source = cached
        else:
            acc = r["refseq_accession"]
            digits = acc.split("_")[1].split(".")[0]
            source = (f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{acc[:3]}/{digits[0:3]}/{digits[3:6]}/"
                      f"{digits[6:9]}/{acc}_{r['assembly_name'].replace(' ', '_')}/{name}")
            urllib.request.urlretrieve(source, dest)
        got = md5(dest)
        if got != r["md5"]:
            sys.exit(f"md5 mismatch for {name}: {got} != {r['md5']}")
        with gzip.open(dest, "rb") as src, open(out / f"{r['refseq_accession']}.fna", "wb") as dst:
            shutil.copyfileobj(src, dst)
        print(f"{name}\tmd5 ok\t{source}")
        meta.append({**r, "ref_file": name})
    write_tsv(ref_meta, meta, REF_META_COLS)
    print("references:", len(meta))


def cmd_bins(bins_tsv, bin_dir, settings, bins_list, selected_tsv):
    s = json.loads(settings)
    rows = read_tsv(bins_tsv)
    col = s["analysis_set_column"]
    if rows and col in rows[0]:
        keep = [r for r in rows if r[col].strip().lower() in ("yes", "true", "1")]
        rule = f"column {col}"
    else:
        keep = [r for r in rows if float(r["checkm2_completeness"]) >= s["min_completeness"]
                and float(r["checkm2_contamination"]) <= s["max_contamination"]]
        rule = (f"no {col} column: CheckM2 completeness >= {s['min_completeness']} and "
                f"contamination <= {s['max_contamination']}")
    with open(bins_list, "w") as handle:
        for r in keep:
            path = pathlib.Path(bin_dir) / "runs" / r["run_accession"] / "refined_bins" / f"{r['bin']}.fa"
            if not path.is_file():
                sys.exit(f"missing bin FASTA {path}")
            handle.write(f"{path}\n")
    write_tsv(selected_tsv, keep, list(rows[0].keys()))
    print(f"bins: {len(keep)} of {len(rows)} ({rule})")


def anib(query, ref, blastn, tmp):
    """ANIb (Goris et al. 2007): query cut into 1020 bp fragments, blastn vs reference; a fragment counts when
    aligned over >= 70% of its length at >= 30% identity. Returns (ani or None, aligned fraction, fragments)."""
    os.makedirs(tmp, exist_ok=True)
    seqs, name = {}, None
    for line in open(query):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
    frags = os.path.join(tmp, "frags.fa")
    n = 0
    with open(frags, "w") as out:
        for k, v in seqs.items():
            s = "".join(v)
            for i in range(0, len(s) - 1019, 1020):
                out.write(f">{k}_{i}\n{s[i:i + 1020]}\n")
                n += 1
    res = subprocess.run([blastn, "-query", frags, "-subject", ref, "-task", "blastn", "-xdrop_gap_final", "150",
                          "-penalty", "-1", "-reward", "1", "-dust", "no", "-max_target_seqs", "1", "-max_hsps", "1",
                          "-outfmt", "6 qseqid pident length gaps"], capture_output=True, text=True, check=True).stdout
    shutil.rmtree(tmp)
    best = {}
    for line in res.splitlines():
        f = line.split("\t")
        if f[0] not in best:
            best[f[0]] = (float(f[1]), int(f[2]) - int(f[3]))
    ok = [p for p, a in best.values() if p >= 30 and a >= 0.7 * 1020]
    return (sum(ok) / len(ok), len(ok) / n, n) if ok else (None, 0.0, n)


def skani_hits(skani_tsv, ref_meta):
    meta = {r["ref_file"]: r for r in read_tsv(ref_meta)}
    hits = collections.defaultdict(list)
    for r in read_tsv(skani_tsv):
        m = meta[pathlib.Path(r["Ref_file"]).name]
        hits[bin_key(r["Query_file"])].append({"ani": float(r["ANI"]), "afq": float(r["Align_fraction_query"]),
                                               "afr": float(r["Align_fraction_ref"]), **m})
    for v in hits.values():
        v.sort(key=lambda d: -d["ani"])
    return hits


def cmd_anib(skani_tsv, ref_meta, ref_dir, bins_list, blastn, threads, settings, tmp, out_tsv):
    s = json.loads(settings)
    refs = read_tsv(ref_meta)
    paths = {bin_key(p): p for p in open(bins_list).read().split()}
    jobs = []
    for k, hits in sorted(skani_hits(skani_tsv, ref_meta).items()):
        if hits[0]["ani"] < s["flag_ani"]:
            continue
        best = hits[0]
        for r in refs:
            if r["genus"] == best["genus"]:
                level = "species" if r["species"] == best["species"] else "genus"
                jobs.append((k, r["refseq_accession"], r["genus"], r["species"], level))
    print("flagged bins:", len({j[0] for j in jobs}), "ANIb jobs:", len(jobs))

    def run(job):
        k, acc = job[0], job[1]
        return job + anib(paths[k], os.path.join(ref_dir, f"{acc}.fna"), blastn, os.path.join(tmp, f"{k}__{acc}"))

    with ThreadPoolExecutor(max_workers=int(threads)) as pool:
        results = list(pool.map(run, jobs))
    with open(out_tsv, "w") as out:
        out.write("bin_id\trefseq_accession\tgenus\tspecies\tlevel\tani\taligned_fraction\tfragments\n")
        for k, acc, genus, species, level, ani, af, n in results:
            out.write(f"{k}\t{acc}\t{genus}\t{species}\t{level}\t{'NA' if ani is None else f'{ani:.3f}'}"
                      f"\t{af:.4f}\t{n}\n")


def role_class(role):
    if role == "NOT_SOURCED":
        return "NOT_SOURCED"
    return "pathogen" if role.startswith("pathogen") else "other"


def cmd_table(selected_tsv, skani_tsv, ref_meta, anib_tsv, settings, out_tsv):
    s = json.loads(settings)
    flag_ani, species_ani = s["flag_ani"], s["species_ani"]
    skani = skani_hits(skani_tsv, ref_meta)
    anibs = collections.defaultdict(dict)
    for r in read_tsv(anib_tsv):
        anibs[r["bin_id"]][r["refseq_accession"]] = {
            "ani": None if r["ani"] == "NA" else float(r["ani"]), "af": float(r["aligned_fraction"]),
            "frags": int(r["fragments"]), "level": r["level"], "genus": r["genus"], "species": r["species"]}
    rows = []
    for b in read_tsv(selected_tsv):
        k = f'{b["run_accession"]}__{b["bin"]}'
        o = {c: "" for c in COLS}
        o.update({c: b.get(c, "") for c in BIN_COLS})
        hits = skani.get(k, [])
        ge = [h for h in hits if h["ani"] >= flag_ani]
        o["skani_n_refs_reported"] = len(hits)
        o["skani_flag_ge88"] = "yes" if ge else "no"
        o["skani_refs_ge88"] = ";".join(f'{h["genus"]} {h["species"]}={h["ani"]:.2f}' for h in ge)
        if hits:
            h = hits[0]
            o.update(skani_best_accession=h["refseq_accession"], skani_best_genus=h["genus"],
                     skani_best_species=h["species"], skani_best_pathovar=h["pathovar"],
                     skani_best_ani=f'{h["ani"]:.2f}', skani_best_af_query=f'{h["afq"]:.2f}',
                     skani_best_af_ref=f'{h["afr"]:.2f}', skani_best_reported_plant_role=h["reported_plant_role"],
                     skani_best_role_class=role_class(h["reported_plant_role"]),
                     species_level_match_ge95="yes" if h["ani"] >= species_ani else "no")
        a = anibs.get(k)
        if a:
            sp = [v | {"acc": acc} for acc, v in a.items() if v["level"] == "species"]
            if sp:
                x = sp[0]
                o.update(anib_species_accession=x["acc"],
                         anib_species_ani="NA" if x["ani"] is None else f'{x["ani"]:.2f}',
                         anib_species_af=f'{x["af"]:.4f}', anib_species_frags=x["frags"])
                if x["ani"] is not None and o["skani_best_accession"] == x["acc"]:
                    o["anib_skani_offset_species"] = f'{float(o["skani_best_ani"]) - x["ani"]:+.2f}'
            cand = [v | {"acc": acc} for acc, v in a.items() if v["ani"] is not None]
            if cand:
                g = max(cand, key=lambda d: d["ani"])
                o.update(anib_best_in_genus_accession=g["acc"], anib_best_in_genus_species=f'{g["genus"]} {g["species"]}',
                         anib_best_in_genus_ani=f'{g["ani"]:.2f}', anib_best_in_genus_af=f'{g["af"]:.4f}',
                         anib_genus_refs_compared=len(a),
                         anib_confirms_ge95="yes" if g["ani"] >= species_ani else "no")
        rows.append(o)
    rows.sort(key=lambda r: (HOST_ORDER.index(r["host"]), r["sample_id"], r["run_accession"],
                             int(r["bin"].split(".")[1])))
    write_tsv(out_tsv, rows, COLS)
    print("rows:", len(rows))
    print("flagged:", sum(r["skani_flag_ge88"] == "yes" for r in rows))
    print("skani >= species:", sum(r["species_level_match_ge95"] == "yes" for r in rows))
    print("anib >= species:", sum(r["anib_confirms_ge95"] == "yes" for r in rows))


if __name__ == "__main__":
    {"refs": cmd_refs, "bins": cmd_bins, "anib": cmd_anib, "table": cmd_table}[sys.argv[1]](*sys.argv[2:])
