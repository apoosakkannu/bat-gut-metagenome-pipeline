"""ANIb of the flagged Erwinia and Pantoea bins against the Erwinia amylovora and Pantoea ananatis
references of config/plant_pathogen_taxa.tsv.

The `plant_taxa_screen` run measured ANIb only within each bin's own best-matching genus, so the
Erwinia-vs-P. ananatis and Pantoea-vs-E. amylovora cells do not exist. This script fills the full
grid. The ANIb implementation is imported unchanged from workflow/scripts/plant_taxa_screen.py, so
the 11 cells the earlier run already measured are recomputed here and compared with it as a
regression check. Nothing of the earlier run is overwritten.

Usage:
  python -I erwinia_pantoea_anib.py <screen tsv> <ref meta> <ref dir> <bins list> <repo root>
                                    <blastn> <threads> <tmp dir> <out tsv> <check tsv>
"""
import csv
import importlib.util
import os
import pathlib
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("plant_taxa_screen", HERE / "plant_taxa_screen.py")
pts = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pts)

TARGETS = [("GCF_043228865.1", "Erwinia", "amylovora"), ("GCF_000233595.1", "Pantoea", "ananatis")]


def read_tsv(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main(screen_tsv, ref_meta, ref_dir, bins_list, repo, blastn, threads, tmp, out_tsv, check_tsv):
    screen = {f"{r['run_accession']}__{r['bin']}": r for r in read_tsv(screen_tsv)
              if r["skani_flag_ge88"] == "yes" and r["skani_best_genus"] in ("Erwinia", "Pantoea")}
    paths = {pts.bin_key(p): os.path.join(repo, p) for p in open(bins_list).read().split()}
    jobs = [(k, acc, genus, species) for k in sorted(screen) for acc, genus, species in TARGETS]
    print(f"bins: {len(screen)}  ANIb jobs: {len(jobs)}", flush=True)

    def run(job):
        k, acc = job[0], job[1]
        return job + pts.anib(paths[k], os.path.join(ref_dir, f"{acc}.fna"), blastn,
                              os.path.join(tmp, f"{k}__{acc}"))

    with ThreadPoolExecutor(max_workers=int(threads)) as pool:
        results = list(pool.map(run, jobs))

    cols = ["bin_id", "run_accession", "sample_id", "host", "bin", "screen_genus", "screen_species",
            "skani_best_ani", "anib_species_ani", "reference_accession", "reference_genus",
            "reference_species", "same_genus_as_screen", "anib_ani", "anib_aligned_fraction",
            "anib_fragments"]
    with open(out_tsv, "w", newline="") as handle:
        out = csv.DictWriter(handle, cols, delimiter="\t", lineterminator="\n")
        out.writeheader()
        for k, acc, genus, species, ani, af, n in results:
            s = screen[k]
            out.writerow({"bin_id": k, "run_accession": s["run_accession"], "sample_id": s["sample_id"],
                          "host": s["host"], "bin": s["bin"], "screen_genus": s["skani_best_genus"],
                          "screen_species": s["skani_best_species"], "skani_best_ani": s["skani_best_ani"],
                          "anib_species_ani": s["anib_species_ani"], "reference_accession": acc,
                          "reference_genus": genus, "reference_species": species,
                          "same_genus_as_screen": "yes" if genus == s["skani_best_genus"] else "no",
                          "anib_ani": "NA" if ani is None else f"{ani:.3f}",
                          "anib_aligned_fraction": f"{af:.4f}", "anib_fragments": n})

    prev = {(r["bin_id"], r["refseq_accession"]): r
            for r in read_tsv(os.path.join(repo, "results/plant_taxa_screen/anib.tsv"))}
    with open(check_tsv, "w", newline="") as handle:
        chk = csv.DictWriter(handle, ["bin_id", "reference_accession", "previous_ani", "new_ani",
                                      "previous_aligned_fraction", "new_aligned_fraction", "identical"],
                             delimiter="\t", lineterminator="\n")
        chk.writeheader()
        same = total = 0
        for k, acc, _g, _s, ani, af, _n in results:
            p = prev.get((k, acc))
            if p is None:
                continue
            new = "NA" if ani is None else f"{ani:.3f}"
            ok = p["ani"] == new and p["aligned_fraction"] == f"{af:.4f}"
            same += ok
            total += 1
            chk.writerow({"bin_id": k, "reference_accession": acc, "previous_ani": p["ani"],
                          "new_ani": new, "previous_aligned_fraction": p["aligned_fraction"],
                          "new_aligned_fraction": f"{af:.4f}", "identical": "yes" if ok else "no"})
    print(f"regression check: {same} of {total} previously measured cells identical", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
