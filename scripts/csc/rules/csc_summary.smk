"""CSC route: per-sample summary.tsv = the workflow's summary (rule public_bats_summary, written as summary_base.tsv)
plus the CSC columns: MetaBAT2 version and settings (from its log), bins per binner, refinement methods used and the no_bins flag (rule csc_binning_status), Kraken2 contig label renamed `host (eukaryote)` (Kraken2 Standard-16 holds no bat genome, so it
cannot tell bat from human), the host genome of the sample (study and NCBI names, accessions, closeness), the host
removal counts (bat nuclear, bat mitochondrial, human nuclear, human mitochondrial; csc_host.enabled only), and the
3.5 Gbp floor on the cleaned and on the host-free bases.
"""
import csv

CSC_FLOOR = CSC_HOST.get("floor_bases", 3500000000)
CSC_SHEET = {r["sample"]: r for r in csv.DictReader(open("config/csc/samples.tsv"), delimiter="\t")}


rule csc_binning_status:
    """One status line per binner (MetaBAT2, MaxBin2, CONCOCT): bins_found (can be 0), bins of a size metaWRAP accepts
    (50 kb - 20 Mb, the rule of workflow/scripts/binning_refinement.sh) and whether the set went into the refinement.
    A binner that finished with 0 bins is `finished`, one not run because no contig reached the binning length is
    `no contigs of binning length` (0 bins); a binner that crashed never gets here, because its rule failed
    (MaxBin2's rule only tolerates its own "no bins" messages, MetaBAT2 and CONCOCT fail on any non-zero exit)."""
    input:
        metabat2=f"{PBS}/bins/metabat2",
        maxbin2=f"{PBS}/bins/maxbin2",
        concoct=f"{PBS}/bins/concoct",
    output:
        f"{PBS}/bins/binners_status.tsv",
    wildcard_constraints:
        run=PB_RUN,
    run:
        sets = (("metabat2", input.metabat2, ".fa"), ("maxbin2", input.maxbin2, ".fasta"),
                ("concoct", os.path.join(input.concoct, "bins"), ".fa"))
        with open(output[0], "w") as out:
            out.write("method\tbins_found\tbins_50kb_20mb\tused_in_refinement\tstatus\n")
            for name, d, ext in sets:
                files = [os.path.join(d, f) for f in os.listdir(d) if f.endswith(ext)] if os.path.isdir(d) else []
                ok = sum(50000 < os.path.getsize(f) < 20000000 for f in files)
                st = 'no contigs of binning length' if os.path.exists(os.path.join(d.removesuffix('/bins'), 'no_contigs.txt')) else 'finished'
                out.write(f"{name}\t{len(files)}\t{ok}\t{'yes' if ok else 'no'}\t{st}\n")


use rule public_bats_summary as public_bats_summary_base with:
    output:
        f"{PBS}/summary_base.tsv",


rule csc_public_bats_summary:
    input:
        base=rules.public_bats_summary_base.output[0],
        counts=f"{PBS}/host_removal_counts.tsv" if CSC_HOST["enabled"] else [],
        binners=rules.csc_binning_status.output[0],
    output:
        f"{PBS}/summary.tsv",
    wildcard_constraints:
        run=PB_RUN,
    params:
        bench=f"{BENCH}/{PB_NAME}/{{run}}.host_removal.tsv",
        metabat2_log=f"{LOGS}/{PB_NAME}/{{run}}.metabat2.log",
        depth_log=f"{LOGS}/{PB_NAME}/{{run}}.binning_depth.log",
    run:
        with open(input.base) as handle:
            row = next(csv.DictReader(handle, delimiter="\t"))
        ren = {"eukaryotic_contigs": "host_eukaryote_contigs", "eukaryotic_bp": "host_eukaryote_bp",
               "eukaryotic_contigs_pct": "host_eukaryote_contigs_pct", "eukaryotic_bp_pct": "host_eukaryote_bp_pct"}
        row = {ren.get(k, k): v for k, v in row.items()}
        sheet = CSC_SHEET.get(wildcards.run, {})
        h = CSC_HOST.get("samples", {}).get(wildcards.run, {})
        row.update(species_in_study=sheet.get("species", ""), ncbi_species=sheet.get("ncbi_species", ""),
                   batch=sheet.get("batch", ""), study=sheet.get("study", ""))
        with open(input.binners) as handle:
            st = {r["method"]: r for r in csv.DictReader(handle, delimiter="\t")}
        for m in ("metabat2", "maxbin2", "concoct"):
            row[f"bins_{m}"] = int(st[m]["bins_found"])
        row["refinement_methods_used"] = sum(st[m]["used_in_refinement"] == "yes" for m in st)
        # no_bins = no refined bin (bins = 0), as in the zero-contig case; the reason from the binner status
        # (metaWRAP 1.3.0 cannot refine a single bin set, workflow/scripts/binning_refinement.sh).
        used = [m for m in st if st[m]["used_in_refinement"] == "yes"]
        row["no_bins"] = "yes" if int(row["bins"]) == 0 else "no"
        row["no_bins_reason"] = ("" if int(row["bins"]) else
                                 "no contigs of binning length" if any(st[m]["status"] != "finished" for m in st) else
                                 "no binner bin of 50 kb - 20 Mb" if not used else
                                 f"one bin set only ({used[0]}), not refined" if len(used) == 1 else
                                 "no bin passed the metaWRAP CheckM filter")
        # MetaBAT2 version and settings as the tools print them (first line of their logs), e.g.
        # "MetaBAT 2 (2.17 (Bioconda)) using minContig 1500, minCV 1.0, ..., minClsSize 200000. with random seed=1"
        import re
        mb = open(params.metabat2_log).read(4000) if os.path.exists(params.metabat2_log) else ""
        m = re.search(r"MetaBAT 2 \((.*?)\) using (.*?)(?: with random seed|\n|$)", mb)
        row["metabat2_version"] = m.group(1) if m else "unknown"
        row["metabat2_settings"] = m.group(2).strip(" .") if m else "unknown"
        dp = open(params.depth_log).read(4000) if os.path.exists(params.depth_log) else ""
        m = re.search(r"jgi_summarize_bam_contig_depths (\S+(?: \([^)]*\))?)", dp)
        row["jgi_summarize_version"] = m.group(1) if m else "unknown"
        cleaned = int(row["bases_kept"])
        row["bases_cleaned"] = cleaned
        row["below_floor_cleaned"] = "yes" if cleaned < CSC_FLOOR else "no"
        if input.counts:
            with open(input.counts) as handle:
                c = {k: int(v) for k, v in next(csv.DictReader(handle, delimiter="\t")).items()}
            n = c["reads_in"]
            row.update(host_removal="yes", host_index=h.get("index", ""), bat_genome=h.get("index", ""),
                       bat_genome_closeness=h.get("closeness", ""), bat_mito=h.get("mito", ""),
                       bat_mito_closeness=h.get("mito_closeness", ""),
                       human_genome=CSC_HOST["human"]["genome"], human_mito=CSC_HOST["human"]["mito"],
                       reads_in=n)
            for g, name in (("bat_nuc", "bat_nuclear"), ("bat_mt", "bat_mito"), ("human_nuc", "human_nuclear"),
                            ("human_mt", "human_mito")):
                row[f"reads_{name}"] = c[f"reads_{g}"]
                row[f"reads_{name}_pct"] = round(100 * c[f"reads_{g}"] / n, 3)
            for g, name in (("bat_nuc", "bat_nuclear"), ("bat_mt", "bat_mito"), ("human_nuc", "human_nuclear"),
                            ("human_mt", "human_mito")):
                row[f"reads_{name}_mapq{CSC_HOST['min_mapq']}"] = c[f"reads_{g}_mapq{CSC_HOST['min_mapq']}"]
            if c["reads_unknown_reference"]:
                raise ValueError(f"{input.counts}: reads on a reference without a known group prefix")
            removed = n - c["reads_hostfree"]
            row.update(reads_unaligned_mate_removed=c["reads_unaligned_mate"], reads_removed=removed,
                       reads_removed_pct=round(100 * removed / n, 3), reads_hostfree=c["reads_hostfree"],
                       bases_hostfree=c["bases_hostfree"],
                       below_floor_hostfree="yes" if c["bases_hostfree"] < CSC_FLOOR else "no")
            if n != 2 * int(row["read_pairs_kept"]):
                raise ValueError(f"{input.counts}: {n} reads mapped, fastp kept {row['read_pairs_kept']} pairs")
            row["mapped_reads_pct_of_hostfree"] = round(
                float(row["mapped_reads_pct"]) * n / max(c["reads_hostfree"], 1), 2)
            if os.path.exists(params.bench):
                with open(params.bench) as handle:
                    b = next(csv.DictReader(handle, delimiter="\t"))
                rss = float(b["max_rss"]) if b["max_rss"] not in ("", "NA", "-") else 0.0
                row["host_removal_s"], row["host_removal_max_rss_mb"] = round(float(b["s"])), round(rss)
                row["wall_h"] = round(float(row["wall_h"]) + float(b["s"]) / 3600, 2)
                row["peak_rss_gb"] = max(float(row["peak_rss_gb"]), round(rss / 1024, 2))
        else:
            row.update(host_removal="no", bases_hostfree="", below_floor_hostfree="")
        with open(output[0], "w") as out:
            out.write("\t".join(row) + "\n" + "\t".join(str(v) for v in row.values()) + "\n")


ruleorder: csc_public_bats_summary > public_bats_summary
