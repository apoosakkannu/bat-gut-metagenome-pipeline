"""Public bat diet metagenomes: per sample, SRA download -> Stage 2 fastp -> MEGAHIT -> Kraken2 host labels -> Stage 3m bins.

Samples come from config `public_bats.samples` (docs/bat_diet_selection.tsv: 13 fruit/nectar test samples and 10
insect-eater controls). The `run` wildcard of these rules is the sample name (e.g. RAE_8), not an SRA run.

- Download: every SRA run of the sample with prefetch (vdb-validate on the .sra), then fasterq-dump --stdout
  --split-spot (temporary folder must have `tmp_factor` x the .sra size free) streamed through
  scripts/split_interleaved.awk straight into compressed R1/R2, so no uncompressed FASTQ is written. Mate names are
  checked pair by pair; read pairs are checked against the SRA spot count in config and recounted in both compressed
  files; runs of one sample are concatenated in config order. No ENA. A download refuses to start below `min_free_gb`.
- Quality filtering: the Stage 2b `fastp` rule (same options, from `sample_path.fastp`).
- Assembly: MEGAHIT 1.2.9 with the metagenome preset of `megahit_preset`, on the quality-filtered reads. No host removal.
- Reads mapped back with bowtie2 (as Stage 3c) for the contig depths the binners need.
- Kraken2 on every contig (Stage 3d index); contigs under Eukaryota are labelled host in contig_labels.tsv.gz so later
  screens can exclude them. Nothing is removed.
- Binning: the Stage 3m rules (metaWRAP settings of `binning`: contigs >= 1,500 bp, -c 50 -x 10, CheckM2).
- Raw and quality-filtered reads and the BAM are temp(): deleted once the sample is assembled, mapped and binned.

Target: `public_bats` (summary.tsv per sample plus the combined table).
"""

PB = config["public_bats"]
PB_ROWS = {s["sample"]: s for s in PB["samples"]}
if len(PB_ROWS) != len(PB["samples"]):
    raise WorkflowError("public_bats.samples: duplicate sample names")
_pb_unknown = set(PB["run_samples"]) - set(PB_ROWS)
if _pb_unknown:
    raise WorkflowError(f"public_bats.run_samples not in public_bats.samples: {sorted(_pb_unknown)}")
PB_SAMPLES = PB["run_samples"] or list(PB_ROWS)
PBW = PB["work_dir"].rstrip("/")
# Results, logs and benchmarks folder name (results/<name>); a second config can point a new sample set elsewhere.
PB_NAME = PB.get("results_name", "public_bats")
PBR = f"{RESULTS}/{PB_NAME}"
PBS = f"{PBR}/{{run}}"
PB_RUN = "|".join(sorted(PB_ROWS, key=len, reverse=True))


def pb_reads(stage, mate):
    return f"{PBW}/{stage}/{{run}}/{{run}}_{mate}.fastq.gz"


rule public_bats_download:
    """prefetch + vdb-validate + fasterq-dump of every run of the sample, merged into one pair of FASTQ files."""
    output:
        r1=temp(pb_reads("raw", 1)),
        r2=temp(pb_reads("raw", 2)),
        record=f"{PBS}/download.tsv",
    wildcard_constraints:
        run=PB_RUN,
    params:
        runs=lambda wc: " ".join(PB_ROWS[wc.run]["runs"]),
        pairs=lambda wc: PB_ROWS[wc.run]["read_pairs"],
        scratch=f"{PBW}/sra/{{run}}",
        min_free_gb=PB["min_free_gb"],
        tmp_factor=PB["tmp_factor"],
        split=workflow.source_path("../scripts/split_interleaved.awk"),
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.download.log",
    benchmark:
        f"{BENCH}/{PB_NAME}/{{run}}.download.tsv"
    threads: PB["threads"]
    resources:
        download_slots=1,
    conda:
        "../../envs/download.yaml"
    shell:
        "(set -euo pipefail; W={params.scratch}; rm -rf $W; mkdir -p $W/tmp $(dirname {output.r1}); "
        "trap 'rm -rf $W' EXIT; : > {output.r1}.part; : > {output.r2}.part; total=0; "
        "printf 'sample\\trun\\tsra_file\\tsra_bytes\\tvdb_validate\\ttmp_free_gb\\ttmp_need_gb\\tread_pairs\\t"
        "quality_symbols\\tprefetch_s\\tfasterq_dump_s\\tsra_toolkit\\n' > {output.record}.part; "
        "for acc in {params.runs}; do "
        "  free=$(df -BG --output=avail $W | tail -1 | tr -dc 0-9); "
        "  [ $free -ge {params.min_free_gb} ] || {{ echo \"$acc: $free GB free at $W, need {params.min_free_gb}\"; exit 1; }}; "
        "  t0=$(date +%s); prefetch --max-size u --verify yes --output-directory $W $acc; "
        "  sra=$(ls $W/$acc/$acc.sra* | head -1); vdb-validate $sra; t1=$(date +%s); "
        "  bytes=$(stat -c %s $sra); need=$(( (bytes * {params.tmp_factor} + 999999999) / 1000000000 )); "
        "  tfree=$(df -BG --output=avail $W/tmp | tail -1 | tr -dc 0-9); "
        "  [ $tfree -ge $need ] || {{ echo \"$acc: $tfree GB free in $W/tmp, need $need ({params.tmp_factor} x .sra)\"; exit 1; }}; "
        "  fasterq-dump -Z --split-spot --threads {threads} --temp $W/tmp $sra "
        "  | awk -v r1={output.r1}.part -v r2={output.r2}.part -v threads={threads} -v stats=$W/stats.tsv -f {params.split}; "
        "  t2=$(date +%s); read n1 q < $W/stats.tsv; "
        # SRA Lite carries one constant quality value; Stage 2 fastp needs the original qualities.
        "  [ $q -gt 2 ] || {{ echo \"$acc: $q quality symbols (SRA Lite?)\"; exit 1; }}; "
        "  rm -rf $W/$acc $W/stats.tsv; total=$((total + n1)); "
        "  printf '%s\\t%s\\t%s\\t%s\\tok\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' {wildcards.run} $acc $(basename $sra) $bytes "
        "    $tfree $need $n1 $q $((t1 - t0)) $((t2 - t1)) $(prefetch --version | awk 'NF{{v=$NF}} END{{print v}}') >> {output.record}.part; "
        "done; "
        "[ $total -eq {params.pairs} ] || {{ echo \"{wildcards.run}: $total read pairs, SRA metadata {params.pairs}\"; exit 1; }}; "
        "for f in {output.r1}.part {output.r2}.part; do c=$(( $(pigz -dc $f | wc -l) / 4 )); "
        "  [ $c -eq $total ] || {{ echo \"$f holds $c reads, the stream had $total\"; exit 1; }}; done; "
        "mv {output.r1}.part {output.r1}; mv {output.r2}.part {output.r2}; mv {output.record}.part {output.record}) > {log} 2>&1"


use rule fastp as public_bats_fastp with:
    input:
        r1=pb_reads("raw", 1),
        r2=pb_reads("raw", 2),
    output:
        r1=temp(pb_reads("trimmed", 1)),
        r2=temp(pb_reads("trimmed", 2)),
        json=f"{PBS}/fastp.json",
        html=f"{PBS}/fastp.html",
    wildcard_constraints:
        run=PB_RUN,
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.fastp.log",
    benchmark:
        f"{BENCH}/{PB_NAME}/{{run}}.fastp.tsv"
    threads: PB["threads"]


rule public_bats_megahit:
    """MEGAHIT on the quality-filtered reads (metagenome preset); only the final contigs are kept.

    An interrupted run (container restart) leaves its work folder with options.json + checkpoints.txt; the rerun then
    resumes it with `megahit --continue` (same options, finished k-mer steps skipped) instead of starting over.
    """
    input:
        r1=pb_reads("trimmed", 1),
        r2=pb_reads("trimmed", 2),
    output:
        contigs=f"{PBS}/{{run}}.contigs.fa",
        log=f"{PBS}/megahit.log",
    wildcard_constraints:
        run=PB_RUN,
    params:
        dir=f"{PBW}/megahit/{{run}}",
        preset=PB["megahit_preset"],
        mem=PB["megahit_memory"],
        min_len=PB["min_contig_length"],
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.megahit.log",
    benchmark:
        f"{BENCH}/{PB_NAME}/{{run}}.megahit.tsv"
    threads: PB["threads"]
    resources:
        mem_mb=PB["megahit_mem_mb"],
    conda:
        "../../envs/megahit.yaml"
    shell:
        "(set -e; mkdir -p $(dirname {params.dir}); "
        "if [ -s {params.dir}/options.json ] && [ -s {params.dir}/checkpoints.txt ]; then "
        "echo \"resuming {params.dir}: $(wc -l < {params.dir}/checkpoints.txt) checkpoints\"; "
        "megahit --continue -o {params.dir}; else rm -rf {params.dir}; "
        "megahit -1 {input.r1} -2 {input.r2} --presets {params.preset} -t {threads} -m {params.mem} "
        "--min-contig-len {params.min_len} -o {params.dir} --out-prefix {wildcards.run}; fi; "
        "cp {params.dir}/{wildcards.run}.log {output.log}; mv {params.dir}/{wildcards.run}.contigs.fa {output.contigs}; "
        "rm -rf {params.dir}) > {log} 2>&1"


rule public_bats_map:
    """Quality-filtered reads back onto the contigs (as Stage 3c): sorted, indexed BAM for the binners."""
    input:
        r1=pb_reads("trimmed", 1),
        r2=pb_reads("trimmed", 2),
        contigs=rules.public_bats_megahit.output.contigs,
        samtools=ancient(f"{RESULTS}/conda_envs/samtools.path"),
    output:
        bam=temp(f"{PBW}/map/{{run}}/{{run}}.bam"),
        bai=temp(f"{PBW}/map/{{run}}/{{run}}.bam.bai"),
        coverage=f"{PBS}/coverage.tsv.gz",
        flagstat=f"{PBS}/flagstat.txt",
    wildcard_constraints:
        run=PB_RUN,
    params:
        idx=f"{PBW}/map/{{run}}/idx",
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.map.log",
    benchmark:
        f"{BENCH}/{PB_NAME}/{{run}}.map.tsv"
    threads: PB["threads"]
    conda:
        "../../envs/bowtie2.yaml"
    shell:
        "(set -eo pipefail; S=$(cat {input.samtools})/bin/samtools; "
        "bowtie2-build --threads {threads} {input.contigs} {params.idx} > /dev/null; "
        "bowtie2 -p {threads} -x {params.idx} -1 {input.r1} -2 {input.r2} --no-unal "
        "| $S sort -@ {threads} -m 1G -T {output.bam}.sort -o {output.bam} -; "
        "$S index {output.bam}; $S coverage {output.bam} | gzip -n > {output.coverage}; "
        "$S flagstat -@ {threads} {output.bam} > {output.flagstat}; rm -f {params.idx}*.bt2) > {log} 2>&1"


rule public_bats_kraken2:
    """Kraken2 per contig (the Stage 3d index, all contigs)."""
    input:
        rules.public_bats_megahit.output.contigs,
    output:
        report=f"{PBS}/kraken2/report.txt",
        contigs=f"{PBS}/kraken2/contigs.tsv.gz",
    wildcard_constraints:
        run=PB_RUN,
    params:
        db=RP["kraken2_db"],
        confidence=PB["kraken2_confidence"],
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.kraken2.log",
    benchmark:
        f"{BENCH}/{PB_NAME}/{{run}}.kraken2.tsv"
    threads: PB["threads"]
    resources:
        mem_mb=RP["kraken2_mem_mb"],
    conda:
        "../../envs/kraken2.yaml"
    shell:
        "(set -eo pipefail; kraken2 --db {params.db} --threads {threads} --memory-mapping --confidence {params.confidence} "
        "--report {output.report} {input} | gzip -n > {output.contigs}) 2> {log}"


rule public_bats_host_labels:
    """One row per contig: length, Kraken2 taxon and a host label (taxon under Eukaryota). Nothing is removed."""
    input:
        report=rules.public_bats_kraken2.output.report,
        contigs=rules.public_bats_kraken2.output.contigs,
    output:
        f"{PBS}/contig_labels.tsv.gz",
    wildcard_constraints:
        run=PB_RUN,
    params:
        euk=PB["eukaryota_taxid"],
    run:
        import gzip

        euk, inside, depth, reported = set(), False, None, 0
        with open(input.report) as handle:
            for line in handle:
                f = line.rstrip("\n").split("\t")
                name = f[5]
                if f[4] in ("0", "1"):  # unclassified + root = every contig
                    reported += int(f[1])
                level = len(name) - len(name.lstrip(" "))
                if inside and level <= depth:
                    inside = False
                if int(f[4]) == params.euk:
                    inside, depth = True, level
                if inside:
                    euk.add(f[4])
        rows = 0
        with gzip.open(input.contigs, "rt") as src, gzip.open(output[0], "wt") as out:
            out.write("contig\tlength\tkraken2_taxid\thost_eukaryotic\n")
            for line in src:
                status, contig, taxid, length = line.split("\t")[:4]
                out.write(f"{contig}\t{length}\t{taxid}\t{'yes' if taxid in euk else 'no'}\n")
                rows += 1
        if rows != reported:
            raise ValueError(f"{input.contigs}: {rows} contigs, the Kraken2 report counts {reported}")


# Stage 3m binning, same rules and settings; inputs and outputs per public bat sample.
use rule binning_depth as public_bats_binning_depth with:
    input:
        bam=rules.public_bats_map.output.bam,
    output:
        f"{PBS}/bins/depth.txt",
    wildcard_constraints:
        run=PB_RUN,
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.binning_depth.log",
    benchmark:
        f"{BENCH}/{PB_NAME}/{{run}}.binning_depth.tsv"


use rule binning_contigs as public_bats_binning_contigs with:
    input:
        contigs=rules.public_bats_megahit.output.contigs,
        depth=rules.public_bats_binning_depth.output[0],
    output:
        contigs=temp(f"{PBS}/bins/contigs.fa"),
        abund=temp(f"{PBS}/bins/maxbin2_abund.txt"),
    wildcard_constraints:
        run=PB_RUN,
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.binning_contigs.log",
    benchmark:
        f"{BENCH}/{PB_NAME}/{{run}}.binning_contigs.tsv"


use rule binning_metabat2 as public_bats_binning_metabat2 with:
    input:
        contigs=rules.public_bats_binning_contigs.output.contigs,
        depth=rules.public_bats_binning_depth.output[0],
    output:
        directory(f"{PBS}/bins/metabat2"),
    wildcard_constraints:
        run=PB_RUN,
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.metabat2.log",
    benchmark:
        f"{BENCH}/{PB_NAME}/{{run}}.metabat2.tsv"


use rule binning_maxbin2 as public_bats_binning_maxbin2 with:
    input:
        contigs=rules.public_bats_binning_contigs.output.contigs,
        abund=rules.public_bats_binning_contigs.output.abund,
    output:
        directory(f"{PBS}/bins/maxbin2"),
    wildcard_constraints:
        run=PB_RUN,
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.maxbin2.log",
    benchmark:
        f"{BENCH}/{PB_NAME}/{{run}}.maxbin2.tsv"


use rule binning_concoct as public_bats_binning_concoct with:
    input:
        contigs=rules.public_bats_binning_contigs.output.contigs,
        bam=rules.public_bats_map.output.bam,
        bai=rules.public_bats_map.output.bai,
    output:
        directory(f"{PBS}/bins/concoct"),
    wildcard_constraints:
        run=PB_RUN,
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.concoct.log",
    benchmark:
        f"{BENCH}/{PB_NAME}/{{run}}.concoct.tsv"


use rule binning_refinement as public_bats_binning_refinement with:
    input:
        a=rules.public_bats_binning_metabat2.output[0],
        b=rules.public_bats_binning_maxbin2.output[0],
        c=rules.public_bats_binning_concoct.output[0],
    output:
        bins=directory(f"{PBS}/bins/refined_bins"),
        stats=f"{PBS}/bins/refined_bins.checkm1.tsv",
    wildcard_constraints:
        run=PB_RUN,
    params:
        work=f"{PBW}/metawrap/{{run}}",
        checkm_data=BIN["checkm1_data"],
        completeness=BIN["min_completeness"],
        contamination=BIN["max_contamination"],
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.metawrap.log",
    benchmark:
        f"{BENCH}/{PB_NAME}/{{run}}.metawrap.tsv"


use rule binning_checkm2 as public_bats_binning_checkm2 with:
    input:
        rules.public_bats_binning_refinement.output.bins,
    output:
        f"{PBS}/bins/refined_bins.checkm2.tsv",
    wildcard_constraints:
        run=PB_RUN,
    params:
        db=BIN["checkm2_db"],
        work=f"{PBW}/checkm2/{{run}}",
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.checkm2.log",
    benchmark:
        f"{BENCH}/{PB_NAME}/{{run}}.checkm2.tsv"


PB_STEPS = ["download", "fastp", "megahit", "map", "kraken2", "binning_depth", "binning_contigs", "metabat2",
            "maxbin2", "concoct", "metawrap", "checkm2"]


rule public_bats_summary:
    """One row per sample: reads, assembly, host labels, bins by CheckM2 quality tier, wall time and peak memory."""
    input:
        download=rules.public_bats_download.output.record,
        fastp=rules.public_bats_fastp.output.json,
        contigs=rules.public_bats_megahit.output.contigs,
        labels=rules.public_bats_host_labels.output[0],
        flagstat=rules.public_bats_map.output.flagstat,
        checkm2=rules.public_bats_binning_checkm2.output[0],
    output:
        f"{PBS}/summary.tsv",
    wildcard_constraints:
        run=PB_RUN,
    params:
        bench=lambda wc: {s: f"{BENCH}/{PB_NAME}/{wc.run}.{s}.tsv" for s in PB_STEPS},
        high=BIN["quality"]["high"],
        medium=BIN["quality"]["medium"],
    run:
        import csv
        import gzip
        import json

        row = {"sample": wildcards.run, "group": PB_ROWS[wildcards.run]["group"],
               "runs": ",".join(PB_ROWS[wildcards.run]["runs"])}
        with open(input.download) as handle:
            dl = list(csv.DictReader(handle, delimiter="\t"))
        row["sra_bytes"] = sum(int(r["sra_bytes"]) for r in dl)
        with open(input.fastp) as handle:
            fp = json.load(handle)["summary"]
        row["read_pairs_raw"] = fp["before_filtering"]["total_reads"] // 2
        row["read_pairs_kept"] = fp["after_filtering"]["total_reads"] // 2
        row["reads_kept_pct"] = round(100 * fp["after_filtering"]["total_reads"] / fp["before_filtering"]["total_reads"], 2)
        row["bases_raw"] = fp["before_filtering"]["total_bases"]
        row["bases_kept"] = fp["after_filtering"]["total_bases"]
        lengths = []
        with open(input.contigs) as handle:
            for line in handle:
                if line.startswith(">"):
                    lengths.append(0)
                else:
                    lengths[-1] += len(line.strip())
        lengths.sort(reverse=True)
        total, acc, n50 = sum(lengths), 0, 0
        for n in lengths:
            acc += n
            if acc * 2 >= total:
                n50 = n
                break
        row.update(contigs=len(lengths), total_bp=total, n50=n50, longest=lengths[0] if lengths else 0,
                   contigs_ge_1500=sum(n >= 1500 for n in lengths))
        euk_n = euk_bp = unc_n = unc_bp = 0
        with gzip.open(input.labels, "rt") as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                if r["host_eukaryotic"] == "yes":
                    euk_n += 1
                    euk_bp += int(r["length"])
                elif r["kraken2_taxid"] == "0":
                    unc_n += 1
                    unc_bp += int(r["length"])
        row.update(eukaryotic_contigs=euk_n, eukaryotic_bp=euk_bp,
                   eukaryotic_contigs_pct=round(100 * euk_n / max(len(lengths), 1), 3),
                   eukaryotic_bp_pct=round(100 * euk_bp / max(total, 1), 3),
                   unclassified_contigs_pct=round(100 * unc_n / max(len(lengths), 1), 2),
                   unclassified_bp_pct=round(100 * unc_bp / max(total, 1), 2))
        # The BAM holds aligned reads only (--no-unal), so the share is of all quality-filtered reads.
        with open(input.flagstat) as handle:
            mapped = next(int(l.split()[0]) for l in handle if " primary mapped (" in l)
        row["mapped_reads_pct"] = round(100 * mapped / fp["after_filtering"]["total_reads"], 2)
        tiers = {"high": 0, "medium": 0, "low": 0, "mimag_high": 0}
        with open(input.checkm2) as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                comp, cont = float(r["Completeness"]), float(r["Contamination"])
                if comp >= params.high["completeness"] and cont <= params.high["contamination"]:
                    tiers["high"] += 1
                elif comp >= params.medium["completeness"] and cont <= params.medium["contamination"]:
                    tiers["medium"] += 1
                else:
                    tiers["low"] += 1
                tiers["mimag_high"] += comp > 90 and cont < 5
        row.update(bins=sum(tiers[t] for t in ("high", "medium", "low")), **{f"bins_{t}": n for t, n in tiers.items()})
        wall, peak = 0.0, 0.0
        for step, path in params.bench.items():
            if os.path.exists(path):
                with open(path) as handle:
                    b = next(csv.DictReader(handle, delimiter="\t"))
                wall += float(b["s"])
                rss = float(b["max_rss"]) if b["max_rss"] not in ("", "NA", "-") else 0.0
                peak = max(peak, rss)
                row[f"{step}_s"] = round(float(b["s"]))
                row[f"{step}_max_rss_mb"] = round(rss)
        row.update(wall_h=round(wall / 3600, 2), peak_rss_gb=round(peak / 1024, 2))
        with open(output[0], "w") as out:
            out.write("\t".join(row) + "\n" + "\t".join(str(v) for v in row.values()) + "\n")


rule public_bats_table:
    input:
        expand(f"{PBR}/{{run}}/summary.tsv", run=PB_SAMPLES),
    output:
        f"{PBR}/summary.{'all' if not PB['run_samples'] else '_'.join(PB_SAMPLES)}.tsv",
    run:
        import csv

        rows = []
        for path in input:
            with open(path) as handle:
                rows += list(csv.DictReader(handle, delimiter="\t"))
        cols = list(dict.fromkeys(c for r in rows for c in r))
        with open(output[0], "w", newline="") as out:
            writer = csv.DictWriter(out, cols, delimiter="\t", lineterminator="\n", restval="")
            writer.writeheader()
            writer.writerows(rows)
