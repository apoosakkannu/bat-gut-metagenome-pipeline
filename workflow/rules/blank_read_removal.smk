"""Read-level blank removal before taxonomic profiling, targets `blank_read_removal_pilot` and `blank_read_removal_all`.

A blank reference is built per extraction blank from its MEGAHIT contigs (>= 500 bp) and its host-free reads (both
mates). Every host-free read of an animal is aligned to each blank reference with bowtie2 end-to-end and a minimum
score of 0, so only a read that occurs in the reference at 100 % identity over its full length aligns (no mismatch,
no gap, no N; `--n-ceil L,0,0`). A read pair is removed when either mate aligns to either blank. The kept pairs are
re-profiled with Kraken2 and Bracken exactly as Stage 3d (`reads_profile`: same index, confidence 0.1, Bracken
read length 150 and threshold 10). The removed pairs are profiled with the same Kraken2 call, so the Kraken2 clade
counts of the kept and the removed pairs add up to the Stage 3d report of the whole run (checked for every taxon).
Cell equivalents after removal are the Stage 2 ko30 cells minus the cells of the removed reads, from the same
DIAMOND blastx call and count rule (cell_count.py): the per-read best hit does not depend on the other reads.

Step 1 (`blank_read_removal_pilot`, the 10 pilot animals) writes results/blank_read_removal/pilot/ and a decision
table: the gut-taxon test passes when no gut taxon (Escherichia, Campylobacter, Bacteroidales) with at least
`gut_min_pairs` Kraken2 pairs loses `gut_max_loss` or more of its pairs in a pilot mallard or bat.
Step 2 (`blank_read_removal_all`, all 60 animals) writes the cleaned genus and species profiles in the S3a format
(supplement/S3a_read_profiles_blank_removed.tsv; the two blanks keep their own Stage 3d profiles), S3d, Figure 2
rebuilt on the cleaned profiles and cleaned cell equivalents (taxonomy_figure.py unchanged) and the per-animal
tables under results/blank_read_removal/all/.

New files only: no existing result, supplement table, binning or public-bat output is read for writing or changed.
Inputs are read from `source_results` of the shared clone. Four threads at the lowest CPU and I/O priority.

Run (entry point that adds this file to the whole workflow without changing the main Snakefile):

  snakemake -s workflow/Snakefile_blank_read_removal blank_read_removal_pilot --cores 4 --use-conda \
    --conda-prefix <shared clone>/.snakemake/conda --nolock
  snakemake -s workflow/Snakefile_blank_read_removal blank_read_removal_all --cores 4 --use-conda \
    --conda-prefix <shared clone>/.snakemake/conda --nolock
"""

import csv
import glob

BRR = {
    "source_results": "/home/resi/workspace/.resi/work/birds-bat-s3b-1117/repo/results",
    # <dir>/<run>/<run>_hostfree_{1,2}.fastq.gz, copied from the reads_profile S3 prefixes and checked against the
    # md5 sums Stage 3d recorded in results/stage3d_reads_profile/runs/<run>/inputs.tsv.
    "hostfree_dir": "/home/resi/workspace/.resi/work/readblank-1126/hostfree",
    # Cleaned host-free reads, stored once and reused by every later step: <cleaned_dir>/<method>/<run>/
    # <run>_cleaned_{1,2}.fastq.gz (method `exact` is the rule of record; `kmer` exists for the 10 pilot animals only).
    "cleaned_dir": "/home/resi/workspace/.resi/work/readblank-1126/cleaned",
    "assembly_dir": "/home/resi/workspace/.resi/work/birds-bat-s3c-1117/out",
    "stage2_runs_dirs": RP["stage2_runs_dirs"],
    "ko30_faa": "/home/resi/workspace/.resi/work/birds-bat-local/data/reference/contamination/ko30.faa",
    "ko30_structure": "/home/resi/workspace/.resi/work/birds-bat-local/data/reference/contamination/ko30_structure.txt",
    "kraken2_db": RP["kraken2_db"],
    "confidence": RP["confidence"]["main"],
    "bracken_read_length": RP["bracken_read_length"],
    "bracken_threshold": RP["bracken_threshold"],
    "cell_count": SP["cell_count"],
    # Pilot: blackbirds LV45, 13_denmark, A810992; wood pigeons 2A_Kuortane, 15A_Vilppula, 7A_Oittila; mallards
    # 5_Arrigny, 41_Saintes; bats 25_10, 5573F.
    "pilot": ["SRR31861019", "SRR31861027", "SRR31861028", "SRR31860997", "SRR31860994", "SRR31860995",
              "SRR31861014", "SRR31861000", "SRR31861045", "SRR31861041"],
    # Gut taxa reported by name in every animal (NCBI taxids of the Kraken2 index); every bacterial order, family,
    # genus and species that loses more than `loss_report_share` of its Kraken2 pairs is listed. No stop rule.
    "gut_taxa": {"561": "Escherichia", "194": "Campylobacter", "171549": "Bacteroidales", "186826": "Lactobacillales"},
    "loss_report_share": 0.01,
    # S1 load tiers (sample_qc.py load_tier): >= 350 adequate_high, >= 80 adequate_low, >= 42 near_blank.
    "tiers": [[350, "adequate_high"], [80, "adequate_low"], [42, "near_blank"], [0, "below_blank"]],
    # The cell-equivalent subtraction is checked against a full DIAMOND run on the cleaned reads of this animal.
    "cells_check_run": "SRR31861014",
    "cells_check_tolerance": 0.001,
    # Blank organisms: genera with at least this share of the blank's bacterial Bracken genus reads (S3a).
    "blank_genus_min_share": 0.05,
    "top_taxa": 5,
    # Matching rules run in the pilot: `exact` (bowtie2, the mate occurs in one blank sequence) and `kmer` (every
    # canonical 31-mer of the mate occurs in the blank reference, so the mate is covered end to end at 100 %
    # identity by blank sequence, possibly by several overlapping blank reads). Step 2 uses `final_method`.
    "methods": ["exact", "kmer"],
    # `safe` (the rule of record since 2026-11-26): `exact` against a blank reference without carry-over and
    # with three safeguards, see the `safe` section below.
    "final_method": "safe",
    # safeguard 1: a species is carry-over, and its blank reads and contigs leave the reference, when its share in
    # any animal with at least `carryover_min_cells` (80; 350 before the correction of 2026-11-26) cell equivalents is higher than its share in that blank (S3a,
    # Bracken species); Chordata (host, human) never enter the reference.
    "carryover_min_cells": 80,
    "never_in_reference_taxa": {"7711": "Chordata"},
    # safeguard 2: a pair is kept when a mate aligns end to end at >= this identity to a bin of the same animal.
    "bin_min_identity": 0.99,
    # safeguard 4: an animal is not cleaned when a named gut taxon would lose this share of its Kraken2 pairs or more.
    "gut_max_loss": 0.01,
    "kmer": 31,
    "kmer_batch_bp": 20000000,
    "expected_animals": 60,
    "threads": 4,
    "nice": 19,
}
BRRW = f"{RESULTS}/blank_read_removal"
BRR_WORK = f"{BRRW}/work"
BRR_NICE = f"nice -n {BRR['nice']} ionice -c 3"
BRR_SCRIPT = f"{workflow.basedir}/scripts/blank_read_removal.py"
BRR_SRC = BRR["source_results"].rstrip("/")
BRR_BLANKS = {r["sample_id"].split("_")[0]: r["run_accession"] for r in SAMPLES if r["group"] == "control"}
BRR_ANIMALS = [r["run_accession"] for r in SAMPLES if r["group"] == "sample"]
if len(BRR_ANIMALS) != BRR["expected_animals"] or sorted(BRR_BLANKS) != ["Blank2", "Blank3"]:
    raise ValueError(f"blank_read_removal: {len(BRR_ANIMALS)} animals, blanks {sorted(BRR_BLANKS)}")
if not set(BRR["pilot"]) <= set(BRR_ANIMALS):
    raise ValueError("blank_read_removal: pilot run not among the 60 animals")


def brr_reads(run):
    """The reads_profile local copy (the two blanks) or, for the animals, the copy in `hostfree_dir`."""
    d = rp_local_dir(run) or f"{BRR['hostfree_dir']}/{run}"
    return [f"{d}/{run}_hostfree_{m}.fastq.gz" for m in (1, 2)]


def brr_cells(run):
    for d in BRR["stage2_runs_dirs"]:
        p = f"{d.rstrip('/')}/{run}/cells.tsv"
        if os.path.exists(p):
            return p
    raise WorkflowError(f"blank_read_removal: no Stage 2 cells.tsv for {run}")


BRR_SETTINGS = json.dumps(
    {**{k: v for k, v in BRR.items() if k != "cell_count"}, "blanks": BRR_BLANKS, "animals": BRR_ANIMALS,
     "samples": SAMPLE_SHEET, "work_dir": BRR_WORK,
     "blank_reads": {r: brr_reads(r) for r in BRR_BLANKS.values()}},
    separators=(",", ":"),
)
# bowtie2: exact full-length matches only. End-to-end mode has no match bonus, so a minimum score of 0 admits no
# mismatch, gap or N (N penalty 1, no N allowed in the read); -k 1 stops at the first such hit.
BRR_BT2 = "--end-to-end --score-min C,0,0 --np 1 --n-ceil L,0,0 -k 1 --no-unal --no-hd --reorder"

wildcard_constraints:
    brr_blank="Blank2|Blank3|contigs|Blank2_safe|Blank3_safe|contigs_safe",
    method="exact|kmer|safe",


rule blank_read_removal_reference:
    """Blank2 and Blank3 references (contigs + both mates of the host-free reads) and both blanks' contigs alone."""
    input:
        contigs=[f"{BRR['assembly_dir']}/{r}/megahit/asm/{r}.contigs.fa" for r in BRR_BLANKS.values()],
        reads=[f for r in BRR_BLANKS.values() for f in brr_reads(r)],
        script=BRR_SCRIPT,
    output:
        fa=[f"{BRR_WORK}/reference/{b}.fa" for b in ("Blank2", "Blank3", "contigs")],
        table=f"{BRRW}/blank_reference.tsv",
    params:
        settings=BRR_SETTINGS,
        nice=BRR_NICE,
    log:
        f"{LOGS}/blank_read_removal/reference.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "{params.nice} python -I {input.script} reference '{params.settings}' {output.table} > {log} 2>&1"


rule blank_read_removal_index:
    input:
        fa=f"{BRR_WORK}/reference/{{brr_blank}}.fa",
    output:
        done=touch(f"{BRR_WORK}/reference/{{brr_blank}}.index.done"),
    params:
        prefix=f"{BRR_WORK}/reference/{{brr_blank}}",
        nice=BRR_NICE,
    log:
        f"{LOGS}/blank_read_removal/index_{{brr_blank}}.log",
    threads: BRR["threads"]
    conda:
        "../../envs/bowtie2.yaml"
    shell:
        "{params.nice} bowtie2-build --threads {threads} --seed 1 {input.fa} {params.prefix} > {log} 2>&1"


rule blank_read_removal_match:
    """Read names of one run whose mate occurs exactly in a blank reference: name, mate, blank."""
    input:
        reads=lambda wc: brr_reads(wc.run),
        idx=[f"{BRR_WORK}/reference/{b}.index.done" for b in ("Blank2", "Blank3")],
    output:
        tsv=f"{BRR_WORK}/runs/exact/{{run}}/matches.tsv.gz",
    params:
        ref=f"{BRR_WORK}/reference",
        opts=BRR_BT2,
        nice=BRR_NICE,
    log:
        f"{LOGS}/blank_read_removal/exact/{{run}}.match.log",
    threads: BRR["threads"]
    conda:
        "../../envs/bowtie2.yaml"
    shell:
        "(set -eo pipefail; for b in Blank2 Blank3; do for m in 1 2; do "
        "r={input.reads[0]}; if [ $m = 2 ]; then r={input.reads[1]}; fi; "
        "echo \"$b mate $m\" >&2; "
        "{params.nice} bowtie2 -p {threads} {params.opts} -x {params.ref}/$b -U $r "
        "| awk -v m=$m -v b=$b 'BEGIN{{OFS=\"\\t\"}} {{print $1, m, b}}'; done; done | gzip -1 > {output.tsv}) 2> {log}"


rule blank_read_removal_kmer_index:
    """Sorted unique canonical 31-mers of one blank reference (contigs and both mates of its reads)."""
    input:
        fa=f"{BRR_WORK}/reference/{{brr_blank}}.fa",
        script=BRR_SCRIPT,
    output:
        npy=f"{BRR_WORK}/reference/{{brr_blank}}.kmers.npy",
    params:
        settings=BRR_SETTINGS,
        nice=BRR_NICE,
    log:
        f"{LOGS}/blank_read_removal/kmer_index_{{brr_blank}}.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "{params.nice} python -I {input.script} kmer_index '{params.settings}' {input.fa} {output.npy} > {log} 2>&1"


rule blank_read_removal_kmer_match:
    """k-mer rule: mates of one run whose every canonical 31-mer occurs in a blank reference: name, mate, blank."""
    input:
        reads=lambda wc: brr_reads(wc.run),
        idx=[f"{BRR_WORK}/reference/{b}.kmers.npy" for b in ("Blank2", "Blank3")],
        script=BRR_SCRIPT,
    output:
        tsv=f"{BRR_WORK}/runs/kmer/{{run}}/matches.tsv.gz",
    params:
        settings=BRR_SETTINGS,
        nice=BRR_NICE,
    log:
        f"{LOGS}/blank_read_removal/kmer/{{run}}.match.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "{params.nice} python -I {input.script} kmer_match '{params.settings}' {wildcards.run} {input.reads} "
        "{input.idx} {output.tsv} > {log} 2>&1"


rule blank_read_removal_split:
    """Kept and removed read pairs of one run, and the pair counts."""
    input:
        reads=lambda wc: brr_reads(wc.run),
        matches=f"{BRR_WORK}/runs/{{method}}/{{run}}/matches.tsv.gz",
        script=BRR_SCRIPT,
    output:
        kept=[f"{BRR['cleaned_dir']}/{{method}}/{{run}}/{{run}}_cleaned_{m}.fastq.gz" for m in (1, 2)],
        removed=[f"{BRR_WORK}/runs/{{method}}/{{run}}/removed_{m}.fastq.gz" for m in (1, 2)],
        counts=f"{BRR_WORK}/runs/{{method}}/{{run}}/counts.tsv",
    params:
        settings=BRR_SETTINGS,
        nice=BRR_NICE,
    log:
        f"{LOGS}/blank_read_removal/{{method}}/{{run}}.split.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "{params.nice} python -I {input.script} split '{params.settings}' {wildcards.run} {input.matches} "
        "{input.reads} {output.kept} {output.removed} {output.counts} > {log} 2>&1"


rule blank_read_removal_contig_match:
    """Removed reads that also occur exactly in a blank contig (both blanks' contigs, no reads)."""
    input:
        removed=rules.blank_read_removal_split.output.removed,
        idx=f"{BRR_WORK}/reference/contigs.index.done",
    output:
        tsv=f"{BRR_WORK}/runs/{{method}}/{{run}}/contig_matches.tsv.gz",
    params:
        ref=f"{BRR_WORK}/reference/contigs",
        opts=BRR_BT2,
        nice=BRR_NICE,
    log:
        f"{LOGS}/blank_read_removal/{{method}}/{{run}}.contig_match.log",
    threads: BRR["threads"]
    conda:
        "../../envs/bowtie2.yaml"
    shell:
        "(set -eo pipefail; for m in 1 2; do r={input.removed[0]}; if [ $m = 2 ]; then r={input.removed[1]}; fi; "
        "{params.nice} bowtie2 -p {threads} {params.opts} -x {params.ref} -U $r "
        "| awk -v m=$m 'BEGIN{{OFS=\"\\t\"}} {{split($3, a, \"|\"); print $1, m, a[1]}}'; done "
        "| gzip -1 > {output.tsv}) 2> {log}"


rule blank_read_removal_kraken2:
    """Kraken2 of the kept pairs (report) and of the removed pairs (report + per-pair calls), Stage 3d settings."""
    input:
        kept=rules.blank_read_removal_split.output.kept,
        removed=rules.blank_read_removal_split.output.removed,
    output:
        kept=f"{BRR_WORK}/runs/{{method}}/{{run}}/kraken2_kept.report",
        removed=f"{BRR_WORK}/runs/{{method}}/{{run}}/kraken2_removed.report",
        calls=f"{BRR_WORK}/runs/{{method}}/{{run}}/kraken2_removed.calls.gz",
    params:
        db=BRR["kraken2_db"],
        conf=BRR["confidence"],
        nice=BRR_NICE,
    log:
        f"{LOGS}/blank_read_removal/{{method}}/{{run}}.kraken2.log",
    threads: BRR["threads"]
    resources:
        mem_mb=RP["kraken2_mem_mb"],
    conda:
        "../../envs/kraken2.yaml"
    shell:
        # `--output -` suppresses the per-read output in kraken2 2.1.3, so the calls go to a file.
        "(set -eo pipefail; {params.nice} kraken2 --db {params.db} --threads {threads} --confidence {params.conf} "
        "--paired --gzip-compressed --report {output.kept} --output /dev/null {input.kept}; "
        "{params.nice} kraken2 --db {params.db} --threads {threads} --confidence {params.conf} --paired "
        "--gzip-compressed --report {output.removed} --output /dev/stdout {input.removed} "
        "| cut -f1-3 | gzip -1 > {output.calls}) > {log} 2>&1"


rule blank_read_removal_bracken:
    input:
        rules.blank_read_removal_kraken2.output.kept,
    output:
        tsv=f"{BRR_WORK}/runs/{{method}}/{{run}}/bracken_kept_{{level}}.tsv",
        report=f"{BRR_WORK}/runs/{{method}}/{{run}}/bracken_kept_{{level}}.report",
    wildcard_constraints:
        level="G|S",
    params:
        db=BRR["kraken2_db"],
        read_len=BRR["bracken_read_length"],
        threshold=BRR["bracken_threshold"],
    log:
        f"{LOGS}/blank_read_removal/{{method}}/{{run}}.bracken_{{level}}.log",
    conda:
        "../../envs/bracken.yaml"
    shell:
        "bracken -d {params.db} -i {input} -o {output.tsv} -w {output.report} -r {params.read_len} "
        "-l {wildcards.level} -t {params.threshold} > {log} 2>&1"


rule blank_read_removal_ko30_db:
    input:
        fa=BRR["ko30_faa"],
    output:
        db=f"{BRR_WORK}/ko30.dmnd",
    log:
        f"{LOGS}/blank_read_removal/ko30_db.log",
    conda:
        "../../envs/diamond.yaml"
    shell:
        "diamond makedb --in {input.fa} --db {output.db} > {log} 2>&1"


rule blank_read_removal_ko30_hits:
    """ko30 DIAMOND blastx of the removed reads, one file per mate, with the Stage 2 settings (diamond_ko30)."""
    input:
        removed=rules.blank_read_removal_split.output.removed,
        db=rules.blank_read_removal_ko30_db.output.db,
    output:
        hits=[f"{BRR_WORK}/runs/{{method}}/{{run}}/removed_{m}.ko30.tsv" for m in (1, 2)],
    params:
        cc=BRR["cell_count"],
        tmp=f"{BRR_WORK}/runs/{{method}}/{{run}}/diamond-tmp",
        nice=BRR_NICE,
    log:
        f"{LOGS}/blank_read_removal/{{method}}/{{run}}.ko30.log",
    threads: BRR["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "(set -e; mkdir -p {params.tmp}; for m in 1 2; do r={input.removed[0]}; o={output.hits[0]}; "
        "if [ $m = 2 ]; then r={input.removed[1]}; o={output.hits[1]}; fi; "
        "{params.nice} diamond blastx --db {input.db} --query $r --out $o "
        "--outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore --evalue {params.cc[evalue]} "
        "--id {params.cc[min_identity]} --query-cover {params.cc[query_cover]} --max-hsps 1 --max-target-seqs 1 "
        "--threads {threads} --tmpdir {params.tmp}; done; rm -rf {params.tmp}) > {log} 2>&1"


rule blank_read_removal_cells:
    """Cells of the removed reads (the cell_count.py rule), and the run's Stage 2 cells before and after."""
    input:
        hits=rules.blank_read_removal_ko30_hits.output.hits,
        before=lambda wc: brr_cells(wc.run),
        structure=BRR["ko30_structure"],
        script=BRR_SCRIPT,
    output:
        cells=f"{BRR_WORK}/runs/{{method}}/{{run}}/cells.tsv",
    params:
        settings=BRR_SETTINGS,
    log:
        f"{LOGS}/blank_read_removal/{{method}}/{{run}}.cells.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} cells '{params.settings}' {wildcards.run} {input.structure} {input.before} "
        "{input.hits} {output.cells} > {log} 2>&1"


def brr_run_files(run, method):
    w = f"{BRR_WORK}/runs/{method}/{run}"
    return {
        "counts": f"{w}/counts.tsv",
        "contig_matches": f"{w}/contig_matches.tsv.gz",
        "matches": f"{w}/matches.tsv.gz",
        "kept": f"{w}/kraken2_kept.report",
        "removed": f"{w}/kraken2_removed.report",
        "calls": f"{w}/kraken2_removed.calls.gz",
        "bracken_G": f"{w}/bracken_kept_G.tsv",
        "bracken_S": f"{w}/bracken_kept_S.tsv",
        "cells": f"{w}/cells.tsv",
    }


BRR_REPORT = ["by_animal.tsv", "taxa_losing_most.tsv", "gut_taxa.tsv", "blank_organisms.tsv",
              "taxa_losing_over_1pct.tsv"]


rule blank_read_removal_pilot_method:
    """Pilot, one matching rule: per-animal effect of the removal in the 10 pilot animals."""
    input:
        runs=lambda wc: [f for r in BRR["pilot"] for f in brr_run_files(r, wc.method).values()],
        reference=rules.blank_read_removal_reference.output.table,
        script=BRR_SCRIPT,
    output:
        [f"{BRRW}/pilot/{{method}}/{n}" for n in BRR_REPORT],
    params:
        settings=BRR_SETTINGS,
        src=BRR_SRC,
        nice=BRR_NICE,
    log:
        f"{LOGS}/blank_read_removal/pilot_{{method}}.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "{params.nice} python -I {input.script} report '{params.settings}' pilot {params.src} "
        "{BRRW}/pilot/{wildcards.method} {wildcards.method} > {log} 2>&1"


rule blank_read_removal_pilot:
    """Step `pilot`: both matching rules side by side (methods.tsv)."""
    input:
        expand(f"{BRRW}/pilot/{{method}}/{{name}}", method=BRR["methods"], name=BRR_REPORT),
        script=BRR_SCRIPT,
    output:
        methods=f"{BRRW}/pilot/methods.tsv",
    params:
        settings=BRR_SETTINGS,
    log:
        f"{LOGS}/blank_read_removal/pilot_methods.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} methods '{params.settings}' {BRRW}/pilot {output.methods} > {log} 2>&1"


# ---------------------------------------------------------------------------------------------------- all animals
BRR_M = BRR["final_method"]


rule blank_read_removal_cells_check:
    """The subtraction (Stage 2 cells - cells of the removed reads) against a full ko30 DIAMOND run on the cleaned
    reads of `cells_check_run`, Stage 2 settings and count rule."""
    input:
        kept=f"{BRR['cleaned_dir']}/{BRR_M}/{BRR['cells_check_run']}/{BRR['cells_check_run']}_cleaned_1.fastq.gz",
        kept2=f"{BRR['cleaned_dir']}/{BRR_M}/{BRR['cells_check_run']}/{BRR['cells_check_run']}_cleaned_2.fastq.gz",
        db=rules.blank_read_removal_ko30_db.output.db,
        cells=f"{BRR_WORK}/runs/{BRR_M}/{BRR['cells_check_run']}/cells.tsv",
        structure=BRR["ko30_structure"],
        script=BRR_SCRIPT,
    output:
        hits=temp([f"{BRR_WORK}/cells_check/kept_{m}.ko30.tsv" for m in (1, 2)]),
        check=f"{BRRW}/cells/cells_check.tsv",
    params:
        cc=BRR["cell_count"],
        tmp=f"{BRR_WORK}/cells_check/diamond-tmp",
        settings=BRR_SETTINGS,
        nice=BRR_NICE,
    log:
        f"{LOGS}/blank_read_removal/cells_check.log",
    threads: BRR["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "(set -e; mkdir -p {params.tmp}; for m in 1 2; do r={input.kept}; o={output.hits[0]}; "
        "if [ $m = 2 ]; then r={input.kept2}; o={output.hits[1]}; fi; "
        "{params.nice} diamond blastx --db {input.db} --query $r --out $o "
        "--outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore --evalue {params.cc[evalue]} "
        "--id {params.cc[min_identity]} --query-cover {params.cc[query_cover]} --max-hsps 1 --max-target-seqs 1 "
        "--threads {threads} --tmpdir {params.tmp}; done; rm -rf {params.tmp}; "
        "python3 -I {input.script} cells_check '{params.settings}' {input.structure} {input.cells} {output.hits} "
        "{output.check}) > {log} 2>&1"


rule blank_read_removal_cells_all:
    """Step `cell equivalents`: cell equivalents and load tiers of the 60 animals before and after removal."""
    input:
        cells=[f"{BRR_WORK}/runs/{BRR_M}/{r}/cells.tsv" for r in BRR_ANIMALS],
        counts=[f"{BRR_WORK}/runs/{BRR_M}/{r}/counts.tsv" for r in BRR_ANIMALS],
        check=rules.blank_read_removal_cells_check.output.check,
        script=BRR_SCRIPT,
    output:
        tiers=f"{BRRW}/cells/cell_equivalents_and_tiers.tsv",
        cleaned=f"{BRRW}/cells/cleaned_reads.tsv",
    params:
        settings=BRR_SETTINGS,
    log:
        f"{LOGS}/blank_read_removal/cells_all.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} tiers '{params.settings}' {BRR_M} {output.tiers} {output.cleaned} > {log} 2>&1"


rule blank_read_removal_taxonomy:
    """Step `taxonomy`: Kraken2/Bracken of the cleaned reads of all 60 animals - per-animal tables (pilot animals
    first), cleaned S3a-format profiles, S3d and Figure 2 on the cleaned profiles without the blank-like symbols."""
    input:
        runs=[f for r in BRR_ANIMALS for f in brr_run_files(r, BRR_M).values()],
        tiers=rules.blank_read_removal_cells_all.output.tiers,
        reference=rules.blank_read_removal_reference.output.table,
        script=BRR_SCRIPT,
        figure_script=f"{workflow.basedir}/scripts/blank_read_removal_taxonomy_figure.py",
    output:
        [f"{BRRW}/all/{n}" for n in BRR_REPORT],
        s3a=f"{workflow.basedir}/../supplement/S3a_read_profiles_blank_removed.tsv",
        s3a_columns=f"{workflow.basedir}/../supplement/S3a_read_profiles_blank_removed.columns.tsv",
        s3d=f"{workflow.basedir}/../supplement/S3d_read_blank_removal.tsv",
        s3d_columns=f"{workflow.basedir}/../supplement/S3d_read_blank_removal.columns.tsv",
        fig_s1=f"{BRRW}/all/S1_samples_cells_after.tsv",
        fig_tsv=f"{RESULTS}/manuscript/taxonomy_figure_blank_removed.tsv",
        fig_png=f"{RESULTS}/manuscript/taxonomy_figure_blank_removed.png",
        fig_pdf=f"{RESULTS}/manuscript/taxonomy_figure_blank_removed.pdf",
    params:
        settings=BRR_SETTINGS,
        src=BRR_SRC,
        fig_settings=TXF_SETTINGS,
        nice=BRR_NICE,
    log:
        f"{LOGS}/blank_read_removal/taxonomy.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "(set -e; {params.nice} python -I {input.script} report '{params.settings}' all {params.src} {BRRW}/all "
        "{BRR_M} {output.s3a} {output.s3a_columns} {output.s3d} {output.s3d_columns} {output.fig_s1} "
        "'{params.fig_settings}'; "
        "{params.nice} python -I {input.figure_script} '{params.fig_settings}' {output.fig_s1} {output.s3a} "
        "{output.fig_tsv} {output.fig_png} {output.fig_pdf}) > {log} 2>&1"


# ---------------------------------------------------------------------------------------------------- safe rule
# `safe`: the exact rule with safeguards (Anbu, 2026-11-26). (1) The reference keeps only reagent-type material: blank
# read pairs and contigs whose Kraken2 call lies in a carry-over species or in Chordata are dropped (blank_reference_
# safe.tsv lists them). (2) A candidate pair is kept when a mate aligns at >= 99% identity end to end to a bin of the
# same animal (all refined bins of that animal). (3) Removed pairs matching the animal's own bins are reported per
# animal. (4) An animal is not cleaned at all when Escherichia, Campylobacter, Bacteroidales or Lactobacillales would
# lose 1% or more of its Kraken2 pairs. A safe match is always also an exact match (the safe reference is a subset of
# the full one), so the candidates are the exact-rule removed pairs aligned again to the safe reference, and their
# Kraken2 calls are those of the exact rule.
rule blank_read_removal_blank_kraken2:
    """Per-pair Kraken2 calls of one blank's host-free reads (Stage 3d index and confidence)."""
    input:
        reads=lambda wc: brr_reads(BRR_BLANKS[wc.blank]),
    output:
        report=f"{BRR_WORK}/reference/{{blank}}.kraken2.report",
        calls=f"{BRR_WORK}/reference/{{blank}}.kraken2.calls.gz",
    wildcard_constraints:
        blank="Blank2|Blank3",
    params:
        db=BRR["kraken2_db"],
        conf=BRR["confidence"],
    log:
        f"{LOGS}/blank_read_removal/{{blank}}.kraken2.log",
    threads: BRR["threads"]
    resources:
        mem_mb=RP["kraken2_mem_mb"],
    conda:
        "../../envs/kraken2.yaml"
    shell:
        "(set -eo pipefail; {BRR_NICE} kraken2 --db {params.db} --threads {threads} --confidence {params.conf} "
        "--paired --gzip-compressed --report {output.report} --output /dev/stdout {input.reads} "
        "| cut -f1-3 | gzip -1 > {output.calls}) > {log} 2>&1"


rule blank_read_removal_safe_reference:
    """Safeguard 1: Blank2_safe.fa, Blank3_safe.fa and contigs_safe.fa without carry-over species and Chordata."""
    input:
        fa=[f"{BRR_WORK}/reference/{b}.fa" for b in ("Blank2", "Blank3")],
        calls=[f"{BRR_WORK}/reference/{b}.kraken2.calls.gz" for b in ("Blank2", "Blank3")],
        reports=[f"{BRR_WORK}/reference/{b}.kraken2.report" for b in ("Blank2", "Blank3")],
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        s3a=f"{workflow.basedir}/../supplement/S3a_read_profiles.tsv",
        script=BRR_SCRIPT,
    output:
        fa=[f"{BRR_WORK}/reference/{b}.fa" for b in ("Blank2_safe", "Blank3_safe", "contigs_safe")],
        table=f"{BRRW}/blank_reference_safe.tsv",
        species=f"{BRRW}/blank_reference_safe_excluded_species.tsv",
    params:
        settings=BRR_SETTINGS,
    log:
        f"{LOGS}/blank_read_removal/safe_reference.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} safe_reference '{params.settings}' {input.s1} {input.s3a} {output.table} "
        "{output.species} > {log} 2>&1"


def brr_bins(run):
    d = f"{BRR_SRC}/stage3m_binning/runs/{run}/refined_bins"
    return sorted(glob.glob(f"{d}/bin.*.fa"))


rule blank_read_removal_safe_match:
    """Candidates (exact-rule removed mates that also occur exactly in the safe reference) and the bin check: mates
    of the removed pairs that align end to end at >= bin_min_identity to the animal's own refined bins."""
    input:
        removed=lambda wc: [f"{BRR_WORK}/runs/exact/{wc.run}/removed_{m}.fastq.gz" for m in (1, 2)],
        idx=[f"{BRR_WORK}/reference/{b}.index.done" for b in ("Blank2_safe", "Blank3_safe")],
        bins=lambda wc: brr_bins(wc.run),
    output:
        candidates=f"{BRR_WORK}/runs/safe/{{run}}/candidates.tsv.gz",
        bins=f"{BRR_WORK}/runs/safe/{{run}}/bin_hits.tsv.gz",
    params:
        ref=f"{BRR_WORK}/reference",
        opts=BRR_BT2,
        binidx=f"{BRR_WORK}/runs/safe/{{run}}/bins_idx/bins",
        min_id=BRR["bin_min_identity"],
    log:
        f"{LOGS}/blank_read_removal/safe/{{run}}.match.log",
    threads: BRR["threads"]
    conda:
        "../../envs/bowtie2.yaml"
    shell:
        "(set -eo pipefail; for b in Blank2_safe Blank3_safe; do for m in 1 2; do "
        "r={input.removed[0]}; if [ $m = 2 ]; then r={input.removed[1]}; fi; "
        "{BRR_NICE} bowtie2 -p {threads} {params.opts} -x {params.ref}/$b -U $r "
        "| awk -v m=$m -v b=${{b%_safe}} 'BEGIN{{OFS=\"\\t\"}} {{print $1, m, b}}'; done; done | gzip -1 > {output.candidates}; "
        "if [ -n \"{input.bins}\" ]; then mkdir -p $(dirname {params.binidx}); cat {input.bins} > {params.binidx}.fa; "
        "bowtie2-build --threads {threads} -q {params.binidx}.fa {params.binidx}; "
        "for m in 1 2; do r={input.removed[0]}; if [ $m = 2 ]; then r={input.removed[1]}; fi; "
        "{BRR_NICE} bowtie2 -p {threads} --end-to-end --very-sensitive --no-unal --no-hd -x {params.binidx} -U $r "
        "| awk -v m=$m -v t={params.min_id} 'BEGIN{{OFS=\"\\t\"}} {{nm=-1; for(i=12;i<=NF;i++) if($i ~ /^NM:i:/) "
        "nm=substr($i,6); if(nm>=0 && 1-nm/length($10) >= t) print $1, m, $3}}'; done | gzip -1 > {output.bins}; "
        "rm -rf $(dirname {params.binidx}); else printf '' | gzip > {output.bins}; fi) 2> {log}"


rule blank_read_removal_safe_decision:
    """Safeguards 2 and 4: matches.tsv.gz of the safe rule (candidates minus bin-protected pairs; empty when the
    animal is not cleaned) and the per-animal decision row."""
    input:
        candidates=rules.blank_read_removal_safe_match.output.candidates,
        bins=rules.blank_read_removal_safe_match.output.bins,
        calls=f"{BRR_WORK}/runs/exact/{{run}}/kraken2_removed.calls.gz",
        removed_report=f"{BRR_WORK}/runs/exact/{{run}}/kraken2_removed.report",
        script=BRR_SCRIPT,
    output:
        tsv=f"{BRR_WORK}/runs/safe/{{run}}/matches.tsv.gz",
        decision=f"{BRR_WORK}/runs/safe/{{run}}/decision.tsv",
    params:
        settings=BRR_SETTINGS,
        src=BRR_SRC,
    log:
        f"{LOGS}/blank_read_removal/safe/{{run}}.decision.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} safe_decision '{params.settings}' {params.src} {wildcards.run} {input.candidates} "
        "{input.bins} {input.calls} {input.removed_report} {output.tsv} {output.decision} > {log} 2>&1"


# ---------------------------------------------------------------------------------------------------- resistance
# Step `resistance`: the read-supported resistance layer on the cleaned reads. KMA against ResFinder, MEGARes 3.00
# and MEGARes 4.00 (the databases read_supported_acquired.py reads) with the Stage 3b command and options; the Stage
# 3b table script (reads_resistance_tables.py, restricted to these three databases) on a view of the cleaned runs
# with the cleaned cell equivalents; read_supported_acquired.py and supplement_s8.py unchanged on a results view.
# `before` runs the same chain on the uncleaned Stage 3b runs and must reproduce the committed read-supported table
# exactly, so every difference in `after` is the removal. The blanks are not cleaned and enter both views as they are.
BRR_RES = f"{BRRW}/resistance"
BRR_KMA = {k: RR_KMA[k] for k in ("resfinder", "megares3", "megares4")}
BRR_SETS = {name: [r for r in runs] for name, runs in RR_SETS.items()}
BRR_SRC_RRW = f"{BRR_SRC}/stage3b_reads/runs"


rule blank_read_removal_kma:
    input:
        reads=[f"{BRR['cleaned_dir']}/{BRR_M}/{{run}}/{{run}}_cleaned_{m}.fastq.gz" for m in (1, 2)],
    output:
        done=f"{BRR_RES}/runs/{{run}}/kma_{{kdb}}/.done",
        res=f"{BRR_RES}/runs/{{run}}/kma_{{kdb}}/{{run}}.kma_{{kdb}}.res",
        mapstat=f"{BRR_RES}/runs/{{run}}/kma_{{kdb}}/{{run}}.kma_{{kdb}}.mapstat",
    wildcard_constraints:
        kdb="|".join(BRR_KMA),
        run="|".join(BRR_ANIMALS),
    params:
        dir=lambda wc: f"{BRR_RES}/runs/{wc.run}/kma_{wc.kdb}",
        reads=lambda wc, input: [os.path.abspath(p) for p in input.reads],
        db=lambda wc: f"{RR_DB}/{BRR_KMA[wc.kdb]}",
        opts=RR["kma_options"],
    log:
        f"{LOGS}/blank_read_removal/resistance/{{run}}.kma_{{kdb}}.log",
    threads: BRR["threads"]
    conda:
        "../../envs/kma.yaml"
    shell:
        "{BRR_NICE} bash {TIMED_STEP} {params.dir} {wildcards.run} kma_{wildcards.kdb} {threads} tool "
        "'kma -ipe {params.reads[0]} {params.reads[1]} -t_db {params.db} -o {wildcards.run}.kma_{wildcards.kdb} "
        "{params.opts} -t $T' > {log} 2>&1"


def brr_res_suffix(s):
    return MC_SETS[s]


rule blank_read_removal_resistance_tables:
    """Stage 3b tables of one table set (its animals + the two blanks), ResFinder and MEGARes only, `before` from the
    uncleaned runs and Stage 2 cells, `after` from the cleaned runs and cleaned cells."""
    input:
        kma=lambda wc: [] if wc.phase == "before" else
            [f"{BRR_RES}/runs/{r}/kma_{k}/.done" for r in BRR_SETS[wc.set] if r in BRR_ANIMALS for k in BRR_KMA],
        cells=lambda wc: [] if wc.phase == "before" else
            [f"{BRR_WORK}/runs/{BRR_M}/{r}/cells.tsv" for r in BRR_SETS[wc.set] if r in BRR_ANIMALS],
        script=f"{workflow.basedir}/scripts/reads_resistance_tables.py",
        brr=BRR_SCRIPT,
    output:
        hits=f"{BRR_RES}/{{phase}}/stage3b_reads_{{set}}/hits_card_internal.tsv",
        samples=f"{BRR_RES}/{{phase}}/stage3b_reads_{{set}}/samples.tsv",
    wildcard_constraints:
        phase="before|after",
        set="|".join(MC_SETS),
    params:
        settings=BRR_SETTINGS,
        view=f"{BRR_RES}/{{phase}}/views/{{set}}",
        out=f"{BRR_RES}/{{phase}}/stage3b_reads_{{set}}",
        runs=lambda wc: ",".join(BRR_SETS[wc.set]),
        cells=lambda wc: ",".join(rp_cells(r) for r in BRR_SETS[wc.set]),
        tools=",".join(BRR_KMA),
    log:
        f"{LOGS}/blank_read_removal/resistance/tables_{{phase}}_{{set}}.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "(set -e; python -I {input.brr} resistance_view '{params.settings}' {wildcards.phase} {params.view} "
        "{params.runs} {params.cells} {BRR_SRC_RRW} {BRR_RES}/runs {BRR_M}; "
        "BIRDS_BAT_DB_DIR={RR_DB} S3B_SET_LABEL={wildcards.set} S3B_TOOLS={params.tools} "
        "{BRR_NICE} python -I {input.script} {params.view} $PWD {params.out}; rm -rf {params.view}) > {log} 2>&1"


rule blank_read_removal_read_supported:
    """read_supported_acquired.py on a results view: stage3b_reads* = this step's tables, stage3c_assembly* = the
    committed Stage 3c tables (contig_call column). `before` must equal the committed read_supported_acquired."""
    input:
        hits=lambda wc: [f"{BRR_RES}/{wc.phase}/stage3b_reads_{s}/hits_card_internal.tsv" for s in MC_SETS],
        curation="config/megares_curation.tsv",
        script=f"{workflow.basedir}/scripts/read_supported_acquired.py",
        brr=BRR_SCRIPT,
    output:
        genes=f"{BRR_RES}/{{phase}}/read_supported_acquired/genes.tsv",
        groups=f"{BRR_RES}/{{phase}}/read_supported_acquired/by_host_group.tsv",
        summary=f"{BRR_RES}/{{phase}}/read_supported_acquired/summary.tsv",
    wildcard_constraints:
        phase="before|after",
    params:
        settings=RSA_SETTINGS,
        view=f"{BRR_RES}/{{phase}}/results_view",
        out=f"{BRR_RES}/{{phase}}/read_supported_acquired",
        sets=",".join(f"{s}:{v}" for s, v in MC_SETS.items()),
    log:
        f"{LOGS}/blank_read_removal/resistance/read_supported_{{phase}}.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "(set -e; rm -rf {params.view}; mkdir -p {params.view}; "
        "for p in $(echo {params.sets} | tr ',' ' '); do s=${{p%%:*}}; x=${{p#*:}}; "
        "ln -s $(realpath {BRR_RES}/{wildcards.phase}/stage3b_reads_$s) {params.view}/stage3b_reads$x; "
        "ln -s {BRR_SRC}/stage3c_assembly$x {params.view}/stage3c_assembly$x; done; "
        "python -I {input.script} {params.view} {input.curation} '{params.settings}' {params.out}) > {log} 2>&1"


rule blank_read_removal_resistance:
    """Step `resistance`: before/after tables of the read-supported layer, S8a/S8b on the cleaned layer (contig and
    bin columns from the committed level comparison) and Figure 5 without the blank-like symbols."""
    input:
        before=f"{BRR_RES}/before/read_supported_acquired/genes.tsv",
        after=f"{BRR_RES}/after/read_supported_acquired/genes.tsv",
        before_groups=f"{BRR_RES}/before/read_supported_acquired/by_host_group.tsv",
        after_groups=f"{BRR_RES}/after/read_supported_acquired/by_host_group.tsv",
        committed=f"{BRR_SRC}/read_supported_acquired/genes.tsv",
        s8_script=f"{workflow.basedir}/scripts/supplement_s8.py",
        fig_s1=rules.blank_read_removal_taxonomy.output.fig_s1,
        animal_genes=f"{RSF_SETB_DOCS}/animal_genes.tsv",
        by_animal=f"{RSF_SETB_DOCS}/by_animal.tsv",
        panel_origin=f"{BRR_SRC}/bat_panel_origin/bat_panel_origin.tsv",
        card_selected=f"{BRR_SRC}/manuscript/card_acquired_v2_selected_genes.tsv",
        fig_script=f"{workflow.basedir}/scripts/blank_read_removal_resistome_figure.py",
        brr=BRR_SCRIPT,
    output:
        compare=f"{BRR_RES}/read_supported_before_after.tsv",
        groups=f"{BRR_RES}/read_supported_by_host_group_before_after.tsv",
        s8a=f"{workflow.basedir}/../supplement/S8a_acquired_three_levels_blank_removed.tsv",
        s8b=f"{workflow.basedir}/../supplement/S8b_acquired_by_host_group_blank_removed.tsv",
        s8_columns=f"{BRR_RES}/S8_columns_blank_removed.tsv",
        no_blank_like=f"{BRR_RES}/no_blank_like_animals.tsv",
        panel_a=f"{RESULTS}/manuscript/resistome_figure_set_b_blank_removed_a_levels.tsv",
        panel_b=f"{RESULTS}/manuscript/resistome_figure_set_b_blank_removed_b_counts.tsv",
        panel_c=f"{RESULTS}/manuscript/resistome_figure_set_b_blank_removed_c_native_identity.tsv",
        png=f"{RESULTS}/manuscript/resistome_figure_set_b_blank_removed.png",
        pdf=f"{RESULTS}/manuscript/resistome_figure_set_b_blank_removed.pdf",
        caption=f"{RESULTS}/manuscript/resistome_figure_set_b_blank_removed_caption.txt",
    params:
        settings=BRR_SETTINGS,
        s8=json.dumps({**SUP8, "level_comparison": f"{BRR_SRC}/level_comparison",
                       "read_supported": f"{BRR_RES}/after/read_supported_acquired"}, separators=(",", ":")),
        fig=RSF_SETB_SETTINGS,
    log:
        f"{LOGS}/blank_read_removal/resistance/resistance.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "(set -e; python -I {input.brr} resistance_compare '{params.settings}' {input.committed} {input.before} "
        "{input.after} {input.before_groups} {input.after_groups} {output.compare} {output.groups} "
        "{output.no_blank_like}; "
        "python -I {input.s8_script} '{params.s8}' {output.s8a} {output.s8b} {output.s8_columns}; "
        "FIG=$(python -I {input.brr} figure5_settings '{params.settings}' '{params.fig}' {output.s8a} {input.fig_s1} {input.animal_genes}); "
        "python -I {input.fig_script} \"$FIG\" {input.animal_genes} {input.by_animal} {output.s8a} {input.fig_s1} "
        "{output.no_blank_like} {input.panel_origin} {input.card_selected} {output.panel_a} {output.panel_b} "
        "{output.panel_c} {output.png} {output.pdf} {output.caption}) > {log} 2>&1"


# ---------------------------------------------------------------------------------------------------- mapping checks
# Step `mapping checks`: the read mapping checks of Results 5 (Campylobacter, Stage 3k), the Vibrio target screen of
# BA05554F (KMA on its reads) and the Pantoea ananatis mapping of bat 13_1. bowtie2 aligns every pair on its own
# (seeded from the read name and sequence), so mapping the cleaned reads gives the committed BAM minus the alignments
# of the removed pairs: checked on SRR31861011 x C. jejuni NCTC 11168, where a full remap of the cleaned reads
# (exact rule) equals the committed BAM minus its 39 removed-pair alignments in columns 1-9
# (docs/blank_read_removal/verification/campy_remap_check.txt). The cleaned BAMs are therefore the committed BAMs
# filtered by read name (samtools view -N ^names); the check tables are rebuilt from them with their own scripts and
# the cleaned cell equivalents. The Vibrio screen is KMA (not pair-independent), so its removed reads are screened
# first; it is rerun only if one of them hits a target.
BRR_MAP = f"{BRRW}/mapping_checks"
BRR_CAMPY_ANIMALS = [r for r in CM_RUNS if r in BRR_ANIMALS]
BRR_SAMTOOLS = f"{RESULTS}/conda_envs/samtools.path"
BRR_VIBRIO = {"run": "SRR31861038", "db": "/home/resi/workspace/.resi/work/birds-bat-vibrio-1119/db/targets/targets",
              "res": f"{BRR_SRC}/stage3n_vibrio_BA05554F/kma_targets_reads.res"}
# pananatis_mapping settings (PAM is reused as a name by plant_association_markers.smk, so read the config block).
_PAN = config["pananatis_mapping"]
BRR_PAN = {"run": _PAN["runs"][0]["run"], "work": _PAN["work_dir"].rstrip("/"), "reference": _PAN["reference"]}
BRR_PAN_SETTINGS = json.dumps({"reference": _PAN["reference"], "accession": PAM_REF["accession"],
                               "organism": PAM_REF["organism"], "runs": _PAN["runs"], "min_depth": _PAN["min_depth"],
                               "mapq": _PAN["mapq"], "clusters": _PAN["clusters"]}, separators=(",", ":"))
BRR_CAMPY_PANEL = [l.strip() for l in open(f"{BRR_SRC}/stage3k_campylobacter_mapping/carriers.txt") if l.strip()]


def brr_removed(run):
    return [f"{BRR_WORK}/runs/{BRR_M}/{run}/removed_{m}.fastq.gz" for m in (1, 2)]


rule blank_read_removal_removed_names:
    input:
        matches=f"{BRR_WORK}/runs/{BRR_M}/{{run}}/matches.tsv.gz",
    output:
        names=f"{BRR_MAP}/names/{{run}}.txt",
    shell:
        "zcat {input.matches} | cut -f1 | sort -u > {output.names}"


rule blank_read_removal_filter_bam:
    """A committed BAM of the Campylobacter or Pantoea check without the alignments of the removed pairs."""
    input:
        bam=lambda wc: {"campy": f"{CMW}/bam/{wc.run}.{wc.ref}.bam", "panel": f"{CMW}/panel/{wc.run}.bam",
                        "pantoea": f"{BRR_PAN['work']}/bam/{wc.run}.bam"}[wc.check],
        names=f"{BRR_MAP}/names/{{run}}.txt",
        samtools=ancient(BRR_SAMTOOLS),
    output:
        bam=f"{BRR_MAP}/{{check}}/bam/{{run}}.{{ref}}.bam",
        bai=f"{BRR_MAP}/{{check}}/bam/{{run}}.{{ref}}.bam.bai",
        counts=f"{BRR_MAP}/{{check}}/bam/{{run}}.{{ref}}.counts.tsv",
    wildcard_constraints:
        check="campy|panel|pantoea",
    log:
        f"{LOGS}/blank_read_removal/mapping_checks/filter.{{check}}.{{run}}.{{ref}}.log",
    shell:
        "(set -e; S=$(cat {input.samtools})/bin/samtools; $S view -b -N ^{input.names} -o {output.bam} {input.bam}; "
        "$S index {output.bam}; printf 'check\\trun_accession\\treference\\talignments_before\\talignments_after\\n"
        "{wildcards.check}\\t{wildcards.run}\\t{wildcards.ref}\\t%s\\t%s\\n' $($S view -c {input.bam}) "
        "$($S view -c {output.bam}) > {output.counts}) > {log} 2>&1"


rule blank_read_removal_vibrio_screen:
    """Removed reads of BA05554F against the Vibrio target genes, with the KMA options of the screen."""
    input:
        removed=brr_removed(BRR_VIBRIO["run"]),
    output:
        tsv=f"{BRR_MAP}/vibrio/removed_reads_screen.tsv",
        res=f"{BRR_MAP}/vibrio/removed_reads.res",
    params:
        db=BRR_VIBRIO["db"],
        out=f"{BRR_MAP}/vibrio/removed_reads",
        opts=RR["kma_options"],
    log:
        f"{LOGS}/blank_read_removal/mapping_checks/vibrio.log",
    threads: BRR["threads"]
    conda:
        "../../envs/kma.yaml"
    shell:
        "(set -e; {BRR_NICE} kma -ipe {input.removed[0]} {input.removed[1]} -t_db {params.db} -o {params.out} "
        "{params.opts} -t {threads}; v=$(tail -n +2 {output.res} | wc -l); "
        "printf 'check\\trun_accession\\treference\\talignments_before\\talignments_after\\nvibrio_targets\\t"
        "{BRR_VIBRIO[run]}\\ttarget genes hit by a removed read\\t\\t%s\\n' $v > {output.tsv}) > {log} 2>&1"


rule blank_read_removal_pantoea:
    """P. ananatis tables of bat 13_1 (pananatis_mapping table and identity scripts) on the filtered BAM."""
    input:
        bam=f"{BRR_MAP}/pantoea/bam/{BRR_PAN['run']}.{BRR_PAN['reference']}.bam",
        fai=f"{BRR_PAN['work']}/ref/{BRR_PAN['reference']}.fna.fai",
        gff=f"{BRR_PAN['work']}/ref/{BRR_PAN['reference']}.gff.gz",
        samtools=ancient(BRR_SAMTOOLS),
        script=PAM_SCRIPT,
        identity_script=f"{workflow.basedir}/scripts/identity_filtered_coverage.py",
    output:
        genome=f"{BRR_MAP}/pantoea/pananatis_genome_coverage.tsv",
        genes=f"{BRR_MAP}/pantoea/pananatis_gene_coverage.tsv",
        clusters=f"{BRR_MAP}/pantoea/pananatis_cluster_coverage.tsv",
        identity=f"{BRR_MAP}/pantoea/pananatis_identity_coverage.tsv",
    params:
        settings=BRR_PAN_SETTINGS,
        mapq=_PAN["mapq"],
        min_identity=_PAN["identity_coverage"]["min_identity"],
        view=f"{BRR_MAP}/pantoea/view",
        run=BRR_PAN["run"],
    log:
        f"{LOGS}/blank_read_removal/mapping_checks/pantoea_table.log",
    conda:
        "../../envs/pysam.yaml"
    shell:
        "(set -e; S=$(cat {input.samtools})/bin/samtools; rm -rf {params.view}; mkdir -p {params.view}/bam "
        "{params.view}/depth; ln -s $(realpath {input.bam}) {params.view}/bam/{params.run}.bam; "
        "ln -s $(realpath {input.bam}).bai {params.view}/bam/{params.run}.bam.bai; "
        "$S flagstat {input.bam} > {params.view}/bam/{params.run}.flagstat.txt; "
        "$S depth -a -q 0 -Q {params.mapq} {input.bam} | gzip -c > {params.view}/depth/{params.run}.depth.tsv.gz; "
        "python -I {input.script} table {input.gff} {input.fai} {params.view}/depth {params.view}/bam "
        "'{params.settings}' {output.genome} {output.genes} {output.clusters}; "
        "python -I {input.identity_script} {input.bam} {params.min_identity} > {output.identity}) > {log} 2>&1"


def brr_campy_bams():
    out = [f"{BRR_MAP}/campy/bam/{r}.{ref}.bam" for r in BRR_CAMPY_ANIMALS for ref in CM_REFS]
    out += [f"{BRR_MAP}/panel/bam/{r}.{CM['panel_reference']}.bam" for r in BRR_CAMPY_PANEL]
    return out


rule blank_read_removal_mapping_checks:
    """Step `mapping checks`: Campylobacter tables (campylobacter_mapping_stats.py) on a view of the Stage 3k work
    folder with the filtered BAMs and the cleaned cells, the P. ananatis tables, the Vibrio screen of the removed
    reads, and before/after tables of every check."""
    input:
        bams=brr_campy_bams(),
        pantoea=rules.blank_read_removal_pantoea.output.genome,
        vibrio=rules.blank_read_removal_vibrio_screen.output.tsv,
        cells=[f"{BRR_WORK}/runs/{BRR_M}/{r}/cells.tsv" for r in BRR_CAMPY_ANIMALS],
        script=CM_STATS,
        brr=BRR_SCRIPT,
    output:
        summary=f"{BRR_MAP}/campylobacter/campy_mapping_summary.tsv",
        carriage=f"{BRR_MAP}/campylobacter/campy_jejuni_carriage.tsv",
        targets=f"{BRR_MAP}/campylobacter/campy_amr_targets.tsv",
        alleles=f"{BRR_MAP}/campylobacter/campy_amr_alleles.tsv",
        alignments=f"{BRR_MAP}/alignments_removed.tsv",
        compare=f"{BRR_MAP}/mapping_checks_before_after.tsv",
    params:
        settings=BRR_SETTINGS,
        cm=lambda wc: CM_SETTINGS,
        view=f"{BRR_MAP}/campylobacter/view",
        out=f"{BRR_MAP}/campylobacter",
        committed=f"{BRR_SRC}/stage3k_campylobacter_mapping",
        pantoea_docs=f"{workflow.basedir}/../docs",
    log:
        f"{LOGS}/blank_read_removal/mapping_checks/tables.log",
    conda:
        "../../envs/samtools.yaml"
    shell:
        "(set -e; (head -1 {input.vibrio}; for f in {BRR_MAP}/campy/bam/*.counts.tsv {BRR_MAP}/panel/bam/*.counts.tsv "
        "{BRR_MAP}/pantoea/bam/*.counts.tsv; do tail -n +2 $f; done; tail -n +2 {input.vibrio}) > {output.alignments}; "
        "python3 -I {input.brr} campy_view '{params.settings}' '{params.cm}' {params.view} {params.out} {BRR_M} "
        "{BRR_MAP}; "
        "{BRR_NICE} python -I {input.script} {params.out}/settings.json {params.out} --summary-only; "
        "{BRR_NICE} python -I {input.script} {params.out}/settings.json {params.out}; "
        "python3 -I {input.brr} mapping_compare '{params.settings}' {params.committed} {params.out} "
        "{output.alignments} {output.compare} $(dirname {input.pantoea}) {params.pantoea_docs}) > {log} 2>&1"


# ---------------------------------------------------------------------------------------------------- figures 1, 4
# Step `figures`: Figure 1 (fig1_508) and Figure 4 (contig_marker_figure_set_b) on the cleaned cell equivalents and
# without the blank-like symbols (copies of their scripts with the triangles removed). Figures 2 and 5 are built in
# the taxonomy and resistance steps. Contig and bin values are unchanged: read removal does not touch them.
def brr_src(path):
    return f"{BRR_SRC}/{path[len('results/'):]}" if path.startswith("results/") else path


rule blank_read_removal_figures:
    input:
        s1_508=f"{workflow.basedir}/../supplement/S1_samples_508.tsv",
        tiers=rules.blank_read_removal_cells_all.output.tiers,
        fig_s1=rules.blank_read_removal_taxonomy.output.fig_s1,
        genes=brr_src(config["contig_function_counts"]["genes"]),
        by_animal=f"{CMF_SETB_DOCS}/s5e_marker_counts_by_animal.tsv",
        by_group=f"{CMF_SETB_DOCS}/s5e_marker_counts_by_host_group.tsv",
        blank=f"{CMF_SETB_DOCS}/blank2_marker_counts.tsv",
        s10c=f"{CMF_SETB_DOCS}/s10c_set_b.tsv",
        compare=f"{CMF_SETB_DOCS}/set_b_vs_bacteria_only_s10c.tsv",
        fig1_script=f"{workflow.basedir}/scripts/blank_read_removal_fig1.py",
        fig4_script=f"{workflow.basedir}/scripts/blank_read_removal_contig_marker_figure.py",
        brr=BRR_SCRIPT,
    output:
        s1_508=f"{BRRW}/figures/S1_samples_508_cells_after.tsv",
        no_blank_like=f"{BRRW}/figures/no_blank_like_animals.tsv",
        fig1_png=f"{RESULTS}/manuscript/fig1_sequencing_load_bins_508_blank_removed.png",
        fig1_pdf=f"{RESULTS}/manuscript/fig1_sequencing_load_bins_508_blank_removed.pdf",
        fig1_caption=f"{RESULTS}/manuscript/fig1_sequencing_load_bins_508_blank_removed_caption.txt",
        fig4_tsv=f"{RESULTS}/manuscript/contig_marker_figure_set_b_blank_removed.tsv",
        fig4_png=f"{RESULTS}/manuscript/contig_marker_figure_set_b_blank_removed.png",
        fig4_pdf=f"{RESULTS}/manuscript/contig_marker_figure_set_b_blank_removed.pdf",
        fig4_tests=f"{RESULTS}/manuscript/contig_marker_figure_set_b_blank_removed_tests.tsv",
        fig4_caption=f"{RESULTS}/manuscript/contig_marker_figure_set_b_blank_removed_caption.txt",
        fig4_medians=f"{RESULTS}/manuscript/contig_marker_figure_set_b_blank_removed_medians.tsv",
    params:
        settings=BRR_SETTINGS,
        fig1=json.dumps({**{k: v for k, v in json.loads(FIG1_508_SETTINGS).items() if k != "expected_flags"},
                         "caption_source": "Built from S1_samples_508.tsv with the cell equivalents of the reads "
                         "after read-level blank removal (results/blank_read_removal/cells) by the rule "
                         "blank_read_removal_figures; panel D counts the 508 bacterial analysis bins."},
                        separators=(",", ":"), ensure_ascii=True),
        fig4=json.dumps({**json.loads(CMF_SETB_SETTINGS), "expected_blank_like": {}}, separators=(",", ":"),
                        ensure_ascii=True),
    log:
        f"{LOGS}/blank_read_removal/figures.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "(set -e; python -I {input.brr} s1_copy '{params.settings}' {BRR_M} {input.s1_508} {output.s1_508}; "
        "printf 'run_accession\\tsample_id\\thost_group\\n' > {output.no_blank_like}; "
        "python -I {input.fig1_script} '{params.fig1}' {output.s1_508} {output.no_blank_like} - - "
        "{output.fig1_png} {output.fig1_pdf} {output.fig1_caption}; "
        "python -I {input.fig4_script} '{params.fig4}' {input.fig_s1} {input.genes} {input.by_animal} "
        "{input.by_group} {input.blank} {input.s10c} {input.compare} {output.no_blank_like} {output.fig4_tsv} "
        "{output.fig4_png} {output.fig4_pdf} {output.fig4_tests} {output.fig4_caption} {output.fig4_medians}"
        ") > {log} 2>&1"


# ---------------------------------------------------------------------------------------------------- report
rule blank_read_removal_report:
    """Step `report`: the manuscript numbers that read-level removal can move, before and after (the sentence list
    built from them is docs/blank_read_removal/README.md)."""
    input:
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        tiers=rules.blank_read_removal_cells_all.output.tiers,
        s3a_old=f"{workflow.basedir}/../supplement/S3a_read_profiles.tsv",
        s3a_new=rules.blank_read_removal_taxonomy.output.s3a,
        s3d=rules.blank_read_removal_taxonomy.output.s3d,
        rs_before=f"{BRR_RES}/before/read_supported_acquired/summary.tsv",
        rs_after=f"{BRR_RES}/after/read_supported_acquired/summary.tsv",
        campy_before=f"{BRR_SRC}/stage3k_campylobacter_mapping/campy_jejuni_carriage.tsv",
        campy_after=rules.blank_read_removal_mapping_checks.output.carriage,
        figures=rules.blank_read_removal_figures.output.fig1_png,
        fig5=rules.blank_read_removal_resistance.output.png,
        brr=BRR_SCRIPT,
    output:
        numbers=f"{BRRW}/manuscript_numbers_before_after.tsv",
    params:
        settings=BRR_SETTINGS,
    log:
        f"{LOGS}/blank_read_removal/report.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.brr} manuscript_numbers '{params.settings}' {input.s1} {input.tiers} {input.s3a_old} "
        "{input.s3a_new} {input.s3d} {input.rs_before} {input.rs_after} {input.campy_before} {input.campy_after} "
        "{output.numbers} > {log} 2>&1"


# ===================================================================================================================
# Cleaned data for all main-text numbers (2026-11-26, Anbu). New steps on the `safe`-cleaned reads and the cleaned
# cell equivalents of the run above: the read-level virulence screens that the first run left out, the read layer of
# the pathogen-taxa count, a cleaned S1 with load tiers, the S10 family and the per-cell values of S5, S6 and S8 on
# the cleaned denominator, the S3d version with the flagged-species shares, the cleaned profiles as S3e, the audit of
# read-derived manuscript numbers and the cleaned-against-unfiltered comparison. New files only; the contig and bin
# numerators stay as published (no reassembly, no new binning), only the cell-equivalent denominator changes.
# Target: `blank_read_removal_cleaned_all`.
# ===================================================================================================================

BRRC = f"{BRRW}/cleaned_all"
BRRC_SUP = f"{workflow.basedir}/../supplement"
BRRC_DOCS = f"{workflow.basedir}/../docs/cleaned_all_levels"
BRRC_SCRIPT = f"{workflow.basedir}/scripts/blank_read_removal_cleaned.py"
BRRC_VR = f"{BRRC}/virulence/runs"
# The three nucleotide virulence databases are re-run with KMA on the cleaned reads (about an hour for 60 animals).
# The PHI-base DIAMOND blastx of both mates is not: a full run costs about 100 hours at four threads, while the hits
# of a cleaned run are exactly the hits of the whole run minus the hits of the removed reads, because DIAMOND scores
# every query on its own (--max-target-seqs 1 --max-hsps 1). The removed reads are screened instead and subtracted,
# and the identity of the two routes is checked on `phibase_check_runs` by a full run on their cleaned reads.
BRRC_VDBS = list(VR["sequence_databases"])
# KMA indexes of the three virulence databases, built by the ad hoc Stage 3f run and imported with its results.
BRRC_KMA_DB = "/home/resi/workspace/.resi/work/birds-bat-s3f-vf-1119/db/vf"
BRRC_PHI_CHECK = ["SRR31861019", "SRR31860997"]   # LV45 (325,791 pairs) and 2A_Kuortane (557,773), the two smallest
BRRC_SETTINGS = json.dumps(
    {
        "work": BRRC, "supplement": BRRC_SUP, "docs": BRRC_DOCS, "source_results": BRR_SRC,
        "animals": BRR_ANIMALS, "blanks": BRR_BLANKS, "samples": SAMPLE_SHEET, "method": BRR_M,
        "virulence_databases": BRRC_VDBS, "phibase_check_runs": BRRC_PHI_CHECK,
        "tiers": BRR["tiers"], "work_dir": BRR_WORK, "cleaned_dir": f"{BRR['cleaned_dir']}/{BRR_M}",
        "level_comparison": config["level_comparison"], "pathogen_profile": PGP,
        "flag_fraction": 0.10, "blank_like_share": 0.50,
    },
    separators=(",", ":"),
)


def brrc_removed(run):
    return [f"{BRR_WORK}/runs/{BRR_M}/{run}/removed_{m}.fastq.gz" for m in (1, 2)]


rule blank_read_removal_virulence_kma:
    """KMA of one virulence database on the cleaned reads of one animal (same settings as rule virulence_kma)."""
    input:
        reads=[f"{BRR['cleaned_dir']}/{BRR_M}/{{run}}/{{run}}_cleaned_{m}.fastq.gz" for m in (1, 2)],
    output:
        done=f"{BRRC_VR}/{{run}}/kma_{{vdb}}/.done",
        res=f"{BRRC_VR}/{{run}}/kma_{{vdb}}/{{run}}.kma_{{vdb}}.res",
        mapstat=f"{BRRC_VR}/{{run}}/kma_{{vdb}}/{{run}}.kma_{{vdb}}.mapstat",
    wildcard_constraints:
        vdb="|".join(BRRC_VDBS),
        run="|".join(BRR_ANIMALS),
    params:
        dir=lambda wc: f"{BRRC_VR}/{wc.run}/kma_{wc.vdb}",
        reads=lambda wc, input: [os.path.abspath(p) for p in input.reads],
        db=lambda wc: f"{BRRC_KMA_DB}/{wc.vdb}/{wc.vdb}",
        opts=VR["kma_options"],
    log:
        f"{LOGS}/blank_read_removal/cleaned/{{run}}.kma_{{vdb}}.log",
    threads: BRR["threads"]
    conda:
        "../../envs/kma.yaml"
    shell:
        "{BRR_NICE} bash {TIMED_STEP} {params.dir} {wildcards.run} kma_{wildcards.vdb} {threads} tool "
        "'kma -ipe {params.reads[0]} {params.reads[1]} -t_db {params.db} -o {wildcards.run}.kma_{wildcards.vdb} "
        "{params.opts} -t $T' > {log} 2>&1"


rule blank_read_removal_phibase_removed:
    """PHI-base DIAMOND blastx of the removed mates of one animal (the subtrahend of the cleaned read layer)."""
    input:
        reads=lambda wc: brrc_removed(wc.run),
        dmnd=rules.virulence_phibase_subset.output.dmnd,
    output:
        done=f"{BRRC}/phibase_removed/{{run}}/.done",
        hits=expand(f"{BRRC}/phibase_removed/{{{{run}}}}/{{{{run}}}}.phibase_{{m}}.tsv", m=(1, 2)),
    wildcard_constraints:
        run="|".join(BRR_ANIMALS),
    params:
        dir=lambda wc: f"{BRRC}/phibase_removed/{wc.run}",
        reads=lambda wc, input: [os.path.abspath(p) for p in input.reads],
        db=lambda wc, input: os.path.abspath(input.dmnd),
    log:
        f"{LOGS}/blank_read_removal/cleaned/{{run}}.phibase_removed.log",
    threads: BRR["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "{BRR_NICE} bash {TIMED_STEP} {params.dir} {wildcards.run} phibase_removed {threads} tool "
        "'for m in 1 2; do r=$(dirname {params.reads[0]})/removed_$m.fastq.gz; "
        "diamond blastx --db {params.db} --query $r --out {wildcards.run}.phibase_$m.tsv "
        "--outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore --id 50 "
        "--evalue 1e-5 --max-target-seqs 1 --max-hsps 1 --threads $T --tmpdir $PWD -b 2 || exit 1; done' > {log} 2>&1"


rule blank_read_removal_phibase_check:
    """A full PHI-base run on the cleaned reads of one small animal, to check the subtraction."""
    input:
        reads=[f"{BRR['cleaned_dir']}/{BRR_M}/{{run}}/{{run}}_cleaned_{m}.fastq.gz" for m in (1, 2)],
        dmnd=rules.virulence_phibase_subset.output.dmnd,
    output:
        done=f"{BRRC}/phibase_check/{{run}}/.done",
        hits=expand(f"{BRRC}/phibase_check/{{{{run}}}}/{{{{run}}}}.phibase_{{m}}.tsv", m=(1, 2)),
    wildcard_constraints:
        run="|".join(BRRC_PHI_CHECK),
    params:
        dir=lambda wc: f"{BRRC}/phibase_check/{wc.run}",
        reads=lambda wc, input: [os.path.abspath(p) for p in input.reads],
        db=lambda wc, input: os.path.abspath(input.dmnd),
    log:
        f"{LOGS}/blank_read_removal/cleaned/{{run}}.phibase_check.log",
    threads: BRR["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "{BRR_NICE} bash {TIMED_STEP} {params.dir} {wildcards.run} phibase_check {threads} tool "
        "'for m in 1 2; do r=$(dirname {params.reads[0]})/{wildcards.run}_cleaned_$m.fastq.gz; "
        "diamond blastx --db {params.db} --query $r --out {wildcards.run}.phibase_$m.tsv "
        "--outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore --id 50 "
        "--evalue 1e-5 --max-target-seqs 1 --max-hsps 1 --threads $T --tmpdir $PWD -b 2 || exit 1; done' > {log} 2>&1"


rule blank_read_removal_virulence_reads:
    """The cleaned read-level virulence run directories: the KMA results of this run and the PHI-base hits of the
    whole run minus the hits of its removed reads, in the Stage 3f layout that level_comparison reads."""
    input:
        kma=expand(f"{BRRC_VR}/{{{{run}}}}/kma_{{vdb}}/.done", vdb=BRRC_VDBS),
        removed=rules.blank_read_removal_phibase_removed.output.hits,
        source=[f"{BRR_SRC}/stage3f_virulence/runs/{{run}}/phibase_reads/{{run}}.phibase_{m}.tsv" for m in (1, 2)],
        script=BRRC_SCRIPT,
    output:
        hits=expand(f"{BRRC_VR}/{{{{run}}}}/phibase_reads/{{{{run}}}}.phibase_{{m}}.tsv", m=(1, 2)),
        done=f"{BRRC_VR}/{{run}}/.sample_done",
        counts=f"{BRRC_VR}/{{run}}/phibase_subtraction.tsv",
    wildcard_constraints:
        run="|".join(BRR_ANIMALS),
    params:
        settings=BRRC_SETTINGS,
    log:
        f"{LOGS}/blank_read_removal/cleaned/{{run}}.virulence_reads.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "(set -e; python -I {input.script} phibase_subtract '{params.settings}' {wildcards.run} {output.counts}; "
        # The contig side of the virulome is the published one (nothing was reassembled), so the BLASTN and the
        # PHI-base gene steps of this run are linked in beside the cleaned read steps: level_comparison reads both
        # from the same run directory.
        "for step in " + " ".join(f"blastn_{d}" for d in BRRC_VDBS) + " phibase_genes; do "
        "  rm -f " + f"{BRRC_VR}" + "/{wildcards.run}/$step; "
        "  ln -s {BRR_SRC}/stage3f_virulence/runs/{wildcards.run}/$step "
        + f"{BRRC_VR}" + "/{wildcards.run}/$step; done) > {log} 2>&1 && touch {output.done}"


rule blank_read_removal_cleaned_reads:
    """Step `cleaned reads`: every read-level screen that the first run left out, on the cleaned reads."""
    input:
        runs=[f"{BRRC_VR}/{r}/.sample_done" for r in BRR_ANIMALS],
        check=[f"{BRRC}/phibase_check/{r}/.done" for r in BRRC_PHI_CHECK],


# The S10 family on the cleaned cell equivalents. Each script already takes its output directory as the last
# argument, so the committed rules are reused unchanged: the same settings with `samples` pointed at the cleaned
# (or, as a regression check, the unfiltered) S1, written to a directory of this step and copied to supplement/
# under `_cleaned` and `_unfiltered` names. Nothing of the published tables is read for writing.
BRRC_S10 = {
    "s10": ("supplement_s10", ["supplement_s10.py"],
            ["S10_group_comparisons.tsv", "S10_columns.tsv"]),
    "s10b": ("supplement_s10b", ["supplement_s10b.py", "supplement_s10.py"],
             ["S10b_animal_level_comparisons.tsv", "S10b_columns.tsv"]),
    "s10c": ("supplement_s10c", ["supplement_s10c.py", "supplement_s10.py"],
             ["S10c_contig_marker_comparisons.tsv", "S10c_columns.tsv"]),
    "s10d": ("supplement_s10d", ["supplement_s10d.py", "supplement_s10.py"],
             ["S10d_acquired_v5_comparisons.tsv", "S10d_columns.tsv"]),
    "s10e": ("supplement_s10e", ["supplement_s10e.py", "supplement_s10.py"],
             ["S10e_nitrogen_recycling_comparisons.tsv", "S10e_per_animal.tsv", "S10e_columns.tsv"]),
    "s10f": ("supplement_s10f", ["supplement_s10f.py", "supplement_s10.py", "supplement_s10c.py",
                                 "contig_function_counts.py"],
             ["S10f_contig_marker_comparisons_all_kept.tsv", "S10f_blank_marker_density.tsv", "S10f_columns.tsv"]),
    "s10g": ("supplement_s10g", ["supplement_s10g.py", "supplement_s10.py", "supplement_s10e.py"],
             ["S10g_nitrogen_recycling_cluster_comparisons.tsv", "S10g_per_animal.tsv", "S10g_columns.tsv"]),
}
BRRC_S10_EXTRA = {   # keys the rule file adds to the plain config block before calling the script
    "s10e": lambda: json.loads(SUP10E_SETTINGS),
    "s10f": lambda: json.loads(SUP10F_SETTINGS),
    "s10g": lambda: json.loads(SUP10G_SETTINGS),
}
BRRC_S10_OUT = [f"{BRRC_SUP}/{t[:-4]}_{v}.tsv" for _, _, tables in BRRC_S10.values() for t in tables
                for v in ("cleaned", "unfiltered")]


rule blank_read_removal_cleaned_s10:
    """Step `S10`: S10 and S10b to S10g on the cleaned cell equivalents, with the unfiltered rebuild beside them."""
    input:
        cleaned=f"{BRRC_SUP}/S1_samples_cleaned.tsv",
        unfiltered=f"{BRRC_SUP}/S1_samples_unfiltered.tsv",
        counts=[f"{BRRC}/counts/{v}/counts_by_sample.tsv" for v in ("cleaned", "unfiltered")],
        scripts=[f"{workflow.basedir}/scripts/{s}" for _, ss, _ in BRRC_S10.values() for s in ss],
    output:
        tables=BRRC_S10_OUT,
        log=f"{BRRC}/s10/versions.tsv",
    log:
        f"{LOGS}/blank_read_removal/cleaned/s10.log",
    run:
        import shutil
        os.makedirs(f"{BRRC}/s10", exist_ok=True)
        rows = []
        for key, (block, scripts, tables) in BRRC_S10.items():
            base = BRRC_S10_EXTRA[key]() if key in BRRC_S10_EXTRA else dict(config[block])
            for version, s1 in (("cleaned", input.cleaned), ("unfiltered", input.unfiltered)):
                if "counts" in base:
                    base = {**base, "counts": f"{BRRC}/counts/{version}/counts_by_sample.tsv"}
                out = f"{BRRC}/s10/{version}"
                os.makedirs(out, exist_ok=True)
                sj = f"{BRRC}/s10/{key}_{version}.json"
                with open(sj, "w") as fh:
                    json.dump({**base, "samples": os.path.abspath(s1)}, fh, separators=(",", ":"))
                helpers = " ".join(f"{workflow.basedir}/scripts/{s}" for s in scripts[1:])
                shell(f"python -I {workflow.basedir}/scripts/{scripts[0]} @{sj} {helpers} {out} "
                      f">> {log} 2>&1")
                for t in tables:
                    shutil.copyfile(f"{out}/{t}", f"{BRRC_SUP}/{t[:-4]}_{version}.tsv")
                    rows.append({"step": key, "version": version, "table": f"{t[:-4]}_{version}.tsv",
                                 "samples": os.path.relpath(s1, f"{workflow.basedir}/..")})
        with open(output.log, "w", newline="") as fh:
            w = csv.DictWriter(fh, ["step", "version", "table", "samples"], delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


BRRC_TABLES = f"{workflow.basedir}/scripts/blank_read_removal_cleaned_tables.py"
BRRC_S1_OUT = [f"{BRRC_SUP}/{n}_{v}{s}" for n in ("S1_samples", "S1_samples_508") for v in ("cleaned", "unfiltered")
               for s in (".tsv", ".columns.tsv")]
BRRC_PERCELL = ["S5e_contig_marker_counts_final", "S5f_contig_totals_final",
                "S6a_contig_coverage_per_cell_final", "S8a_contig_coverage_per_cell_final"]


rule blank_read_removal_cleaned_s1:
    """Step `S1`: S1 and S1_508 with the cleaned cell equivalents, load tiers, host-free pairs and bacterial share,
    and a copy of each as the unfiltered record."""
    input:
        s1=[f"{BRRC_SUP}/S1_samples{s}{e}" for s in ("", "_508") for e in (".tsv", ".columns.tsv")],
        s3d=f"{BRRC_SUP}/S3d_read_blank_removal.tsv",
        cells=[f"{BRR_WORK}/runs/{BRR_M}/{r}/cells.tsv" for r in BRR_ANIMALS],
        script=BRRC_TABLES,
    output:
        tables=BRRC_S1_OUT,
    params:
        settings=BRRC_SETTINGS,
    log:
        f"{LOGS}/blank_read_removal/cleaned/s1.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} s1 '{params.settings}' > {log} 2>&1"


rule blank_read_removal_cleaned_s3:
    """Step `S3`: the cleaned genus and species profiles as S3e, and the S3d version with the flagged-species
    shares before and after (the species rule of commit 46c33d1 on the unfiltered and on the cleaned profile)."""
    input:
        s3a=f"{BRRC_SUP}/S3a_read_profiles.tsv",
        cleaned=f"{BRRC_SUP}/S3a_read_profiles_blank_removed.tsv",
        s3d=f"{BRRC_SUP}/S3d_read_blank_removal.tsv",
        script=BRRC_TABLES,
    output:
        s3e=f"{BRRC_SUP}/S3e_read_profiles_cleaned.tsv",
        s3e_columns=f"{BRRC_SUP}/S3e_read_profiles_cleaned.columns.tsv",
        s3d=f"{BRRC_SUP}/S3d_read_blank_removal_v2.tsv",
        s3d_columns=f"{BRRC_SUP}/S3d_read_blank_removal_v2.columns.tsv",
    params:
        settings=BRRC_SETTINGS,
    log:
        f"{LOGS}/blank_read_removal/cleaned/s3.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} s3 '{params.settings}' > {log} 2>&1"


rule blank_read_removal_cleaned_percell:
    """Step `per cell`: the per-cell columns of S5, S6 and S8 on the cleaned denominator. The numerators (contig
    depth sums, gene counts) are the published ones: nothing was reassembled or binned again."""
    input:
        tables=[f"{BRRC_SUP}/{t}.tsv" for t in BRRC_PERCELL],
        cells=[f"{BRR_WORK}/runs/{BRR_M}/{r}/cells.tsv" for r in BRR_ANIMALS],
        script=BRRC_TABLES,
    output:
        tables=[f"{BRRC_SUP}/{t}_{v}.tsv" for t in BRRC_PERCELL for v in ("cleaned", "unfiltered")],
    params:
        settings=BRRC_SETTINGS,
    log:
        f"{LOGS}/blank_read_removal/cleaned/percell.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} percell '{params.settings}' > {log} 2>&1"


rule blank_read_removal_cleaned_counts:
    """Step `counts`: contig_function_counts rebuilt on the cleaned cell equivalents (the gene counts and depth
    sums are the published ones; only `depth_weighted_per_cell*` moves), cleaned and unfiltered side by side.
    S10c, S10e, S10f and S10g read it, and S10e checks its own per-cell figures against it."""
    input:
        s1=[f"{BRRC_SUP}/S1_samples_{v}.tsv" for v in ("cleaned", "unfiltered")],
        genes=CFC["genes"],
        summary=CFC["summary"],
        script=f"{workflow.basedir}/scripts/contig_function_counts.py",
    output:
        counts=[f"{BRRC}/counts/{v}/counts_by_sample.tsv" for v in ("cleaned", "unfiltered")],
        totals=[f"{BRRC}/counts/{v}/totals_by_sample.tsv" for v in ("cleaned", "unfiltered")],
    params:
        settings=json.dumps({"runs": BIN_RUNS, "domains": CFC["domains"],
                             "bacteria_domain": CFC["bacteria_domain"], "families": CFC["families"]},
                            separators=(",", ":")),
        asm=ASM,
        bina_runs=f"{BINA}/runs",
    log:
        f"{LOGS}/blank_read_removal/cleaned/counts.log",
    run:
        for s1, counts, totals in zip(input.s1, output.counts, output.totals):
            os.makedirs(os.path.dirname(counts), exist_ok=True)
            shell("python -I {input.script} '{params.settings}' " + s1 + " {input.genes} {input.summary} "
                  "{params.asm} {params.bina_runs} " + f"{counts} {totals}" + " >> {log} 2>&1")


# ------------------------------------------------------------------- the read layer: level_comparison, pathogens
BRRC_LC = f"{BRRC}/level_comparison"
BRRC_LC_RES = f"{BRRC}/results_cleaned"          # results root with the cleaned Stage 3b tables
BRRC_LC_TABLES = ["genes.tsv", "by_sample.tsv", "by_host_group.tsv", "summary.tsv"]


rule blank_read_removal_cleaned_level_comparison:
    """Step `level comparison`: reads, contigs and bins of the resistome and the virulome on the cleaned reads and
    the cleaned cell equivalents. This is the read-level virulence count that the first run left out: the KMA
    results come from blank_read_removal_virulence_kma and the PHI-base hits from the subtraction, the Stage 3b
    resistance tables from blank_read_removal_resistance_tables (`after`), and the contig and bin levels are the
    published ones. Run `unfiltered` beside it as a regression check against results/level_comparison."""
    input:
        virulence=[f"{BRRC_VR}/{r}/.sample_done" for r in BRR_ANIMALS],
        reads=[f"{BRR_RES}/after/stage3b_reads_{s}/hits_card_internal.tsv" for s in MC_SETS],
        samples=[f"{BRR_RES}/after/stage3b_reads_{s}/samples.tsv" for s in MC_SETS],
        curation="config/megares_curation.tsv",
        meta=rules.virulence_phibase_subset.output.meta,
        faa=rules.virulence_phibase_subset.output.faa,
        gutrel=rules.virulence_lens_gutrel_homologs.output.hits,
        labels=rules.contig_domain_table.output.labels,
        script=f"{workflow.basedir}/scripts/level_comparison.py",
        merge=f"{workflow.basedir}/scripts/bacteria_only_merge.py",
    output:
        tables=[f"{BRRC_LC}/{v}/{t}" for v in ("cleaned", "unfiltered") for t in BRRC_LC_TABLES],
    params:
        settings=LC_SETTINGS,
        runs=" ".join(VL_RUNS),
    log:
        f"{LOGS}/blank_read_removal/cleaned/level_comparison.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "(set -e; "
        # A results root whose Stage 3b read tables are the cleaned ones; everything else is the published tree.
        "rm -rf {BRRC_LC_RES}; mkdir -p {BRRC_LC_RES}; "
        "for d in {BRR_SRC}/*; do ln -s $d {BRRC_LC_RES}/$(basename $d); done; "
        "for s in " + " ".join(MC_SETS) + "; do suffix=$(echo _$s | sed 's/_mallard$//'); "
        "  rm -f {BRRC_LC_RES}/stage3b_reads$suffix; "
        "  ln -s $PWD/{BRR_RES}/after/stage3b_reads_$s {BRRC_LC_RES}/stage3b_reads$suffix; done; "
        "for v in cleaned unfiltered; do "
        "  if [ $v = cleaned ]; then res=$PWD/{BRRC_LC_RES}; vr=$PWD/{BRRC}/virulence; "
        "  else res={BRR_SRC}; vr={BRR_SRC}/stage3f_virulence; fi; "
        "  for layer in all bacteria_only; do mkdir -p {BRRC_LC}/$v/.layers/$layer; done; "
        "  printf '%s\\n' {params.runs} > {BRRC_LC}/$v/runs.txt; "
        "  for layer in all bacteria_only; do "
        "    if [ $layer = all ]; then cd_labels=none; else cd_labels={input.labels}; fi; "
        "    python -I {input.script} $res {input.curation} $vr {BINA} {ASM} {input.meta} {input.faa} "
        "      {input.gutrel} '{params.settings}' {BRRC_LC}/$v/runs.txt {BRRC_LC}/$v/.layers/$layer $cd_labels; "
        "  done; "
        "  for spec in {LC_MERGE_SPECS}; do name=${{spec%%:*}}; keys=${{spec#*:}}; "
        "    python -I {input.merge} {BRRC_LC}/$v/.layers/all/$name {BRRC_LC}/$v/.layers/bacteria_only/$name "
        "      $keys {BRRC_LC}/$v/$name {BRRC_LC}/$v/.layers/changes.$name; done; "
        "done) > {log} 2>&1"


rule blank_read_removal_cleaned_pathogens:
    """Step `pathogens`: the read layer of the 152 pathogen taxa on the cleaned Bracken profiles (the bin side is
    unchanged: nothing was binned again). `unfiltered` beside it reproduces results/pathogen_profile."""
    input:
        bracken=[f"{BRR_WORK}/runs/{BRR_M}/{r}/bracken_kept_S.tsv" for r in BRR_ANIMALS],
        profile=f"{BRR_SRC}/pathogen_profile/pathogen_profile.tsv",
        reads=f"{BRR_SRC}/pathogen_profile/pathogen_profile_reads.tsv",
        s3e=f"{BRRC_SUP}/S3e_read_profiles_cleaned.tsv",
        s3a=f"{BRRC_SUP}/S3a_read_profiles.tsv",
        script=BRRC_TABLES,
    output:
        groups=f"{BRRC}/pathogens/pathogen_profile_reads_cleaned.tsv",
        summary=f"{BRRC}/pathogens/pathogen_levels_cleaned.tsv",
    params:
        settings=BRRC_SETTINGS,
    log:
        f"{LOGS}/blank_read_removal/cleaned/pathogens.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} pathogens '{params.settings}' {output.groups} {output.summary} > {log} 2>&1"


# ---------------------------------------------------------------- the audit and the cleaned/unfiltered comparison
BRRC_PAIRS = f"{BRRC}/comparison/pairs.tsv"
# label, unfiltered file, cleaned file, key columns (empty = row order)
BRRC_PAIR_LIST = [
    ("S1_samples", f"{BRRC_SUP}/S1_samples_unfiltered.tsv", f"{BRRC_SUP}/S1_samples_cleaned.tsv", "run_accession"),
    ("S1_samples_508", f"{BRRC_SUP}/S1_samples_508_unfiltered.tsv", f"{BRRC_SUP}/S1_samples_508_cleaned.tsv",
     "run_accession"),
    ("S3a/S3e read profiles", f"{BRRC_SUP}/S3a_read_profiles.tsv", f"{BRRC_SUP}/S3e_read_profiles_cleaned.tsv",
     "run_accession,rank,taxid"),
    ("S5e contig markers", f"{BRRC_SUP}/S5e_contig_marker_counts_final_unfiltered.tsv",
     f"{BRRC_SUP}/S5e_contig_marker_counts_final_cleaned.tsv", "run_accession,family_id,length_tier"),
    ("S5f contig totals", f"{BRRC_SUP}/S5f_contig_totals_final_unfiltered.tsv",
     f"{BRRC_SUP}/S5f_contig_totals_final_cleaned.tsv", "run_accession,length_tier"),
    ("S6a contig coverage per cell", f"{BRRC_SUP}/S6a_contig_coverage_per_cell_final_unfiltered.tsv",
     f"{BRRC_SUP}/S6a_contig_coverage_per_cell_final_cleaned.tsv", "run_accession,category,gene"),
    ("S7j host disease", f"{BRRC_SUP}/S7j_host_disease_all_unfiltered.tsv",
     f"{BRRC_SUP}/S7j_host_disease_all_cleaned.tsv", "run_accession,taxon,rank"),
    ("S8a contig coverage per cell", f"{BRRC_SUP}/S8a_contig_coverage_per_cell_final_unfiltered.tsv",
     f"{BRRC_SUP}/S8a_contig_coverage_per_cell_final_cleaned.tsv", "run_accession,gene"),
    ("S8a acquired three levels", f"{BRRC_SUP}/S8a_acquired_three_levels_final.tsv",
     f"{BRRC_SUP}/S8a_acquired_three_levels_blank_removed.tsv", "run_accession,gene"),
    ("S8b acquired by host group", f"{BRRC_SUP}/S8b_acquired_by_host_group_final.tsv",
     f"{BRRC_SUP}/S8b_acquired_by_host_group_blank_removed.tsv", "host_group,gene"),
] + [(t.split("_")[0] + " " + t.split("_", 1)[1][:-4].replace("_", " "),
      f"{BRRC_SUP}/{t[:-4]}_unfiltered.tsv", f"{BRRC_SUP}/{t[:-4]}_cleaned.tsv", "")
     for _, _, tables in BRRC_S10.values() for t in tables if not t.endswith("_columns.tsv")] + [
    ("level comparison by sample", f"{BRRC_LC}/unfiltered/by_sample.tsv", f"{BRRC_LC}/cleaned/by_sample.tsv",
     "run_accession,gene_set"),
    ("level comparison by host group", f"{BRRC_LC}/unfiltered/by_host_group.tsv",
     f"{BRRC_LC}/cleaned/by_host_group.tsv", "host_group,gene_set"),
    ("level comparison summary", f"{BRRC_LC}/unfiltered/summary.tsv", f"{BRRC_LC}/cleaned/summary.tsv",
     "host_group,gene_set"),
    ("pathogen taxa levels", f"{BRRC}/pathogens/pathogen_levels_cleaned.tsv",
     f"{BRRC}/pathogens/pathogen_levels_cleaned.tsv", "label,rank"),
]


rule blank_read_removal_cleaned_comparison:
    """Step `comparison`: every cell that moves by more than rounding between the unfiltered and the cleaned
    version, the test or call it feeds, and whether a p value, a Holm result, a call or a median changes."""
    input:
        s1=BRRC_S1_OUT,
        s3=f"{BRRC_SUP}/S3e_read_profiles_cleaned.tsv",
        percell=[f"{BRRC_SUP}/{t}_{v}.tsv" for t in BRRC_PERCELL for v in ("cleaned", "unfiltered")],
        s10=BRRC_S10_OUT,
        level=[f"{BRRC_LC}/{v}/{t}" for v in ("cleaned", "unfiltered") for t in BRRC_LC_TABLES],
        pathogens=f"{BRRC}/pathogens/pathogen_levels_cleaned.tsv",
        audit=f"{BRRC_DOCS}/read_derived_numbers.tsv",
        script=BRRC_TABLES,
    output:
        cells=f"{BRRC_DOCS}/cleaned_vs_unfiltered_cells.tsv",
        summary=f"{BRRC_DOCS}/cleaned_vs_unfiltered.tsv",
    params:
        settings=BRRC_SETTINGS,
        pairs=BRRC_PAIRS,
    log:
        f"{LOGS}/blank_read_removal/cleaned/comparison.log",
    conda:
        "../../envs/treeplot.yaml"
    run:
        os.makedirs(os.path.dirname(params.pairs), exist_ok=True)
        with open(params.pairs, "w") as fh:
            for row in BRRC_PAIR_LIST:
                fh.write("\t".join(row) + "\n")
        shell("python -I {input.script} comparison '{params.settings}' {params.pairs} {output.cells} "
              "{output.summary} > {log} 2>&1")


rule blank_read_removal_cleaned_coverage:
    """Step `coverage` (D8): the pipeline coverage audit extended with the files of this step. The existing rows
    are kept as they are; only new rows are appended, and the README gets a section."""
    input:
        comparison=rules.blank_read_removal_cleaned_comparison.output,
        coverage=f"{workflow.basedir}/../docs/pipeline_coverage.tsv",
        script=BRRC_TABLES,
    output:
        rows=f"{BRRC}/coverage/new_rows.tsv",
        coverage=f"{BRRC}/coverage/pipeline_coverage.tsv",
    params:
        settings=BRRC_SETTINGS,
        commit="this commit|2026-11-26|pipeline: cleaned data for all main-text numbers",
    log:
        f"{LOGS}/blank_read_removal/cleaned/coverage.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        # Idempotent: the rows this step added are dropped from the base before the new ones are appended, so a
        # rerun of the rule gives the same file whether or not docs/pipeline_coverage.tsv already carries them.
        "(set -e; python -I {input.script} coverage '{params.settings}' '{params.commit}' {output.rows}; "
        "grep -v -F 'cleaned-data step of 2026-11-26' {input.coverage} "
        "  | grep -v -F 'results/blank_read_removal/cleaned_all/' > {output.coverage}; "
        "tail -n +2 {output.rows} >> {output.coverage}) > {log} 2>&1"


rule blank_read_removal_cleaned_all:
    """Step `cleaned all`: everything above."""
    input:
        reads=rules.blank_read_removal_cleaned_reads.input,
        comparison=rules.blank_read_removal_cleaned_comparison.output,
        coverage=rules.blank_read_removal_cleaned_coverage.output,
