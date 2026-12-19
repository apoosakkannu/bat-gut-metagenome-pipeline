"""Resistance and virulence screens of the public bats (CSC route, second paper): the Stage 3b read screens
(reads_resistance_*), the Stage 3c contig screens (assembly_* after MEGAHIT) and the Stage 3f virulence screens
(virulence_*), with their rules, settings and output layout unchanged, run on public bat samples.

The screen rules find a run's reads at reads_profile.hostfree_dirs/<run>/<run>_hostfree_{1,2}.fastq.gz and its
contigs at {ASW}/runs/<run>/megahit/asm/<run>.contigs.fa. For a public bat sample this module provides both:
  public_bats_keep_reads     copies the sample's reads as MEGAHIT used them (in the CSC route the host-free pairs of
                             the host removal step) to public_bat_screens.keep_dir/<sample>/ with an md5.txt, while
                             the sample job still has them (they are temp() in public_bats.smk).
                             keep_dir must also be the first entry of reads_profile.hostfree_dirs.
  use rule ... with run=PB_RUN  every screen rule again, unchanged, but allowed for public bat names (the
                             workflow-wide constraint run=[EDS]RR[0-9]+ would otherwise exclude them). A public bat
                             sample named after its SRA run (SRR..., ERR..., batches F-J) matches both the rule and its
                             copy; a ruleorder per pair picks the copy (the same job either way; 2026-12-08).
  public_bat_screen_contigs  writes the sample's MEGAHIT contigs of at least assembly.min_contig_length (500 bp, as in
                             the first manuscript; Anbu 2026-12-03 - the public bat assembly keeps >= 200 bp) where
                             the contig screens expect them. For public bat names it outranks assembly_megahit, which
                             never runs for them. public_bat_screens.min/max_contig_length override the range for the
                             supporting-information run on contigs of 200-499 bp (run_screens.sh --short-contigs;
                             optional since 2026-12-04: no result of the paper uses contigs below 500 bp).
Target `public_bat_screens` (samples = public_bats.run_samples, or all of public_bats.samples): per sample the
Stage 3c status, the Stage 3b .sample_done and the Stage 3f .sample_done. Outputs go under paths.results_dir, i.e.
results/public_bats_csc/stage3{b,c,f}_*/runs/<sample>/ with config/csc/csc.yaml.
Target `public_bat_short_contig_screens`: only the contig screens (genes, BLAST databases, DIAMOND SARG/BacMet,
AMRFinderPlus, RGI) of the 200-499 bp contigs, in a separate results folder; supporting information only.
Not included: the per-set tables (they need cell counts, rp_cells, which the public bats do not have yet). The CSC
tables of the contig screens come from scripts/csc/contig_tables.py: every hit on set B contigs >= 500 bp (Kraken2 bacteria and
unclassified; Anbu 2026-12-04, no 1,500 bp tier), hits on other domains and the optional 200-499 bp run apart.
The screens run on every contig >= 500 bp; set B is applied to the hits, as in the first manuscript (Stage 3c).
With the plant screens (scripts/csc/rules/plant_screens.smk) the target also makes each sample's plant marker tables.
"""
PBSC = config.get("public_bat_screens", {})
PBSC_KEEP = PBSC.get("keep_dir", f"{RESULTS}/public_bat_screens/reads").rstrip("/")
PBSC_CONTIGS = PBSC.get("contigs_dir", PBR).rstrip("/")
PBSC_MIN = PBSC.get("min_contig_length", AS["min_contig_length"])
PBSC_MAX = PBSC.get("max_contig_length", 0)  # 0 = no upper limit
# true: the contig screens' Kraken2 step reuses the sample job's Kraken2 lines (public_bat_screen_kraken2) instead of
# running Kraken2 again; run_screens.sh sets it from SCREENS_KRAKEN2 of config/csc/route.env (2026-12-07).
PBSC_K2_FROM_SAMPLE = PBSC.get("kraken2_from_sample", False)


rule public_bats_keep_reads:
    """Quality-filtered reads of a public bat sample, kept for the read screens (with md5.txt for reads_profile_inputs)."""
    input:
        r1=pb_reads("trimmed", 1),
        r2=pb_reads("trimmed", 2),
    output:
        r1=f"{PBSC_KEEP}/{{run}}/{{run}}_hostfree_1.fastq.gz",
        r2=f"{PBSC_KEEP}/{{run}}/{{run}}_hostfree_2.fastq.gz",
        md5=f"{PBSC_KEEP}/{{run}}/md5.txt",
    wildcard_constraints:
        run=PB_RUN,
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.keep_reads.log",
    shell:
        "(set -e; cp {input.r1} {output.r1}.part; cp {input.r2} {output.r2}.part; "
        "mv {output.r1}.part {output.r1}; mv {output.r2}.part {output.r2}; "
        "cd $(dirname {output.md5}) && md5sum $(basename {output.r1}) $(basename {output.r2}) > md5.txt) > {log} 2>&1"


rule public_bat_screen_contigs:
    """The sample's MEGAHIT contigs >= assembly.min_contig_length (or the min/max range of the short-contig run), in the
    Stage 3c layout."""
    input:
        f"{PBSC_CONTIGS}/{{run}}/{{run}}.contigs.fa",
    output:
        done=f"{ASW}/runs/{{run}}/megahit/.done",
        contigs=f"{ASW}/runs/{{run}}/megahit/asm/{{run}}.contigs.fa",
    wildcard_constraints:
        run=PB_RUN,
    params:
        min_len=PBSC_MIN,
        max_len=PBSC_MAX,
    log:
        f"{LOGS}/assembly/{{run}}.public_bat_contigs.log",
    shell:
        "(set -e; awk -v m={params.min_len} -v x={params.max_len} 'function ok(){{return s!=\"\" && length(s)>=m && (x==0 || length(s)<=x)}} "
        "/^>/{{if(ok()) print h\"\\n\"s; h=$0; s=\"\"; next}} "
        "{{s=s $0}} END{{if(ok()) print h\"\\n\"s}}' {input} > {output.contigs}.part; "
        "mv {output.contigs}.part {output.contigs}; "
        "echo \"$(grep -c '>' {output.contigs}) contigs >= {params.min_len} bp (max {params.max_len}, 0 = none) from {input}\" > {output.done}) > {log} 2>&1"


if PBSC_K2_FROM_SAMPLE:
    # The same database and confidence in both runs (the sample job passes --confidence, assembly_kraken2 uses
    # Kraken2's default 0); otherwise a contig's line could differ between the two.
    if float(PB["kraken2_confidence"]) != 0.0:
        raise ValueError("public_bat_screens.kraken2_from_sample needs public_bats.kraken2_confidence 0.0 "
                         f"(assembly_kraken2 runs without --confidence); it is {PB['kraken2_confidence']}")

    rule public_bat_screen_kraken2:
        """Kraken2 of the screen contigs from the sample job's Kraken2 run on all contigs (scripts/csc/kraken2_subset.py):
        the files of assembly_kraken2 (contigs.tsv.gz with --use-names, report.txt, timing.tsv, .done) without a second
        Kraken2 run. Contig lines identical to a real run; the report has the same taxa, counts and tree (Kraken2 orders
        siblings with equal counts arbitrarily). docs/csc/kraken2_from_sample.md."""
        input:
            report=f"{PBSC_CONTIGS}/{{run}}/kraken2/report.txt",
            contigs=f"{PBSC_CONTIGS}/{{run}}/kraken2/contigs.tsv.gz",
            fasta=rules.public_bat_screen_contigs.output.contigs,
            script=f"{workflow.basedir}/kraken2_subset.py",
        output:
            done=f"{ASW}/runs/{{run}}/kraken2/.done",
            report=f"{ASW}/runs/{{run}}/kraken2/report.txt",
        wildcard_constraints:
            run=PB_RUN,
        params:
            dir=lambda wc: as_dir(wc.run, "kraken2"),
            report=lambda wc, input: os.path.abspath(input.report),
            contigs=lambda wc, input: os.path.abspath(input.contigs),
            fasta=lambda wc, input: os.path.abspath(input.fasta),
            script=lambda wc, input: os.path.abspath(input.script),
        log:
            f"{LOGS}/assembly/{{run}}.kraken2.log",
        benchmark:
            f"{BENCH}/assembly/{{run}}.kraken2.tsv"
        shell:
            "bash {TIMED_STEP} {params.dir} {wildcards.run} kraken2 1 rss "
            "'python -I {params.script} {params.report} {params.contigs} {params.fasta} report.txt contigs.tsv.gz' > {log} 2>&1"

    ruleorder: public_bat_screen_kraken2 > public_bat_assembly_kraken2 > assembly_kraken2


# The workflow-wide constraint run=[EDS]RR[0-9]+ (common.smk) keeps the screen rules to SRA run names. The same rules,
# unchanged except for that constraint, for public bat sample names.
use rule reads_profile_inputs as public_bat_reads_profile_inputs with:
    wildcard_constraints:
        run=PB_RUN,


use rule assembly_contig_stats as public_bat_assembly_contig_stats with:
    wildcard_constraints:
        run=PB_RUN,


use rule assembly_map as public_bat_assembly_map with:
    wildcard_constraints:
        run=PB_RUN,


use rule assembly_genes as public_bat_assembly_genes with:
    wildcard_constraints:
        run=PB_RUN,


use rule assembly_blastn as public_bat_assembly_blastn with:
    wildcard_constraints:
        run=PB_RUN,


use rule assembly_diamond as public_bat_assembly_diamond with:
    wildcard_constraints:
        run=PB_RUN,


use rule assembly_amrfinder as public_bat_assembly_amrfinder with:
    wildcard_constraints:
        run=PB_RUN,


use rule assembly_rgi as public_bat_assembly_rgi with:
    wildcard_constraints:
        run=PB_RUN,


use rule assembly_kraken2 as public_bat_assembly_kraken2 with:
    wildcard_constraints:
        run=PB_RUN,


use rule assembly_genomad as public_bat_assembly_genomad with:
    wildcard_constraints:
        run=PB_RUN,


use rule assembly_run_done as public_bat_assembly_run_done with:
    wildcard_constraints:
        run=PB_RUN,


use rule reads_resistance_kma as public_bat_reads_resistance_kma with:
    wildcard_constraints:
        run=PB_RUN,


use rule reads_resistance_bacmet as public_bat_reads_resistance_bacmet with:
    wildcard_constraints:
        run=PB_RUN,


use rule reads_resistance_args_oap as public_bat_reads_resistance_args_oap with:
    wildcard_constraints:
        run=PB_RUN,


use rule reads_resistance_sarg_positions as public_bat_reads_resistance_sarg_positions with:
    wildcard_constraints:
        run=PB_RUN,


use rule reads_resistance_run_done as public_bat_reads_resistance_run_done with:
    wildcard_constraints:
        run=PB_RUN,


use rule virulence_kma as public_bat_virulence_kma with:
    wildcard_constraints:
        run=PB_RUN,


use rule virulence_blastn as public_bat_virulence_blastn with:
    wildcard_constraints:
        run=PB_RUN,


use rule virulence_phibase_reads as public_bat_virulence_phibase_reads with:
    wildcard_constraints:
        run=PB_RUN,


use rule virulence_phibase_genes as public_bat_virulence_phibase_genes with:
    wildcard_constraints:
        run=PB_RUN,


use rule virulence_sample_done as public_bat_virulence_sample_done with:
    wildcard_constraints:
        run=PB_RUN,


# Sample names that are SRA runs (SRR..., ERR...) match both constraints: the copy is used (2026-12-08).
ruleorder: public_bat_reads_profile_inputs > reads_profile_inputs
ruleorder: public_bat_assembly_contig_stats > assembly_contig_stats
ruleorder: public_bat_assembly_map > assembly_map
ruleorder: public_bat_assembly_genes > assembly_genes
ruleorder: public_bat_assembly_blastn > assembly_blastn
ruleorder: public_bat_assembly_diamond > assembly_diamond
ruleorder: public_bat_assembly_amrfinder > assembly_amrfinder
ruleorder: public_bat_assembly_rgi > assembly_rgi
ruleorder: public_bat_assembly_kraken2 > assembly_kraken2
ruleorder: public_bat_assembly_genomad > assembly_genomad
ruleorder: public_bat_assembly_run_done > assembly_run_done
ruleorder: public_bat_reads_resistance_kma > reads_resistance_kma
ruleorder: public_bat_reads_resistance_bacmet > reads_resistance_bacmet
ruleorder: public_bat_reads_resistance_args_oap > reads_resistance_args_oap
ruleorder: public_bat_reads_resistance_sarg_positions > reads_resistance_sarg_positions
ruleorder: public_bat_reads_resistance_run_done > reads_resistance_run_done
ruleorder: public_bat_virulence_kma > virulence_kma
ruleorder: public_bat_virulence_blastn > virulence_blastn
ruleorder: public_bat_virulence_phibase_reads > virulence_phibase_reads
ruleorder: public_bat_virulence_phibase_genes > virulence_phibase_genes
ruleorder: public_bat_virulence_sample_done > virulence_sample_done
ruleorder: public_bat_screen_contigs > assembly_megahit

PBSC_SAMPLES = PB["run_samples"] or [s["sample"] for s in PB["samples"]]


rule public_bat_screens:
    """Every screen of every public bat sample of the run (public_bats.run_samples, or all)."""
    input:
        [f"{ASW}/runs/{s}/status" for s in PBSC_SAMPLES],
        [f"{RRW}/runs/{s}/.sample_done" for s in PBSC_SAMPLES],
        [f"{VRW}/runs/{s}/.sample_done" for s in PBSC_SAMPLES],
        # plant marker screens (scripts/csc/rules/plant_screens.smk, included after this module: path, not PLS)
        [f"{RESULTS}/plant_screens/runs/{s}/.sample_done" for s in PBSC_SAMPLES],
        # cells per sample for copies per cell (scripts/csc/rules/cells.smk, from ARGs-OAP stage one; path, not a rule)
        [f"{RESULTS}/stage2_cells/{s}/cells.tsv" for s in PBSC_SAMPLES],
        # CGE VirulenceFinder on the same contigs (scripts/csc/rules/virulencefinder.smk; path, not a rule)
        [f"{VRW}/runs/{s}/virulencefinder/.done" for s in PBSC_SAMPLES],


PBSC_SHORT_STEPS = ["genes"] + [f"blastn_{d}" for d in AS_BLAST] + ["diamond_sarg", "diamond_bacmet", "amrfinder", "rgi"]


rule public_bat_short_contig_screens:
    """Supporting information: the contig screens of one run's contigs in the min/max range (200-499 bp), without the
    read mapping, Kraken2 and geNomad steps of the main run."""
    input:
        [f"{ASW}/runs/{s}/{st}/.done" for s in PBSC_SAMPLES for st in PBSC_SHORT_STEPS],
