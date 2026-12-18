"""Stage 3h Campylobacter lineages and Stage 3k Campylobacter read mapping.

Stage 3h (target `campylobacter_lineages`): the Kraken2 Campylobacter (taxid 194) contigs of each mallard and
blackbird assembly are binned on their own with MetaBAT2, the bins are classified with CheckM2, and the bins of
`campylobacter.analysis_qualities` (high and medium) are compared with FastANI against every RefSeq
Campylobacter reference and with ANIb against the named species, the RM strains and each bin's top FastANI
hits. barrnap pulls the 16S genes out of the same contigs and blastn places them in SILVA 138.1 SSU Ref NR99.
Low-quality bins are listed in campylobacter_bin_quality.tsv and enter no comparison and no table.

Stage 3k (target `campylobacter_mapping`): the host-free reads of the blackbirds, mallards and the two blanks
are mapped with bowtie2 to each reference separately (one single-genome index each, so reads shared between
the C. jejuni genomes keep their MAPQ), and the carriers are mapped to the tet(O) / blaOXA-61 panel as well.
AMRFinderPlus runs on the Stage 3m analysis-set bins whose Kraken2 majority genus is Campylobacter.

Settings: `campylobacter:` and `campylobacter_mapping:` in config/config.yaml. The reference set, the bins, the
ANI results and the BAMs live in the configured work directories; the rules below rebuild every table from them
and recompute a missing intermediate in place.
"""

import csv
import json
import os

CL = config["campylobacter"]
CM = config["campylobacter_mapping"]
CLW = CL["work_dir"].rstrip("/")
CMW = CM["work_dir"].rstrip("/")
CL_OUT = f"{RESULTS}/stage3h_campylobacter_lineages"
CM_OUT = f"{RESULTS}/stage3k_campylobacter_mapping"
CL_SCRIPT = f"{workflow.basedir}/scripts/campylobacter_lineages.py"
CL_ANIB = f"{workflow.basedir}/scripts/campylobacter_anib.py"
CL_REFS = f"{workflow.basedir}/scripts/campylobacter_refs.py"
CM_STATS = f"{workflow.basedir}/scripts/campylobacter_mapping_stats.py"


def campy_runs(path):
    """<run> <sample_id> <host> of the Stage 3h / Stage 3k run list."""
    return [l.rstrip("\n").split("\t")[0] for l in open(path) if l.strip()]


CL_RUNS = campy_runs(CL["runs_tsv"])
CM_RUNS = campy_runs(CM["runs_tsv"])
CL_REUSED = CL.get("reused_bins", {})

CL_SETTINGS = json.dumps({
    "work_dir": CLW,
    "runs_tsv": CL["runs_tsv"],
    "quality": CL["quality"],
    "analysis_qualities": CL["analysis_qualities"],
    "anib_strains": CL["anib_strains"],
    "anib_top_n": CL["anib_top_n"],
    "min_contig": CL["min_contig"],
    "assembly_stats": CL["assembly_stats"],
    "clade_shares": CL["clade_shares"],
    "refs_tsv": f"{CLW}/refs/refs.tsv",
    "quality_tsv": f"{CL_OUT}/campylobacter_bin_quality.tsv",
    "analysis_bins": f"{CLW}/analysis_bins.txt",
    "silva_hits": f"{CLW}/s16/silva_hits.tsv",
    "s16_fasta": f"{CL_OUT}/campylobacter_16S.fa",
    "contig_labels": f"{CL['assembly_dir']}/{{run}}/kraken2/contigs.tsv.gz",
    "depth_override": {r: v["depth"] for r, v in CL_REUSED.items()},
}, separators=(",", ":"))

CM_SETTINGS = json.dumps({
    "work_dir": CMW,
    "runs_tsv": CM["runs_tsv"],
    "cells": CM["cells"],
    "references": CM["references"],
    "identity_filter": CM["identity_filter"],
    "mapqs": CM["mapqs"],
    "carrier_reference": CM["carrier_reference"],
    "carrier_breadth_pct": CM["carrier_breadth_pct"],
    "carrier_contig": CM["carrier_contig"],
    "targets": CM["targets"],
    "gyra_codon_86": CM["gyra_codon_86"],
    "rrna_23s_copies": CM["rrna_23s_copies"],
    "panel_reference": CM["panel_reference"],
    "panel": CM["panel"],
}, separators=(",", ":"))

CM_REFS = [r["reference"] for r in CM["references"]]


def campy_analysis_bins():
    """Stage 3h bins of the analysis-set quality classes, read from the CheckM2 report at DAG time.

    The ANI comparisons are expanded over these bins, so the quality filter reaches the DAG itself and a
    low-quality bin is never compared. Before the first CheckM2 run the report does not exist yet and the list
    is empty: run `campylobacter_bin_quality` first, then the ANI rules.
    """
    quality_report = f"{CLW}/checkm2/quality_report.tsv"
    if not os.path.exists(quality_report):
        return []
    keep, out = set(CL["analysis_qualities"]), []
    with open(quality_report, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            comp, cont = float(r["Completeness"]), float(r["Contamination"])
            for name in ("high", "medium"):
                c = CL["quality"][name]
                if comp >= c["completeness"] and cont < c["contamination"]:
                    if name in keep:
                        out.append(r["Name"])
                    break
    return sorted(out)


def campy_references():
    """Reference accessions of the Stage 3h reference set, read at DAG time (empty before the first fetch)."""
    path = f"{CLW}/refs/refs.tsv"
    if not os.path.exists(path):
        return []
    with open(path, newline="") as fh:
        return [r["accession"] for r in csv.DictReader(fh, delimiter="\t") if r["accession"]]


def campy_anib_accessions(refs):
    """References ANIb always runs against: the named species plus the configured strains."""
    path = f"{CLW}/refs/refs.tsv"
    if not os.path.exists(path):
        return []
    with open(path, newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["accession"]]
    keep = {r["accession"] for r in rows if r["class"] == "named species"}
    keep |= {r["accession"] for r in rows if any(s in r["strain"] for s in CL["anib_strains"])}
    return sorted(keep & set(refs))


CL_BINS = campy_analysis_bins()
CL_REF_ACC = campy_references()
CL_ANIB_ACC = campy_anib_accessions(CL_REF_ACC)


wildcard_constraints:
    campy_bin=r"SRR\d+_bin\.\d+",
    campy_acc=r"GC[AF]_\d+\.\d+",
    campy_ref="|".join(CM_REFS) if CM_REFS else "none",


# --------------------------------------------------------------------- Stage 3h: contigs and bins
rule campylobacter_contigs:
    """The contigs Kraken2 places in the Campylobacter lineage, and their ids."""
    input:
        report=f"{CL['assembly_dir']}/{{run}}/kraken2/report.txt",
        labels=f"{CL['assembly_dir']}/{{run}}/kraken2/contigs.tsv.gz",
        assembly=f"{CL['assembly_dir']}/{{run}}/megahit/asm/{{run}}.contigs.fa",
    output:
        ids=f"{CLW}/fa/{{run}}.ids",
        fasta=f"{CLW}/fa/{{run}}.fa",
    log:
        f"{LOGS}/campylobacter/contigs.{{run}}.log",
    shell:
        "python -I {CL_SCRIPT} contigs {input.report} {input.labels} {input.assembly} "
        "{CL[genus_taxid]} {output.ids} {output.fasta} > {log} 2>&1"


def campy_full_depth(wildcards):
    """The run's existing whole-assembly depth file, or the Stage 3c BAM it is computed from."""
    reused = CL_REUSED.get(wildcards.run)
    if reused:
        return reused["depth"]
    for d in CL["depth_dirs"]:
        p = f"{d}/{wildcards.run}.txt"
        if os.path.exists(p):
            return p
    return f"{CLW}/depth/{wildcards.run}.full.txt"


rule campylobacter_full_depth:
    """Contig depth of a run with no existing depth file, from the Stage 3c BAM (no new alignment)."""
    input:
        bam=f"{CL['assembly_dir']}/{{run}}/map/{{run}}.bam",
    output:
        f"{CLW}/depth/{{run}}.full.txt",
    log:
        f"{LOGS}/campylobacter/depth.{{run}}.log",
    conda:
        "../../envs/metabat2.yaml"
    shell:
        "nice -n {CL[nice]} jgi_summarize_bam_contig_depths --outputDepth {output} {input.bam} > {log} 2>&1"


rule campylobacter_depth:
    """That depth table restricted to the Campylobacter contigs."""
    input:
        full=campy_full_depth,
        ids=rules.campylobacter_contigs.output.ids,
    output:
        f"{CLW}/depth/{{run}}.campy.txt",
    log:
        f"{LOGS}/campylobacter/depth_campy.{{run}}.log",
    shell:
        "python -I {CL_SCRIPT} depth {input.full} {input.ids} {output} > {log} 2>&1"


rule campylobacter_metabat2:
    """MetaBAT2 on the Campylobacter contigs of one run."""
    input:
        fasta=rules.campylobacter_contigs.output.fasta,
        depth=rules.campylobacter_depth.output[0],
    output:
        bins=directory(f"{CLW}/bins/{{run}}"),
    params:
        seed=CL["metabat2_seed"],
        min_contig=CL["min_contig"],
    threads: CL["threads"]
    log:
        f"{LOGS}/campylobacter/metabat2.{{run}}.log",
    benchmark:
        f"{BENCH}/campylobacter/metabat2.{{run}}.tsv"
    conda:
        "../../envs/metabat2.yaml"
    shell:
        "mkdir -p {output.bins} && OMP_NUM_THREADS={threads} nice -n {CL[nice]} metabat2 -i {input.fasta} "
        "-a {input.depth} -o {output.bins}/bin -m {params.min_contig} -t {threads} --seed {params.seed} "
        "> {log} 2>&1 || true"


def campy_bin_dirs(_wildcards):
    """One directory per run: the re-used pilot bins where configured, the MetaBAT2 output otherwise."""
    return [CL_REUSED[r]["bins"] if r in CL_REUSED else f"{CLW}/bins/{r}" for r in CL_RUNS]


rule campylobacter_allbins:
    """Every Stage 3h bin under one name, <run>_bin.N.fa, for CheckM2."""
    input:
        bins=campy_bin_dirs,
    output:
        directory(f"{CLW}/allbins"),
    params:
        runs=CL_RUNS,
    log:
        f"{LOGS}/campylobacter/allbins.log",
    run:
        os.makedirs(output[0], exist_ok=True)
        n = 0
        for run, d in zip(params.runs, input.bins):
            for f in sorted(os.listdir(d)):
                if f.startswith("bin.") and f.endswith(".fa"):
                    link = os.path.join(output[0], f"{run}_{f}")
                    if not os.path.exists(link):
                        os.symlink(os.path.abspath(os.path.join(d, f)), link)
                    n += 1
        with open(log[0], "w") as fh:
            fh.write(f"{n} bins\n")


rule campylobacter_checkm2:
    """CheckM2 completeness and contamination of every Stage 3h bin."""
    input:
        bins=rules.campylobacter_allbins.output[0],
    output:
        report=f"{CLW}/checkm2/quality_report.tsv",
    params:
        out=f"{CLW}/checkm2",
        db=CL["checkm2_db"],
    threads: CL["threads"]
    log:
        f"{LOGS}/campylobacter/checkm2.log",
    benchmark:
        f"{BENCH}/campylobacter/checkm2.tsv"
    conda:
        "../../envs/checkm2.yaml"
    shell:
        "nice -n {CL[nice]} checkm2 predict -i {input.bins} -x fa -o {params.out} -t {threads} --force "
        "--database_path {params.db} > {log} 2>&1"


rule campylobacter_bin_quality:
    """Quality class of every Stage 3h bin and the analysis-set bin list (high and medium only)."""
    input:
        report=rules.campylobacter_checkm2.output.report,
        script=CL_SCRIPT,
    output:
        table=f"{CL_OUT}/campylobacter_bin_quality.tsv",
        listing=f"{CLW}/analysis_bins.txt",
    params:
        settings=lambda w: CL_SETTINGS,
    log:
        f"{LOGS}/campylobacter/bin_quality.log",
    shell:
        "python -I {input.script} quality {input.report} '{params.settings}' {output.table} {output.listing} "
        "> {log} 2>&1"


# --------------------------------------------------------------------- Stage 3h: references and ANI
rule campylobacter_species:
    """The NCBI Taxonomy species list of the genus and its unclassified node."""
    output:
        species=f"{CLW}/refs/species.tsv",
        subtree=f"{CLW}/refs/subtree.json",
    log:
        f"{LOGS}/campylobacter/species.log",
    shell:
        "python -I {CL_REFS} species {CLW}/refs {CL[genus_taxid]} > {log} 2>&1"


rule campylobacter_reference_genomes:
    """One RefSeq genome per named species plus every unclassified-Campylobacter assembly."""
    input:
        species=rules.campylobacter_species.output.species,
    output:
        refs=f"{CLW}/refs/refs.tsv",
        genomes=directory(f"{CLW}/refs/genomes"),
    log:
        f"{LOGS}/campylobacter/reference_genomes.log",
    shell:
        "python -I {CL_REFS} fetch {CLW}/refs {CL[unclassified_taxid]} > {log} 2>&1"


def campy_bin_fasta(wildcards):
    run = wildcards.campy_bin.split("_bin.")[0]
    name = "bin." + wildcards.campy_bin.split("_bin.")[1] + ".fa"
    if run in CL_REUSED:
        return f"{CL_REUSED[run]['bins']}/{name}"
    return f"{CLW}/bins/{run}/{name}"


rule campylobacter_fastani:
    """FastANI of one analysis-set bin against one reference."""
    input:
        bin=campy_bin_fasta,
        reference=f"{CLW}/refs/genomes/{{campy_acc}}.fna",
    output:
        f"{CLW}/ani/fastani/{{campy_bin}}__{{campy_acc}}.tsv",
    params:
        timeout=CL["ani_timeout_s"],
        tmp=f"{CLW}/tmp",
    conda:
        "../../envs/fastani.yaml"
    shell:
        r"""
        mkdir -p {params.tmp} $(dirname {output})
        t={params.tmp}/{wildcards.campy_bin}.{wildcards.campy_acc}.fa.txt
        timeout {params.timeout} nice -n {CL[nice]} fastANI -q {input.bin} -r {input.reference} -t 1 -o $t \
            > /dev/null 2>&1; rc=$?
        v=$(awk '{{printf "%s\t%s\t%s", $3, $4, $5}}' $t 2>/dev/null); rm -f $t
        st=ok
        if [ $rc -eq 0 ] && [ -z "$v" ]; then v=$(printf '\t\t'); st="no output (ANI below ~80%)"; fi
        if [ $rc -eq 124 ]; then
            printf '%s\t%s\t\t\t\ttimed out (%s s)\n' {wildcards.campy_bin} {wildcards.campy_acc} \
                {params.timeout} > {output}
        elif [ $rc -ne 0 ]; then
            printf '%s\t%s\t\t\t\tfailed rc=%s\n' {wildcards.campy_bin} {wildcards.campy_acc} $rc > {output}
        else
            printf '%s\t%s\t%s\t%s\n' {wildcards.campy_bin} {wildcards.campy_acc} "$v" "$st" > {output}
        fi
        """


rule campylobacter_anib:
    """ANIb of one analysis-set bin against one reference."""
    input:
        bin=campy_bin_fasta,
        reference=f"{CLW}/refs/genomes/{{campy_acc}}.fna",
    output:
        f"{CLW}/ani/anib/{{campy_bin}}__{{campy_acc}}.tsv",
    params:
        timeout=CL["ani_timeout_s"],
        fragment=CL["anib_fragment"],
        tmp=f"{CLW}/tmp",
    conda:
        "../../envs/blast.yaml"
    shell:
        r"""
        mkdir -p {params.tmp} $(dirname {output})
        d={params.tmp}/{wildcards.campy_bin}.{wildcards.campy_acc}
        v=$(timeout {params.timeout} nice -n {CL[nice]} python -I {CL_ANIB} {input.bin} \
            {input.reference} $(command -v blastn) $d --fragment {params.fragment}); rc=$?
        rm -rf $d
        if [ $rc -eq 124 ]; then
            printf '%s\t%s\t\t\t\ttimed out (%s s)\n' {wildcards.campy_bin} {wildcards.campy_acc} \
                {params.timeout} > {output}
        elif [ $rc -ne 0 ]; then
            printf '%s\t%s\t\t\t\tfailed rc=%s\n' {wildcards.campy_bin} {wildcards.campy_acc} $rc > {output}
        else
            printf '%s\t%s\t%s\tok\n' {wildcards.campy_bin} {wildcards.campy_acc} "$v" > {output}
        fi
        """


def campy_fastani_results(_wildcards=None):
    return [f"{CLW}/ani/fastani/{b}__{a}.tsv" for b in CL_BINS for a in CL_REF_ACC]


def campy_anib_results(_wildcards=None):
    """ANIb against the named/strain set, plus each bin's top FastANI references."""
    out = [f"{CLW}/ani/anib/{b}__{a}.tsv" for b in CL_BINS for a in CL_ANIB_ACC]
    named = set(CL_ANIB_ACC)
    for b in CL_BINS:
        scored = []
        for a in CL_REF_ACC:
            p = f"{CLW}/ani/fastani/{b}__{a}.tsv"
            if not os.path.exists(p):
                continue
            f = open(p).read().rstrip("\n").split("\t")
            if len(f) > 2 and f[2]:
                scored.append((float(f[2]), a))
        for _v, a in sorted(scored, reverse=True)[:CL["anib_top_n"]]:
            if a not in named:
                out.append(f"{CLW}/ani/anib/{b}__{a}.tsv")
    return sorted(set(out))


# --------------------------------------------------------------------- Stage 3h: 16S
rule campylobacter_barrnap:
    """barrnap rRNA genes on the Campylobacter contigs of one run."""
    input:
        fasta=rules.campylobacter_contigs.output.fasta,
    output:
        gff=f"{CLW}/s16/{{run}}.gff",
        rrna=f"{CLW}/s16/{{run}}.rrna.fa",
    threads: CL["threads"]
    log:
        f"{LOGS}/campylobacter/barrnap.{{run}}.log",
    conda:
        "../../envs/barrnap.yaml"
    shell:
        "nice -n {CL[nice]} barrnap --kingdom {CL[barrnap_kingdom]} --threads {threads} "
        "--outseq {output.rrna} {input.fasta} > {output.gff} 2> {log}"


rule campylobacter_silva_db:
    """SILVA SSU Ref NR99 as a blastn database (U -> T)."""
    input:
        fasta=CL["silva_fasta"],
    output:
        fasta=f"{CLW}/silva/silva.fa",
        db=f"{CLW}/silva/silva.nin",
    params:
        prefix=f"{CLW}/silva/silva",
    log:
        f"{LOGS}/campylobacter/silva_db.log",
    conda:
        "../../envs/blast.yaml"
    shell:
        "zcat {input.fasta} | awk '/^>/{{print;next}}{{gsub(/U/,\"T\");gsub(/u/,\"t\");print}}' "
        "> {output.fasta} && nice -n {CL[nice]} makeblastdb -in {output.fasta} -dbtype nucl "
        "-out {params.prefix} > {log} 2>&1"


rule campylobacter_16s_fasta:
    """The 16S sequences of every run in one FASTA, labelled by sample, locus, bin and barrnap completeness."""
    input:
        gff=expand(f"{CLW}/s16/{{run}}.gff", run=CL_RUNS),
        rrna=expand(f"{CLW}/s16/{{run}}.rrna.fa", run=CL_RUNS),
        bins=campy_bin_dirs,
        script=CL_SCRIPT,
    output:
        f"{CL_OUT}/campylobacter_16S.fa",
    log:
        f"{LOGS}/campylobacter/16s_fasta.log",
    shell:
        "python -I {input.script} s16fasta {CL[runs_tsv]} {CLW}/bins {CLW}/s16 {output} > {log} 2>&1"


rule campylobacter_silva_hits:
    """blastn of those 16S sequences against SILVA."""
    input:
        fasta=rules.campylobacter_16s_fasta.output[0],
        db=rules.campylobacter_silva_db.output.db,
    output:
        f"{CLW}/s16/silva_hits.tsv",
    params:
        prefix=f"{CLW}/silva/silva",
        max_target=CL["silva_max_target_seqs"],
    threads: CL["threads"]
    log:
        f"{LOGS}/campylobacter/silva_hits.log",
    conda:
        "../../envs/blast.yaml"
    shell:
        "nice -n {CL[nice]} blastn -query {input.fasta} -db {params.prefix} -num_threads {threads} "
        "-max_target_seqs {params.max_target} -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart "
        "qend sstart send evalue bitscore qlen slen stitle' -out {output} > {log} 2>&1"


rule campylobacter_lineage_tables:
    """Stage 3h tables: analysis-set bins, their ANI comparisons and the 16S placements."""
    input:
        quality=rules.campylobacter_bin_quality.output.table,
        listing=rules.campylobacter_bin_quality.output.listing,
        refs=f"{CLW}/refs/refs.tsv",
        fastani=campy_fastani_results,
        anib=campy_anib_results,
        s16=rules.campylobacter_16s_fasta.output[0],
        hits=rules.campylobacter_silva_hits.output[0],
        script=CL_SCRIPT,
    output:
        bins=f"{CL_OUT}/campylobacter_bins.tsv",
        ani=f"{CL_OUT}/campylobacter_bin_ani.tsv",
        s16=f"{CL_OUT}/campylobacter_16S_silva.tsv",
    params:
        settings=lambda w: CL_SETTINGS,
    log:
        f"{LOGS}/campylobacter/lineage_tables.log",
    shell:
        "python -I {input.script} tables '{params.settings}' {output.bins} {output.ani} {output.s16} "
        "> {log} 2>&1"


rule campylobacter_lineages:
    """Stage 3h target."""
    input:
        rules.campylobacter_lineage_tables.output,
        rules.campylobacter_bin_quality.output.table,


# --------------------------------------------------------------------- Stage 3k: read mapping
rule campylobacter_map_index:
    """One bowtie2 index per reference (never a combined index) and its FASTA index."""
    input:
        fasta=f"{CMW}/refs/{{campy_ref}}.fna",
    output:
        done=touch(f"{CMW}/idx/{{campy_ref}}.done"),
        fai=f"{CMW}/refs/{{campy_ref}}.fna.fai",
    params:
        prefix=f"{CMW}/idx/{{campy_ref}}",
    threads: CM["threads"]
    log:
        f"{LOGS}/campylobacter_mapping/build.{{campy_ref}}.log",
    conda:
        "../../envs/bowtie2.yaml"
    shell:
        "nice -n {CM[nice]} bowtie2-build --threads {threads} {input.fasta} {params.prefix} > {log} 2>&1 "
        "&& samtools faidx {input.fasta}"


def campy_hostfree(wildcards):
    for d in CM["hostfree_dirs"]:
        p = f"{d}/{wildcards.run}"
        if os.path.exists(f"{p}/.complete"):
            return [f"{p}/{wildcards.run}_hostfree_1.fastq.gz", f"{p}/{wildcards.run}_hostfree_2.fastq.gz"]
    raise WorkflowError(f"no host-free reads for {wildcards.run} in campylobacter_mapping.hostfree_dirs")


rule campylobacter_map:
    """One run's host-free reads against one reference, primary alignments sorted and indexed."""
    input:
        reads=campy_hostfree,
        index=f"{CMW}/idx/{{campy_ref}}.done",
    output:
        bam=f"{CMW}/bam/{{run}}.{{campy_ref}}.bam",
        bai=f"{CMW}/bam/{{run}}.{{campy_ref}}.bam.bai",
    params:
        prefix=f"{CMW}/idx/{{campy_ref}}",
        tmp=f"{CMW}/tmp/{{run}}.{{campy_ref}}",
        args=CM["bowtie2_args"],
    threads: CM["threads"]
    log:
        f"{LOGS}/campylobacter_mapping/bt2.{{run}}.{{campy_ref}}.log",
    benchmark:
        f"{BENCH}/campylobacter_mapping/bt2.{{run}}.{{campy_ref}}.tsv"
    conda:
        "../../envs/bowtie2.yaml"
    shell:
        "mkdir -p $(dirname {params.tmp}) && nice -n {CM[nice]} bowtie2 {params.args} -p {threads} "
        "-x {params.prefix} -1 {input.reads[0]} -2 {input.reads[1]} --no-unal 2> {log} "
        "| nice -n {CM[nice]} samtools sort -m 1G -T {params.tmp} -o {output.bam} - "
        "&& samtools index {output.bam}"


rule campylobacter_panel_index:
    """bowtie2 index of the tet(O) / blaOXA-61 panel."""
    input:
        fasta=f"{CMW}/refs/{CM['panel_reference']}.fna",
    output:
        done=touch(f"{CMW}/idx/{CM['panel_reference']}.done"),
        fai=f"{CMW}/refs/{CM['panel_reference']}.fna.fai",
    params:
        prefix=f"{CMW}/idx/{CM['panel_reference']}",
    threads: CM["threads"]
    log:
        f"{LOGS}/campylobacter_mapping/build.panel.log",
    conda:
        "../../envs/bowtie2.yaml"
    shell:
        "nice -n {CM[nice]} bowtie2-build --threads {threads} {input.fasta} {params.prefix} > {log} 2>&1 "
        "&& samtools faidx {input.fasta}"


rule campylobacter_panel_map:
    """A carrier's host-free reads against the panel."""
    input:
        reads=campy_hostfree,
        index=rules.campylobacter_panel_index.output.done,
    output:
        bam=f"{CMW}/panel/{{run}}.bam",
        bai=f"{CMW}/panel/{{run}}.bam.bai",
    params:
        prefix=f"{CMW}/idx/{CM['panel_reference']}",
        tmp=f"{CMW}/tmp/panel.{{run}}",
        args=CM["bowtie2_args"],
    threads: CM["threads"]
    log:
        f"{LOGS}/campylobacter_mapping/panel.{{run}}.log",
    conda:
        "../../envs/bowtie2.yaml"
    shell:
        "mkdir -p $(dirname {params.tmp}) && nice -n {CM[nice]} bowtie2 {params.args} -p {threads} "
        "-x {params.prefix} -1 {input.reads[0]} -2 {input.reads[1]} --no-unal 2> {log} "
        "| nice -n {CM[nice]} samtools sort -m 1G -T {params.tmp} -o {output.bam} - "
        "&& samtools index {output.bam}"


def campy_carriers(_wildcards=None):
    """Carrier runs of the previous summary pass, so the panel BAMs are built only for them."""
    p = f"{CM_OUT}/carriers.txt"
    return [l.strip() for l in open(p)] if os.path.exists(p) else []


rule campylobacter_mapping_summary:
    """Per sample x reference x MAPQ table and the C. jejuni carriage call."""
    input:
        bam=expand(f"{CMW}/bam/{{run}}.{{campy_ref}}.bam", run=CM_RUNS, campy_ref=CM_REFS),
        fai=expand(f"{CMW}/refs/{{campy_ref}}.fna.fai", campy_ref=CM_REFS),
        script=CM_STATS,
    output:
        summary=f"{CM_OUT}/campy_mapping_summary.tsv",
        carriage=f"{CM_OUT}/campy_jejuni_carriage.tsv",
        references=f"{CM_OUT}/campy_references.tsv",
        carriers=f"{CM_OUT}/carriers.txt",
    params:
        settings=lambda w: CM_SETTINGS,
        json=f"{CM_OUT}/settings.json",
    log:
        f"{LOGS}/campylobacter_mapping/summary.log",
    conda:
        "../../envs/samtools.yaml"
    shell:
        "mkdir -p {CM_OUT} && printf '%s' '{params.settings}' > {params.json} && "
        "nice -n {CM[nice]} python -I {input.script} {params.json} {CM_OUT} --summary-only > {log} 2>&1"


rule campylobacter_mapping_targets:
    """AMR target coverage and the gyrA / 23S allele counts of the carriers."""
    input:
        summary=rules.campylobacter_mapping_summary.output.summary,
        carriers=rules.campylobacter_mapping_summary.output.carriers,
        panel=lambda w: expand(f"{CMW}/panel/{{run}}.bam", run=campy_carriers()),
        panel_fai=f"{CMW}/refs/{CM['panel_reference']}.fna.fai",
        script=CM_STATS,
    output:
        targets=f"{CM_OUT}/campy_amr_targets.tsv",
        alleles=f"{CM_OUT}/campy_amr_alleles.tsv",
    params:
        json=f"{CM_OUT}/settings.json",
    log:
        f"{LOGS}/campylobacter_mapping/targets.log",
    conda:
        "../../envs/samtools.yaml"
    shell:
        "nice -n {CM[nice]} python -I {input.script} {params.json} {CM_OUT} > {log} 2>&1"


rule campylobacter_bin_amrfinder_one:
    """AMRFinderPlus on one Stage 3h analysis-set bin."""
    input:
        bin=campy_bin_fasta,
        listing=rules.campylobacter_bin_quality.output.listing,
    output:
        f"{CM_OUT}/amrfinder/{{campy_bin}}.tsv",
    params:
        db=CM["amrfinder_db"],
        organism=CM["amrfinder_organism"],
    threads: CM["threads"]
    log:
        f"{LOGS}/campylobacter_mapping/amrfinder.{{campy_bin}}.log",
    conda:
        "../../envs/amrfinderplus.yaml"
    shell:
        "nice -n {CM[nice]} amrfinder -n {input.bin} --organism {params.organism} --plus -d {params.db} "
        "--threads {threads} --name {wildcards.campy_bin} -o {output} > {log} 2>&1"


rule campylobacter_bin_amrfinder:
    """Those per-bin tables in one file, with a line for every bin that has no hit."""
    input:
        tables=expand(f"{CM_OUT}/amrfinder/{{campy_bin}}.tsv", campy_bin=CL_BINS),
        script=CL_SCRIPT,
    output:
        f"{CM_OUT}/campy_bin_amrfinder.tsv",
    params:
        note=f"no AMRFinderPlus hits (--organism {CM['amrfinder_organism']} --plus)",
        folder=f"{CM_OUT}/amrfinder",
    log:
        f"{LOGS}/campylobacter_mapping/bin_amrfinder.log",
    shell:
        "python -I {input.script} amrtable {CL[runs_tsv]} {params.folder} {output} '{params.note}' "
        "> {log} 2>&1"


rule campylobacter_mapping:
    """Stage 3k target."""
    input:
        rules.campylobacter_mapping_summary.output,
        rules.campylobacter_mapping_targets.output,
        rules.campylobacter_bin_amrfinder.output,
