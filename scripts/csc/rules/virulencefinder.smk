"""CSC route: CGE VirulenceFinder as the fifth virulence database (Anbu 2026-12-04), in the screens job.

Per sample and per database of virulencefinder_db 2.1.0 (8 FASTA files, one rule each so they run side by side):
VirulenceFinder (Tykky environment `virulencefinder`, `python -m virulencefinder` through hostexec: scripts/csc/run_virulencefinder.sh) on the same contigs >= 500 bp
as the other contig screens (Stage 3c megahit/asm/<s>.contigs.fa of the screens job), at the tool's default cut-offs
(identity >= 90 %, coverage >= 60 %). Set B (Kraken2 bacteria + unclassified) and the bins are applied in the tables,
as for every other contig screen (scripts/csc/contig_tables.py: domain and bin columns). One merged table per sample:
results/public_bats_csc/stage3f_virulence/runs/<s>/virulencefinder/hits.tsv (scripts/csc/virulencefinder_hits.py, from each
run's data.json).
No read-level screen. The first manuscript's rules are not changed (CSC route only).
"""
CSC_VF_DBS = ["virulence_ecoli", "virulence_ent", "virulence_entfm_entls", "listeria", "s.aureus_exoenzyme",
              "s.aureus_hostimm", "s.aureus_toxin", "stx"]
CSC_VF_DB = as_db("virulencefinder_db")


rule csc_virulencefinder_db:
    input:
        contigs=lambda wc: as_contigs(wc.run),
        script=f"{workflow.basedir}/run_virulencefinder.sh",
    output:
        done=f"{VRW}/runs/{{run}}/virulencefinder/{{vfdb}}/.done",
    wildcard_constraints:
        run=PB_RUN,
        vfdb="|".join(d.replace(".", r"\.") for d in CSC_VF_DBS),
    params:
        dir=lambda wc: f"{VRW}/runs/{wc.run}/virulencefinder/{wc.vfdb}",
        db=CSC_VF_DB,
    log:
        f"{LOGS}/virulence/{{run}}.virulencefinder_{{vfdb}}.log",
    benchmark:
        f"{BENCH}/virulence/{{run}}.virulencefinder_{{vfdb}}.tsv"
    threads: 1
    shell:
        "(set -e; rm -rf {params.dir}; bash {input.script} {input.contigs} {params.db} {wildcards.vfdb} {params.dir}; "
        "touch {output.done}) > {log} 2>&1"


rule csc_virulencefinder:
    input:
        runs=expand(f"{VRW}/runs/{{run}}/virulencefinder/{{vfdb}}/.done", vfdb=CSC_VF_DBS, allow_missing=True),
        script=f"{workflow.basedir}/virulencefinder_hits.py",
    output:
        hits=f"{VRW}/runs/{{run}}/virulencefinder/hits.tsv",
        done=f"{VRW}/runs/{{run}}/virulencefinder/.done",
    wildcard_constraints:
        run=PB_RUN,
    params:
        dirs=lambda wc: " ".join(f"{VRW}/runs/{wc.run}/virulencefinder/{d}" for d in CSC_VF_DBS),
    log:
        f"{LOGS}/virulence/{{run}}.virulencefinder.log",
    shell:
        "(python -I {input.script} {output.hits} {params.dirs} && touch {output.done}) > {log} 2>&1"
