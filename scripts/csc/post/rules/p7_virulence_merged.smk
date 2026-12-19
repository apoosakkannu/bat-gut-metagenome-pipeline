"""Patch 7: CGE VirulenceFinder as a fifth source in the contig and bin virulence calls of the set (decision of
9 December), beside VFDB, Victors, the E. coli set and PHI-base. docs/csc/post/p7_virulence_merged.md.

Patch 2 keeps VirulenceFinder beside the first manuscript's four databases, in its own tables. This file merges it
into the calls, with the first manuscript's rule unchanged (identity >= 90 %, reference coverage >= 80 %: the
passes_identity90_coverage80 flag of virulencefinder/hits.tsv). No new parameter and no species condition.

  post_virulence_merged_calls     -> virulence_merged_contigs.tsv, virulence_merged_bins.tsv,
                                     virulence_merged_counts.tsv (contigs and bins called by the four databases, by
                                     VirulenceFinder, by VirulenceFinder only, and merged, per sample)
  post_virulence_merged_lens      -> virulence_lens_contigs_merged.tsv (patch 2's contig lens table + the
                                     VirulenceFinder gene / database / species-group columns + the contigs only
                                     VirulenceFinder calls)
  post_virulence_merged_families  -> virulence_families_merged.tsv (patch 2's family table + VirulenceFinder's
                                     genes, samples and contigs per family)

Nothing here is read by a running or queued sample, screens, function or GTDB-Tk job, and no existing file is
changed: the rules read patch 2's outputs and the screens outputs and write new tables beside them. Read-level
tables are not touched (VirulenceFinder has no read route). Target: post_virulence_merged.
"""
POST_VF_MERGED = True
VMW_POST = f"{O}/virulence_merged"


localrules: post_virulence_merged


rule post_virulence_merged_calls:
    """Contig and bin calls of the five sources, and the per-sample count table (virulence_merge.py calls)."""
    input:
        done=expand(f"{S3F}/runs/{{s}}/.sample_done", s=SAMPLES),
        linked=f"{O}/stage3m_binning/analysis/.runs_linked",
        sheet=f"{O}/sheet.tsv",
        labels=rules.post_contig_domain.output.labels,
        script=f"{POST}/virulence_merge.py",
    output:
        contigs=f"{VMW_POST}/virulence_merged_contigs.tsv",
        bins=f"{VMW_POST}/virulence_merged_bins.tsv",
        counts=f"{VMW_POST}/virulence_merged_counts.tsv",
    params:
        runs=" ".join(SAMPLES),
    log:
        f"{PLOGS}/virulence_merged_calls.log",
    benchmark:
        f"{PLOGS}/virulence_merged_calls.benchmark.tsv"
    shell:
        "(set -e; mkdir -p {VMW_POST}; printf '%s\\n' {params.runs} > {VMW_POST}/merged.runs; "
        "python -I {input.script} calls {S3F} {VMW_POST}/merged.runs {input.sheet} {O}/stage3m_binning/analysis "
        "{input.labels} {VMW_POST}) > {log} 2>&1"


rule post_virulence_merged_lens:
    """The contig lens table with the VirulenceFinder columns and its own contigs (virulence_merge.py lens)."""
    input:
        merged=rules.post_virulence_merged_calls.output.contigs,
        lens=rules.post_virulence_lens_tables.output.contigs,
        script=f"{POST}/virulence_merge.py",
    output:
        f"{VMW_POST}/virulence_lens_contigs_merged.tsv",
    log:
        f"{PLOGS}/virulence_merged_lens.log",
    shell:
        "python -I {input.script} lens {input.merged} {input.lens} {output} > {log} 2>&1"


rule post_virulence_merged_families:
    """The family table with VirulenceFinder's genes, samples and contigs (virulence_merge.py families)."""
    input:
        families=f"{VFAMW_POST}/virulence_families.tsv",
        vf=rules.post_virulencefinder_families.output.families,
        script=f"{POST}/virulence_merge.py",
    output:
        f"{VMW_POST}/virulence_families_merged.tsv",
    log:
        f"{PLOGS}/virulence_merged_families.log",
    shell:
        "python -I {input.script} families {input.families} {input.vf} {output} > {log} 2>&1"


rule post_virulence_merged:
    """Patch 7 target: the merged calls, the per-sample counts, the merged lens and family tables."""
    input:
        rules.post_virulence_merged_calls.output,
        rules.post_virulence_merged_lens.output,
        rules.post_virulence_merged_families.output,
