"""Blank audit in two parts, target `blank_audit_parts`.

Part 1, genes: every KEGG ortholog and CAZyme family on the kept contigs (>= 1.5 kb) of the extraction blank that has
such contigs (Blank2; Blank3 has none), its genes per Mb of kept contigs, the per-animal median of each host group and
a flag per animal x feature when the blank density is >= 10% of the animal's; plus the resistance-category and
virulence (database x lens) rows and flags of `blank_audit`, read level and contigs.
Part 2, bins: every bacterial analysis bin, flagged when its GTDB genus is one of the genera that dominate the blanks
and its animal is below 80 cell equivalents or has a blank-like read profile (blank genera >= 50% of bacterial reads).
Definitions in workflow/scripts/blank_audit_parts.py. Settings are fixed here (no config block).
Run: `--allowed-rules blank_audit_parts --nolock`.
"""

BAP_SETTINGS = {
    "flag_fraction": 0.10,
    "blank_genera": ["Bradyrhizobium", "Ralstonia", "Pseudomonas", "Stutzerimonas", "Cutibacterium", "Dermacoccus",
                     "Chryseobacterium"],
    "min_cells": 80,
    "blank_like_share": 0.50,
}
BAP_SUPP = f"{workflow.basedir}/../supplement"


rule blank_audit_parts:
    """blank_audit_part1_genes.tsv, blank_audit_part1_flags.tsv.gz, blank_audit_part2_bins.tsv (blank_audit_parts.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules blank_audit_parts` builds from the existing tables.
        s1=f"{BAP_SUPP}/S1_samples.tsv",
        s3a=f"{BAP_SUPP}/S3a_read_profiles.tsv",
        s4=f"{BAP_SUPP}/S4_bins.tsv",
        animal_summary=f"{RESULTS}/contig_function/summary_by_sample.tsv",
        animal_kos=f"{RESULTS}/contig_function/kegg_ko_by_sample.tsv",
        animal_cazy=f"{RESULTS}/contig_function/cazy_families_by_sample.tsv",
        blank_summary=f"{RESULTS}/contig_function_blanks/summary_by_sample.tsv",
        blank_kos=f"{RESULTS}/contig_function_blanks/kegg_ko_by_sample.tsv",
        blank_cazy=f"{RESULTS}/contig_function_blanks/cazy_families_by_sample.tsv",
        audit_table=f"{T1F1_DIR}/blank_audit.tsv",
        audit_flags=f"{T1F1_DIR}/blank_audit_flags.tsv",
        script=f"{workflow.basedir}/scripts/blank_audit_parts.py",
    output:
        part1=f"{T1F1_DIR}/blank_audit_part1_genes.tsv",
        flags=f"{T1F1_DIR}/blank_audit_part1_flags.tsv.gz",
        part2=f"{T1F1_DIR}/blank_audit_part2_bins.tsv",
    params:
        settings=lambda wc, input: json.dumps({**BAP_SETTINGS, **{k: v for k, v in input.items() if k != "script"}},
                                              separators=(",", ":")),
    log:
        f"{LOGS}/manuscript/blank_audit_parts.log",
    benchmark:
        f"{LOGS}/manuscript/blank_audit_parts.benchmark.tsv"
    shell:
        "python -I {input.script} '{params.settings}' {output.part1} {output.flags} {output.part2} > {log} 2>&1"


rule blank_like_animals:
    """blank_audit_part2_blank_like_animals.tsv: the blank-like animals of part 2 with their blank-genus shares
    (blank_like_animals.py). Run: `--allowed-rules blank_like_animals --nolock`."""
    input:
        s1=f"{BAP_SUPP}/S1_samples.tsv",
        s3a=f"{BAP_SUPP}/S3a_read_profiles.tsv",
        part2=f"{T1F1_DIR}/blank_audit_part2_bins.tsv",
        script=f"{workflow.basedir}/scripts/blank_like_animals.py",
    output:
        f"{T1F1_DIR}/blank_audit_part2_blank_like_animals.tsv",
    params:
        settings=lambda wc, input: json.dumps({**BAP_SETTINGS, **{k: v for k, v in input.items() if k != "script"}},
                                              separators=(",", ":")),
    log:
        f"{LOGS}/manuscript/blank_like_animals.log",
    shell:
        "python -I {input.script} '{params.settings}' {output} > {log} 2>&1"
