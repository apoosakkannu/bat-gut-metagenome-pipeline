"""Strain sharing between animals in the plant-associated genera, target `strain_sharing`.

The plant marker and plant association stages say which animals carry plant-associated bacteria. They do
not say whether two animals carry the *same* bacterium. This stage asks that question from **assemblies
only** - bins and contigs, no reads anywhere. The read-mapping half of the original plan (bowtie2 +
inStrain popANI) is deliberately dropped, so `envs/instrain.yaml` and the inStrain settings are gone with
it; docs/plant_association_checks/README.md records what that costs.

What that costs, stated once and repeated in the outputs: **>= 99.9% ANI between two MAGs is evidence of
strain sharing, not proof.** A bin is a consensus of a population at 70-100% completeness, the aligned
fraction is bounded by the two bins' completeness, and the handful of SNPs that separate a
transmission-linked pair from an unlinked one is below the resolution of assembly-vs-assembly comparison.
Nothing in this stage can settle that; it can only shortlist.

Three comparisons:

  1 `strain_sharing_ani`             skani all-against-all over the bins of the seven genera in the 60
                                     animals plus the pinned Erwiniaceae controls, clustered at each of
                                     `ani_thresholds` (95 / 99 / 99.9%).
  2 `strain_sharing_public_matches`  every bacterial bin of the finished public bat samples searched
                                     against those bins and the controls, every match at
                                     `public_match_min_ani` reported.
  3 `strain_sharing_contig_tables`   each species representative bin against the bacterial contigs of at
                                     least `contig_min_length` that Kraken2 places in the same genus in
                                     every other animal, in both cohorts, one ANI per animal.

Genera: Erwinia, Pantoea, Rahnella, Serratia, Lonsdalea, Pseudomonas, Asaia. GTDB splits two of them
(`Serratia_A`/`Serratia_J`, `Pseudomonas_E`), so the selection matches on the alphabet-suffix-stripped
genus name and records both forms.

Bins:
- 60 animals: the bacterial analysis bins of results/bin_function_table/bin_function_table.tsv (CheckM2
  high + medium, `binning.analysis_qualities`). 35 of the 509 are in these genera (33 high, 2 medium):
  Asaia 10, Erwinia 7, Rahnella 5, Serratia_J 4, Serratia_A 3, Pseudomonas_E 3, Pantoea 2, Lonsdalea 1.
- Public bats: the refined bins of the samples in `public_samples_table`, which is the plant marker run's
  own sample list - the 18 samples that had finished. A sample still being assembled or binned is not in
  that list and cannot enter here. **GTDB-Tk has not finished for any of them and this stage does not wait
  for it**: `gtdb_genus` is written as `not available (GTDB-Tk not finished)` in every public row and the
  genus used is the Kraken2 majority genus, marked provisional in the column name itself.

Controls (docs/plant_association_checks/README.md section 4): the pinned Erwiniaceae references of
`erwiniaceae_references` in config/databases.yaml, sha256-verified, nothing downloaded. The two
*Erwinia amylovora* assemblies are different strains of one species and must land in the 99-99.9% band;
genomes of different species must stay below 95%. `strain_sharing_ani` exits non-zero if either check
fails, because then the thresholds are wrong for this data and no bin result should be read.

Everything runs at `nice`/`ionice -c 3` on `threads` cores. This stage shares the machine with the public
bat assembly and GTDB-Tk queues: it only ever reads their outputs, writes nothing into
`results/public_bats/`, and its own outputs go under `results/strain_sharing/`.

Run:
  snakemake strain_sharing --cores 2 --nolock
"""

import json

SSH = config["strain_sharing"]
SSHW = f"{RESULTS}/strain_sharing"
SSH_SCRIPT = f"{workflow.basedir}/scripts/strain_sharing.py"
SSH_NICE = f"nice -n {SSH['nice']} ionice -c 3"

# Everything the selection, the thresholds and the calls rest on, in one blob, so a settings change
# retriggers every step that used it.
SSH_SETTINGS = json.dumps(
    {
        "genera": SSH["genera"],
        "analysis_qualities": BIN["analysis_qualities"],
        "quality": BIN["quality"],
        "public_samples": SSH["public_samples"],
        "min_animals": SSH["min_animals"],
        "ani_thresholds": SSH["ani_thresholds"],
        "min_aligned_fraction": SSH["min_aligned_fraction"],
        "public_match_min_ani": SSH["public_match_min_ani"],
        "contig_min_length": SSH["contig_min_length"],
        "contig_skani_args": SSH["contig_skani_args"],
        "controls": SSH["controls"],
    },
    separators=(",", ":"),
)


rule strain_sharing_select:
    """The candidate bins of the seven genera in the 60 animals, the per-species animal counts the
    `min_animals` floor is applied to, and the species representative bin (highest CheckM2 completeness,
    then least contamination, then largest) that comparison 3 uses as its reference."""
    input:
        bin_table=SSH["bin_table"],
        samples=SSH["samples"],
        script=SSH_SCRIPT,
    output:
        selection=f"{SSHW}/selection.tsv",
        species=f"{SSHW}/species_counts.tsv",
        bins=f"{SSHW}/bins.list",
    params:
        settings=SSH_SETTINGS,
        bin_dir=SSH["bin_dir"],
        nice=SSH_NICE,
    log:
        f"{LOGS}/strain_sharing/select.log",
    benchmark:
        f"{BENCH}/strain_sharing/select.tsv"
    shell:
        "{params.nice} python -I {input.script} select '{params.settings}' {input.bin_table} "
        "{input.samples} {params.bin_dir} {output.selection} {output.species} {output.bins} "
        "> {log} 2>&1"


rule strain_sharing_controls:
    """The pinned control genomes: the `erwiniaceae_references` entries of config/databases.yaml named in
    `controls.erwiniaceae`, each sha256-verified against that file. Nothing is downloaded - a missing or
    changed file is an error naming it."""
    input:
        databases=DATABASES_FILE,
        script=SSH_SCRIPT,
    output:
        table=f"{SSHW}/controls.tsv",
        genomes=f"{SSHW}/controls.list",
    params:
        settings=SSH_SETTINGS,
        cache=SSH["erwiniaceae_ref_cache"],
        nice=SSH_NICE,
    log:
        f"{LOGS}/strain_sharing/controls.log",
    benchmark:
        f"{BENCH}/strain_sharing/controls.tsv"
    shell:
        "{params.nice} python -I {input.script} controls '{params.settings}' {input.databases} "
        "{params.cache} {output.table} {output.genomes} > {log} 2>&1"


rule strain_sharing_public_select:
    """The bacterial bins of the finished public bat samples, read-only from `public_dir`.

    Bacterial, quality and genus all come from files that already exist: the sample's own Kraken2 report
    and contig labels and its CheckM2 table. GTDB-Tk is NOT waited for; the GTDB genus column says so and
    the Kraken2 majority genus is marked provisional."""
    input:
        samples=SSH["public_samples_table"],
        script=SSH_SCRIPT,
    output:
        table=f"{SSHW}/public_bins.tsv",
        bins=f"{SSHW}/public_bins.list",
    params:
        settings=SSH_SETTINGS,
        public_dir=SSH["public_dir"],
        nice=SSH_NICE,
    log:
        f"{LOGS}/strain_sharing/public_select.log",
    benchmark:
        f"{BENCH}/strain_sharing/public_select.tsv"
    shell:
        "{params.nice} python -I {input.script} public-select '{params.settings}' {input.samples} "
        "{params.public_dir} {output.table} {output.bins} > {log} 2>&1"


rule strain_sharing_skani:
    """Comparison 1, the skani run: all-against-all over the candidate bins and the control genomes, at
    the `escherichia_pathotype` settings so the ANI values of the two stages are directly comparable.
    Table building is a separate rule because this one runs in the skani environment, which has no
    Python - the same split `escherichia_pathotype_skani` / `escherichia_pathotype_ani` uses."""
    input:
        bins=rules.strain_sharing_select.output.bins,
        controls=rules.strain_sharing_controls.output.genomes,
    output:
        skani=f"{SSHW}/skani/bins_and_controls.tsv",
        listing=f"{SSHW}/skani/bins_and_controls.list",
    params:
        args=SSH["skani_args"],
        nice=SSH_NICE,
    log:
        f"{LOGS}/strain_sharing/skani.log",
    benchmark:
        f"{BENCH}/strain_sharing/skani.tsv"
    threads: SSH["threads"]
    resources:
        mem_mb=SSH["ani_mem_mb"],
    conda:
        "../../envs/skani.yaml"
    shell:
        "(set -e; skani --version; cat {input.bins} {input.controls} > {output.listing}; "
        "{params.nice} skani dist -t {threads} {params.args} "
        "--ql {output.listing} --rl {output.listing} -o {output.skani}) > {log} 2>&1"


rule strain_sharing_ani:
    """Comparison 1, the tables: one row per genome pair, single-linkage clusters at each of
    `ani_thresholds` with the `min_aligned_fraction` floor, the multi-animal clusters at the strictest
    threshold as shared_candidates.tsv, and the control checks. Exits non-zero when a control fails."""
    input:
        skani=rules.strain_sharing_skani.output.skani,
        selection=rules.strain_sharing_select.output.selection,
        controls=rules.strain_sharing_controls.output.table,
        script=SSH_SCRIPT,
    output:
        pairs=f"{SSHW}/ani_pairs.tsv",
        clusters=f"{SSHW}/ani_clusters.tsv",
        candidates=f"{SSHW}/shared_candidates.tsv",
        control_ani=f"{SSHW}/controls_ani.tsv",
    params:
        settings=SSH_SETTINGS,
        nice=SSH_NICE,
    log:
        f"{LOGS}/strain_sharing/ani.log",
    benchmark:
        f"{BENCH}/strain_sharing/ani.tsv"
    shell:
        "{params.nice} python -I {input.script} ani '{params.settings}' {input.selection} "
        "{input.controls} {input.skani} {output.pairs} {output.clusters} {output.candidates} "
        "{output.control_ani} > {log} 2>&1"


rule strain_sharing_public_skani:
    """Comparison 2, the skani run: the public bat bins as queries against the animal bins and the
    controls as references. A search, not an all-against-all, so a public bin that matches nothing is
    simply absent from the output and stays in public_bins.tsv with its own row."""
    input:
        public=rules.strain_sharing_public_select.output.bins,
        bins=rules.strain_sharing_select.output.bins,
        controls=rules.strain_sharing_controls.output.genomes,
    output:
        skani=f"{SSHW}/skani/public_vs_targets.tsv",
        targets=f"{SSHW}/skani/targets.list",
    params:
        args=SSH["skani_args"],
        nice=SSH_NICE,
    log:
        f"{LOGS}/strain_sharing/public_skani.log",
    benchmark:
        f"{BENCH}/strain_sharing/public_skani.tsv"
    threads: SSH["threads"]
    resources:
        mem_mb=SSH["ani_mem_mb"],
    conda:
        "../../envs/skani.yaml"
    shell:
        "(set -e; skani --version; cat {input.bins} {input.controls} > {output.targets}; "
        "{params.nice} skani dist -t {threads} {params.args} "
        "--ql {input.public} --rl {output.targets} -o {output.skani}) > {log} 2>&1"


rule strain_sharing_public_matches:
    """Comparison 2, the table: every public bat bin match at or above `public_match_min_ani`, with the
    ANI, both aligned fractions, the sample, its host species, diet group and study, and the provisional
    Kraken2 genus beside the explicit `not available` GTDB genus."""
    input:
        skani=rules.strain_sharing_public_skani.output.skani,
        public=rules.strain_sharing_public_select.output.table,
        selection=rules.strain_sharing_select.output.selection,
        controls=rules.strain_sharing_controls.output.table,
        script=SSH_SCRIPT,
    output:
        matches=f"{SSHW}/public_bin_matches.tsv",
    params:
        settings=SSH_SETTINGS,
        nice=SSH_NICE,
    log:
        f"{LOGS}/strain_sharing/public_matches.log",
    benchmark:
        f"{BENCH}/strain_sharing/public_matches.tsv"
    shell:
        "{params.nice} python -I {input.script} public-matches '{params.settings}' {input.public} "
        "{input.selection} {input.controls} {input.skani} {output.matches} > {log} 2>&1"


rule strain_sharing_contig_sets:
    """Comparison 3, the queries: one FASTA per (animal, genus) holding that animal's bacterial contigs of
    at least `contig_min_length` whose Kraken2 label sits under that genus, in both cohorts. Nothing is
    re-assembled and nothing is re-called: the contigs come from the Stage 3c assemblies and the public
    samples' own contig files, and the Kraken2 genus from each run's own report, by the same report walk
    workflow/scripts/binning_run_table.py uses for the bin tables."""
    input:
        selection=rules.strain_sharing_select.output.selection,
        samples=SSH["samples"],
        public=rules.strain_sharing_public_select.output.table,
        script=SSH_SCRIPT,
    output:
        inventory=f"{SSHW}/contig_sets.tsv",
        jobs=f"{SSHW}/contig_jobs.tsv",
        sets=directory(f"{SSHW}/contig_sets"),
    params:
        settings=SSH_SETTINGS,
        assembly_dir=SSH["assembly_dir"],
        public_dir=SSH["public_dir"],
        nice=SSH_NICE,
    log:
        f"{LOGS}/strain_sharing/contig_sets.log",
    benchmark:
        f"{BENCH}/strain_sharing/contig_sets.tsv"
    shell:
        "{params.nice} python -I {input.script} contig-sets '{params.settings}' {input.selection} "
        "{input.samples} {input.public} {params.assembly_dir} {params.public_dir} {output.sets} "
        "{output.inventory} {output.jobs} > {log} 2>&1"


rule strain_sharing_contig_skani:
    """Comparison 3, the skani runs: one call per species representative bin against the contig sets of
    its genus in every other animal. `contig_skani_args` drops the aligned-fraction floor to 0 so an
    animal whose contigs barely align is still reported with its real, low aligned fraction instead of
    disappearing; contig-tables keeps a row for every comparison either way."""
    input:
        jobs=rules.strain_sharing_contig_sets.output.jobs,
        sets=rules.strain_sharing_contig_sets.output.sets,
    output:
        done=f"{SSHW}/skani/contigs/.done",
    params:
        args=SSH["contig_skani_args"],
        out=f"{SSHW}/skani/contigs",
        nice=SSH_NICE,
    log:
        f"{LOGS}/strain_sharing/contig_skani.log",
    benchmark:
        f"{BENCH}/strain_sharing/contig_skani.tsv"
    threads: SSH["threads"]
    resources:
        mem_mb=SSH["ani_mem_mb"],
    conda:
        "../../envs/skani.yaml"
    shell:
        "(set -e; skani --version; mkdir -p {params.out}; "
        "tail -n +2 {input.jobs} | while IFS=$'\\t' read -r id species genus reference queries n; do "
        "  [ \"$n\" -gt 0 ] || continue; "
        "  {params.nice} skani dist -t {threads} {params.args} "
        "    --ql \"$queries\" -r \"$reference\" -o {params.out}/\"$id\".tsv; "
        "done; touch {output.done}) > {log} 2>&1"


rule strain_sharing_contig_tables:
    """Comparison 3, the table: ANI and both aligned fractions per species representative bin x animal,
    with a row for every animal that had a contig set of that genus - including the animals skani did not
    report, so the denominator stays visible."""
    input:
        done=rules.strain_sharing_contig_skani.output.done,
        jobs=rules.strain_sharing_contig_sets.output.jobs,
        inventory=rules.strain_sharing_contig_sets.output.inventory,
        selection=rules.strain_sharing_select.output.selection,
        script=SSH_SCRIPT,
    output:
        matches=f"{SSHW}/contig_matches.tsv",
    params:
        settings=SSH_SETTINGS,
        skani_dir=f"{SSHW}/skani/contigs",
        nice=SSH_NICE,
    log:
        f"{LOGS}/strain_sharing/contig_tables.log",
    benchmark:
        f"{BENCH}/strain_sharing/contig_tables.tsv"
    shell:
        "{params.nice} python -I {input.script} contig-tables '{params.settings}' {input.jobs} "
        "{input.selection} {input.inventory} {params.skani_dir} {output.matches} > {log} 2>&1"


rule strain_sharing:
    """Target: the three assembly-only comparisons."""
    input:
        rules.strain_sharing_ani.output,
        rules.strain_sharing_public_matches.output,
        rules.strain_sharing_contig_tables.output,
