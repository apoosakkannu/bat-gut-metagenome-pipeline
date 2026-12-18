"""Uric acid and urea nitrogen recycling genes, target `nitrogen_recycling`.

The nitrogen that a gut community recycles out of host purines and urea, split into the three routes the
question asks for and never merged into one score:

  uric_acid_oxidative   urate oxidase / urate hydroxylase through HIU, OHCU, allantoin, allantoate and
                        ureidoglycolate to glyoxylate (the aerobic route);
  uric_acid_anaerobic   uric acid to xanthine (xanthine dehydrogenase) plus the glycine reductase complex, the
                        short-chain fatty acid end of the purinolytic route;
  urease                urea to ammonia, structural subunits and maturation proteins.

Two levels, from two existing tables, nothing recomputed and no new annotation:

- per animal, on the bacterial contigs >= 1.5 kb of `contig_function_annotation` (the 60 binned animals): genes
  and genes per megabase of each route, over all kept contigs and over the Kraken2-Bacteria contigs only
  (`_bacteria` columns), with a second table at step grain;
- per bin, over the 509 bacterial analysis bins of `bin_function_table` using the funcgen per-bin KO counts: the
  genes and distinct steps of each route in each bin, and per host group the ten commonest genera carrying each
  route.

The route KOs are listed step by step in `nitrogen_recycling:` in config/config.yaml; they were read off the
eggNOG preferred_name / KO pairs of this annotation, not from recall. The oxidative route is the `uric_acid`
family of `contig_function_counts` plus allantoicase (K01477), so the two tables are comparable; the comment in
the config records that one difference.
Run: `nitrogen_recycling --allowed-rules nitrogen_recycling --nolock`.
"""

NR_CFG = config["nitrogen_recycling"]
NRW = f"{RESULTS}/nitrogen_recycling"
NR_README = f"{workflow.basedir}/../docs/nitrogen_recycling/README.md"


rule nitrogen_recycling:
    """Per-animal rates, per-step rates, per-bin route calls and the top genera (nitrogen_recycling.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules nitrogen_recycling` builds from the existing tables
        # without pulling their producers into the DAG.
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        genes=NR_CFG["genes"],
        summary=NR_CFG["summary"],
        ko_counts=NR_CFG["ko_counts"],
        bin_function=NR_CFG["bin_function_table"],
        script=f"{workflow.basedir}/scripts/nitrogen_recycling.py",
        readme=NR_README,
    output:
        animal=f"{NRW}/genes_per_mb_by_animal.tsv",
        steps=f"{NRW}/steps_by_animal.tsv",
        bins=f"{NRW}/route_by_bin.tsv",
        genera=f"{NRW}/top_genera_by_host_group.tsv",
        readme=f"{NRW}/README.md",
    params:
        settings=json.dumps(
            {
                "runs": BIN_RUNS,
                "domains": NR_CFG["domains"],
                "bacteria_domain": NR_CFG["bacteria_domain"],
                "n_bins": NR_CFG["n_bins"],
                "top_genera": NR_CFG["top_genera"],
                "min_steps_multi": NR_CFG["min_steps_multi"],
                "unclassified_genus": NR_CFG["unclassified_genus"],
                "routes": NR_CFG["routes"],
            },
            separators=(",", ":"),
        ),
    log:
        f"{LOGS}/nitrogen_recycling/tables.log",
    benchmark:
        f"{BENCH}/nitrogen_recycling/tables.tsv"
    shell:
        "(set -e; mkdir -p {NRW}; "
        "python -I {input.script} '{params.settings}' {input.s1} {input.genes} {input.summary} "
        "{input.ko_counts} {input.bin_function} {output.animal} {output.steps} {output.bins} {output.genera}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"
