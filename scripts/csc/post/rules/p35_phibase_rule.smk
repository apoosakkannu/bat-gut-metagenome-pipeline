"""Patch 35 (Anbu, 2026-12-17; docs/csc/post/p35_phibase_rule.md), CHECK ONLY: the PHI-base hit rule of the virulence
host lens compared on two rules, without touching the paper's tables.

  current  identity >= 80 % over >= 60 aa, the rule of the paper's lens tables (stage3f_virulence_lens/, unchanged)
  new      identity >= 80 % and DIAMOND length >= 70 % of the reference length (gaps included, no aa floor)

The paper's lens tables stay on PHI_LENS_RULE (p2_virulence.smk, config key `phibase_lens_rule`, default current) and
their settings text is unchanged, so nothing of the paper is rebuilt. The other rule is built here, beside them.

  post_virulence_lens_other_35  patch 2's lens tables (both contig layers, bacteria_only_merge.py) on the other rule
                                -> phibase_rule_35/lens_<rule>/ (scripts/csc/post/virulence_lens_35.py for new)
  post_lens_s14_35              per rule: S14h, S14k and S14l with the plant lens (phibase_rule_35.py s14, which runs
                                paper_tables_11.py and relative_14.py unchanged) -> phibase_rule_35/s14_<rule>/
  post_phibase_counts_35        hit_rule_counts.tsv (S14n) and plant_diagnostic_genes.tsv
  post_phibase_diets_35         phibase_rule_diet_tests.tsv (S14o), both rules
  post_phibase_rule_35          target: S14n-S14r numbered (config/csc/post/paper_numbering_patch35.tsv) in
                                phibase_rule_35/paper_35/ with captions.tsv

Sorts after p1_ (TAX_DIR), p2_ (the lens rule, PHI_HIT_RULES, PHI_LENS_RULE), p11_, p12_, p14_ and p15_ (their
settings). Inputs are read only; new files only.
"""
P35 = f"{O}/phibase_rule_35"
P35_PAPER = f"{P35}/paper_35"
NUMBERING_P35 = "config/csc/post/paper_numbering_patch35.tsv"
P35_RULES = ["current", "new"]
P35_LENS = {PHI_LENS_RULE: VLW_POST, PHI_OTHER_RULE: f"{P35}/lens_{PHI_OTHER_RULE}"}
# Anbu's counts over all 270 animals (17 December, awk on hits.tsv.gz, all contigs); a difference is written and printed.
P35_EXPECTED_COUNTS = {"raw": 1889240, "current": 406342, "new": 231753, "new_reference_80": 214645}
# Anbu's check on the current rule (17 December): bacterial plant-diagnostic hits per Mb, all animals.
P35_EXPECTED_CHECK = {"rule": "current", "measure": "bacterial_plant_diagnostic_hits", "animal_set": "all",
                      "medians": {"plant": 0.25, "insect": 0.19, "meat": 0.20, "fish": 0.11, "blood": 0.09},
                      "H": 9.3, "p": 0.053}
P35_SETTINGS = json.dumps({"lens_rules": P35_RULES, "paper_rule": PHI_LENS_RULE,
                           "rules": {**PHI_HIT_RULES,
                                     "new_span": {**PHI_HIT_RULES["new"], "reference_fraction_of": "span"},
                                     "new_reference_80": {**PHI_HIT_RULES["new"], "min_reference_fraction": 0.8}},
                           "expected_counts": P35_EXPECTED_COUNTS, "expected_check": P35_EXPECTED_CHECK,
                           "lens_filter": VL["lens_filter"], "commensal_gut_relatives": VL["commensal_gut_relatives"],
                           "taxonomy_nodes": f"{TAX_DIR}/nodes.dmp", "taxonomy_names": f"{TAX_DIR}/names.dmp",
                           "p11": json.loads(P11_LENS_SETTINGS), "p14": json.loads(P14_SETTINGS),
                           "lens_tests": json.loads(P15_LENS_SETTINGS)["lens_tests"]
                           + [["plant_diagnostic_hits_bacteria_only", "per_mb"]],
                           **{k: json.loads(P12_SETTINGS)[k] for k in ("n_perm", "seed")}}, separators=(",", ":"))
# numbered source -> the file(s) behind it (two files: one per rule, concatenated with their `rule` column)
P35_TABLES = {"hit_rule_counts.tsv": [f"{P35}/hit_rule_counts.tsv"],
              "phibase_rule_diet_tests.tsv": [f"{P35}/phibase_rule_diet_tests.tsv"],
              "s14h_both_rules.tsv": [f"{P35}/s14_{r}/s14h.tsv" for r in P35_RULES],
              "s14k_both_rules.tsv": [f"{P35}/s14_{r}/s14k.tsv" for r in P35_RULES],
              "s14l_both_rules.tsv": [f"{P35}/s14_{r}/s14l.tsv" for r in P35_RULES]}

wildcard_constraints:
    rule35="current|new",


localrules: post_lens_s14_35, post_phibase_diets_35, post_phibase_rule_35


rule post_virulence_lens_other_35:
    """patch 2's lens tables on the rule the paper does not use, both contig layers and the merge."""
    input:
        done=expand(f"{S3F}/runs/{{s}}/.sample_done", s=SAMPLES),
        linked=f"{O}/stage3m_binning/analysis/.runs_linked",
        sheet=f"{O}/sheet.tsv",
        meta=PHI_META,
        faa=PHI_FAA,
        gutrel=rules.post_lens_refs.output.hits,
        species_lens=rules.post_species_lens.output[0],
        db_fasta=list(VR_DB_FASTA.values()),
        labels=rules.post_contig_domain.output.labels,
        script=PHI_LENS_SCRIPT[PHI_OTHER_RULE],
        merge=f"{FMS}/bacteria_only_merge.py",
    output:
        samples=f"{P35_LENS[PHI_OTHER_RULE]}/virulence_lens_by_sample.tsv",
        groups=f"{P35_LENS[PHI_OTHER_RULE]}/virulence_lens_by_host_group.tsv",
        bins=f"{P35_LENS[PHI_OTHER_RULE]}/virulence_lens_by_bin.tsv",
        databases=f"{P35_LENS[PHI_OTHER_RULE]}/virulence_db_references.tsv",
        contigs=f"{P35_LENS[PHI_OTHER_RULE]}/virulence_lens_contigs.tsv",
        changes=f"{P35_LENS[PHI_OTHER_RULE]}/bacteria_only_changes.tsv",
    params:
        runs=" ".join(SAMPLES),
        settings=lambda wc: VL_SETTINGS_POST(PHI_OTHER_RULE),
        out=P35_LENS[PHI_OTHER_RULE],
    log:
        f"{PLOGS}/virulence_lens_other_35.log",
    benchmark:
        f"{PLOGS}/virulence_lens_other_35.benchmark.tsv"
    shell:
        "(set -e; L={params.out}/.layers; mkdir -p $L/all $L/bacteria_only; printf '%s\\n' {params.runs} > {params.out}/lens.runs; "
        "for layer in all bacteria_only; do "
        "  if [ $layer = all ]; then cd=none; else cd={input.labels}; fi; "
        "  {FIRSTMS} {input.script} {S3F} {O}/stage3m_binning/analysis {input.sheet} {input.meta} {params.out}/lens.runs "
        "    $L/$layer {input.gutrel} {params.settings:q} {input.faa} $cd; "
        "done; "
        "for spec in {LENS_MERGE}; do name=${{spec%%:*}}; keys=${{spec#*:}}; "
        "  python -I {input.merge} $L/all/$name $L/bacteria_only/$name $keys {params.out}/$name $L/changes.$name; "
        "done; head -1 $L/changes.virulence_lens_by_sample.tsv > {output.changes}; "
        "tail -q -n +2 $L/changes.*.tsv >> {output.changes}) > {log} 2>&1"


rule post_lens_s14_35:
    """S14h, S14k and S14l with the plant lens, for one rule (the paper's own tables are not touched)."""
    input:
        by_bin=lambda wc: f"{P35_LENS[wc.rule35]}/virulence_lens_by_bin.tsv",
        contigs=lambda wc: f"{P35_LENS[wc.rule35]}/virulence_lens_contigs.tsv",
        s4=f"{O}/paper/work/S4_bins.tsv",
        excluded=f"{O}/excluded_bins/excluded_bins.tsv",
        p11_samples=P11_TABLES,
        by_animal=f"{P12}/by_animal.tsv",
        samples=P12_SAMPLES_TABLE,
        script=f"{POST}/phibase_rule_35.py",
        helpers=[f"{POST}/paper_tables_11.py", f"{POST}/relative_14.py", f"{POST}/pathogen_contigs_12.py"],
    output:
        s14h=f"{P35}/s14_{{rule35}}/s14h.tsv",
        s14k=f"{P35}/s14_{{rule35}}/s14k.tsv",
        s14l=f"{P35}/s14_{{rule35}}/s14l.tsv",
        by_bin=f"{P35}/s14_{{rule35}}/lens_by_bin.tsv",
    params:
        settings=P35_SETTINGS,
    log:
        f"{PLOGS}/lens_s14_35_{{rule35}}.log",
    shell:
        "python -I {input.script} s14 {wildcards.rule35} {input.by_bin} {input.contigs} {input.s4} {input.excluded} "
        "{input.p11_samples} {input.by_animal} {input.samples} {PB} {params.settings:q} {P35}/s14_{wildcards.rule35} "
        "> {log} 2>&1"


rule post_phibase_counts_35:
    """The hits under each rule (S14n) and the plant-diagnostic genes with the genera of their bins."""
    input:
        done=expand(f"{S3F}/runs/{{s}}/.sample_done", s=SAMPLES),
        linked=f"{O}/stage3m_binning/analysis/.runs_linked",
        meta=PHI_META,
        faa=PHI_FAA,
        gutrel=rules.post_lens_refs.output.hits,
        lens_by_bin=f"{P11_WORK}/lens_by_bin.tsv",
        labels=rules.post_contig_domain.output.labels,
        taxonomy=[f"{TAX_DIR}/nodes.dmp", f"{TAX_DIR}/names.dmp"],
        script=f"{POST}/phibase_rule_35.py",
        helpers=[f"{POST}/pathogen_contigs_12.py", f"{POST}/relative_14.py"],
    output:
        counts=f"{P35}/hit_rule_counts.tsv",
        genes=f"{P35}/plant_diagnostic_genes.tsv",
    params:
        runs=" ".join(SAMPLES),
        settings=P35_SETTINGS,
    log:
        f"{PLOGS}/phibase_counts_35.log",
    benchmark:
        f"{PLOGS}/phibase_counts_35.benchmark.tsv"
    shell:
        "(set -e; mkdir -p {P35}; printf '%s\\n' {params.runs} > {P35}/counts.runs; "
        "python -I {input.script} counts {S3F} {P35}/counts.runs {O}/stage3m_binning/analysis {input.meta} {input.faa} "
        "{input.gutrel} {input.lens_by_bin} {input.labels} {params.settings:q} {P35}) > {log} 2>&1"


rule post_phibase_diets_35:
    """S14o: the PHI-base and plant-lens hits per Mb of screened contigs between the diets, on both rules."""
    input:
        current=f"{P35_LENS['current']}/virulence_lens_by_sample.tsv",
        new=f"{P35_LENS['new']}/virulence_lens_by_sample.tsv",
        by_animal=f"{P12}/by_animal.tsv",
        samples=P12_SAMPLES_TABLE,
        script=f"{POST}/phibase_rule_35.py",
        helpers=[f"{POST}/pathogen_contigs_12.py", f"{POST}/relative_14.py"],
    output:
        f"{P35}/phibase_rule_diet_tests.tsv",
    params:
        settings=P35_SETTINGS,
    log:
        f"{PLOGS}/phibase_diets_35.log",
    shell:
        "python -I {input.script} diets {input.current} {input.new} {input.by_animal} {input.samples} {PB} "
        "{params.settings:q} {P35} > {log} 2>&1"


rule post_phibase_rule_35:
    """S14n-S14r numbered and captioned (the two rules' S14h / S14k / S14l concatenated, `rule` column first)."""
    input:
        tables=[f for fs in P35_TABLES.values() for f in fs],
        genes=rules.post_phibase_counts_35.output.genes,
        numbering=NUMBERING_P35,
    output:
        captions=f"{P35_PAPER}/captions.tsv",
    run:
        import glob as _glob

        def _rows(path):
            with open(path, newline="") as h:
                return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))

        rows = _rows(NUMBERING_P35)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P35):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in _rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}")
        os.makedirs(P35_PAPER, exist_ok=True)
        caps = []
        for r in rows:
            if r["source"] not in P35_TABLES:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 35")
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            parts = [_rows(f) for f in P35_TABLES[r["source"]]]
            cols = list(dict.fromkeys(c for p in parts for c in (p[0] if p else {})))
            with open(f"{P35_PAPER}/{name}", "w", newline="") as h:
                w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", restval="")
                w.writeheader()
                for p in parts:
                    w.writerows(p)
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": ";".join(P35_TABLES[r["source"]]),
                         "version": "patch 35 (PHI-base hit rule, check only)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)
