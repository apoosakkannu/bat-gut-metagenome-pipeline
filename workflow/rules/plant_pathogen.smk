"""High-confidence plant-pathogen call from the Stage 3f contig route.

Stage 3f screened every run against the PHI-base v4.19 virulence subset on two
routes: host-free reads (DIAMOND blastx) and Stage 3c gene calls (blastp). The
read route cannot place a hit in an organism - a 40 aa alignment at 80% identity
to a conserved protein is shared across the Enterobacteriaceae - so this rule
uses the contig route only and then demands agreement between the PHI-base
pathogen and the Kraken2 taxon of the contig, a diagnostic-gene load on that
contig or its bin, and absence from both blanks.

"Pathogen-diagnostic" is decided against the gut-relative proteomes in
config/databases.yaml (`gut_relative_proteomes`): a PHI-base protein is
diagnostic when it has no DIAMOND blastp homolog in any of them at or above
plant_pathogen.thresholds.diagnostic_min_identity.

Target: `plant_pathogen_call`.
"""

import yaml

PP = config["plant_pathogen"]
PPT = PP["thresholds"]
RPP = f"{RESULTS}/plant_pathogen"
PPDATA = f"{config['paths']['data_dir'].rstrip('/')}/plant_pathogen"

with open(DATABASES_FILE) as _handle:
    _DB = yaml.safe_load(_handle)
GUT_RELATIVES = _DB["gut_relative_proteomes"]

LOCAL_LABEL = PP["local_proteome"]["label"]
DOWNLOADED = [g for g in PP["gut_relatives"] if g != LOCAL_LABEL]

_missing = [g for g in DOWNLOADED if g not in GUT_RELATIVES]
if _missing:
    raise WorkflowError(
        f"plant_pathogen.gut_relatives not in {DATABASES_FILE}: {_missing}"
    )
if LOCAL_LABEL not in PP["gut_relatives"]:
    raise WorkflowError(
        f"plant_pathogen.local_proteome.label {LOCAL_LABEL!r} is not listed in "
        "plant_pathogen.gut_relatives"
    )

PHIBASE_FASTA = f"{PP['stage3f_dir'].rstrip('/')}/db/phibase/{PP['phibase']['fasta']}"
PHIBASE_META = f"{PP['stage3f_dir'].rstrip('/')}/db/phibase/{PP['phibase']['meta']}"


wildcard_constraints:
    relative="|".join(DOWNLOADED),


rule fetch_gut_relative_proteome:
    """One RefSeq reference proteome, verified against its recorded sha256."""
    output:
        faa=f"{PPDATA}/proteomes/{{relative}}.faa.gz",
    params:
        url=lambda w: GUT_RELATIVES[w.relative]["url"],
        sha256=lambda w: GUT_RELATIVES[w.relative]["sha256"],
        sequences=lambda w: GUT_RELATIVES[w.relative]["sequences"],
    log:
        f"{LOGS}/plant_pathogen/fetch_{{relative}}.log",
    conda:
        "../../envs/download.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        mkdir -p $(dirname {output.faa})
        curl -fsSL --retry 3 -o {output.faa} "{params.url}"
        got=$(sha256sum {output.faa} | cut -d' ' -f1)
        if [ "$got" != "{params.sha256}" ]; then
            echo "sha256 mismatch for {wildcards.relative}: $got" >&2
            exit 1
        fi
        n=$(zcat {output.faa} | grep -c '^>')
        if [ "$n" != "{params.sequences}" ]; then
            echo "sequence count for {wildcards.relative}: $n" >&2
            exit 1
        fi
        """


rule gut_relative_db:
    """All gut-relative proteomes in one DIAMOND database.

    Every sequence id is prefixed with its organism label so a homolog can be
    traced back to the proteome it came from.
    """
    input:
        fetched=expand(f"{PPDATA}/proteomes/{{relative}}.faa.gz", relative=DOWNLOADED),
        local=PP["local_proteome"]["path"],
    output:
        faa=f"{PPDATA}/gut_relatives.faa",
        dmnd=f"{PPDATA}/gut_relatives.dmnd",
    params:
        local_label=LOCAL_LABEL,
    log:
        f"{LOGS}/plant_pathogen/gut_relative_db.log",
    threads: PP["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        : > {output.faa}
        for f in {input.fetched}; do
            label=$(basename "$f" .faa.gz)
            zcat "$f" | awk -v n="$label" '/^>/{{sub(/^>/,">"n"|"); print; next}} {{print}}' \
                >> {output.faa}
        done
        awk -v n="{params.local_label}" '/^>/{{sub(/^>/,">"n"|"); print; next}} {{print}}' \
            {input.local} >> {output.faa}
        diamond makedb --in {output.faa} -d {output.dmnd} --threads {threads}
        """


rule plant_pathogen_proteins:
    """The PHI-base proteins whose recorded host type is plant (or both)."""
    input:
        fasta=PHIBASE_FASTA,
        meta=PHIBASE_META,
    output:
        faa=f"{PPDATA}/plant_proteins.faa",
    params:
        host_types=PP["phibase"]["host_types"],
    log:
        f"{LOGS}/plant_pathogen/plant_proteins.log",
    shell:
        r"""
        exec > {log} 2>&1
        types=$(echo {params.host_types} | tr -d '[],' )
        awk -v want="$types" '
            BEGIN {{ n = split(want, w, " "); for (i = 1; i <= n; i++) keepType[w[i]] = 1 }}
            NR == FNR {{ if (FNR > 1 && ($4 in keepType)) keep[$1] = 1; next }}
            /^>/ {{ h = substr($0, 2); gsub(/ /, "", h); split(h, a, "#");
                    use = (a[1] in keep); if (use) print ">" a[1]; next }}
            use
        ' FS='\t' {input.meta} FS=' ' {input.fasta} > {output.faa}
        echo "plant proteins: $(grep -c '^>' {output.faa})"
        """


rule plant_gutrel_homologs:
    """Which plant-pathogen proteins have a gut-relative homolog."""
    input:
        query=f"{PPDATA}/plant_proteins.faa",
        dmnd=f"{PPDATA}/gut_relatives.dmnd",
    output:
        hits=f"{RPP}/plant_vs_gut_relatives.tsv",
    params:
        min_identity=PPT["diagnostic_min_identity"],
        evalue=PPT["diagnostic_evalue"],
    log:
        f"{LOGS}/plant_pathogen/gutrel_homologs.log",
    threads: PP["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        mkdir -p $(dirname {output.hits})
        diamond blastp -q {input.query} -d {input.dmnd} -o {output.hits} \
            --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore \
            --id {params.min_identity} --evalue {params.evalue} \
            --max-target-seqs 10 --max-hsps 1 --threads {threads}
        echo "rows: $(wc -l < {output.hits})"
        """


rule plant_pathogen_highconf:
    """Apply conditions (a)-(d) and write the call, cascade and drop tables."""
    input:
        phibase_fasta=PHIBASE_FASTA,
        phibase_meta=PHIBASE_META,
        gutrel_hits=f"{RPP}/plant_vs_gut_relatives.tsv",
        metadata=PP["metadata"],
    output:
        summary=f"{RPP}/plant_pathogens_highconf_summary.tsv",
        per_sample=f"{RPP}/plant_pathogens_highconf_per_sample.tsv",
        cascade=f"{RPP}/plant_pathogens_cascade.tsv",
        dropped=f"{RPP}/plant_pathogens_dropped.tsv",
        stats=f"{RPP}/plant_pathogens_highconf_stats.json",
    params:
        stage3f_dir=PP["stage3f_dir"],
        stage3c_dir=PP["stage3c_dir"],
        bin_dirs=PP["bin_dirs"],
        blanks=PP["blanks"],
        host_types=PP["phibase"]["host_types"],
        min_identity=PPT["min_identity"],
        min_diagnostic_genes=PPT["min_diagnostic_genes"],
    log:
        f"{LOGS}/plant_pathogen/highconf.log",
    script:
        "../scripts/plant_pathogen_highconf.py"


rule plant_pathogen_call:
    input:
        rules.plant_pathogen_highconf.output,
