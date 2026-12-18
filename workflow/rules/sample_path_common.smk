"""Stage 2b settings, run selection, lanes and path helpers (used by sample_path.smk)."""

import hashlib

SP = config["sample_path"]
SPW = SP["work_dir"].rstrip("/")
SPH = SP["hostfree_dir"].rstrip("/")
SPR = f"{RESULTS}/sample_path"
SPRUN = f"{SPR}/runs/{{run}}"
KMA_DB = f"{DATA}/reference/kma/resfinder"
KMA_DB_FILES = [f"{KMA_DB}.{ext}" for ext in ("comp.b", "length.b", "name", "seq.b")]
KO30_DMND = f"{DATA}/reference/diamond/ko30.dmnd"
KO30_STRUCTURE = f"{DATA}/reference/contamination/ko30_structure.txt"
CONTROL_BATCH = "controls"


def _select_runs():
    rows = read_sample_sheet(config["samples"]["full"])
    batches = sorted({r["batch"] for r in rows})
    if SP["batch"] not in batches:
        raise WorkflowError(f"sample_path.batch {SP['batch']!r} is not one of {batches}")
    wanted = {SP["batch"]} | ({CONTROL_BATCH} if SP["include_controls"] else set())
    selected = [r for r in rows if r["batch"] in wanted]
    unknown = set(SP["runs"]) - {r["run_accession"] for r in selected}
    if unknown:
        raise WorkflowError(f"sample_path.runs not in the selected batch: {sorted(unknown)}")
    if SP["runs"]:
        selected = [r for r in selected if r["run_accession"] in SP["runs"]]
    compare = SP["resistance"]["compare_without_host_removal"]
    outside = set(compare) - {r["run_accession"] for r in rows if r["batch"] in wanted}
    if outside:
        raise WorkflowError(f"compare_without_host_removal runs not in the batch: {sorted(outside)}")
    with open(ENA_REPORT, newline="") as handle:
        ena = {r["run_accession"]: r for r in csv.DictReader(handle, delimiter="\t")}
    size = lambda run: sum(int(x) for x in ena[run]["fastq_bytes"].split(";"))
    selected.sort(key=lambda r: (r["group"] != "control", size(r["run_accession"]), r["run_accession"]))
    return selected, {r["run_accession"]: ena[r["run_accession"]] for r in selected}


SP_ROWS, SP_ENA = _select_runs()
SP_RUNS = [r["run_accession"] for r in SP_ROWS]
SP_COMPARE = [r for r in SP["resistance"]["compare_without_host_removal"] if r in SP_RUNS]
# Batch tables of a run subset never overwrite the whole batch's tables.
_subset_hash = hashlib.sha1(",".join(sorted(SP_RUNS)).encode()).hexdigest()[:8]
SP_TAG = f"{SP['batch']}.subset-{_subset_hash}" if SP["runs"] else SP["batch"]
SP_TABLES = f"{SPR}/{SP_TAG}"


def sp_raw(mate):
    return f"{SPW}/raw/{{run}}/{{run}}_{mate}.fastq.gz"


def sp_trimmed(mate):
    return f"{SPW}/trimmed/{{run}}/{{run}}_{mate}.fastq.gz"


def sp_hostfree(mate):
    return f"{SPH}/{{run}}/{{run}}_hostfree_{mate}.fastq.gz"


def lane_gate(wildcards):
    """The finished-sample flag of the previous run in this run's lane."""
    if wildcards.run not in SP_RUNS:
        return []
    i = SP_RUNS.index(wildcards.run)
    n = SP["max_in_progress"]
    if i < n:
        return []
    # ancient: re-finishing an earlier sample must never re-download this one.
    return [ancient(f"{SPR}/runs/{SP_RUNS[i - n]}/done.tsv")]
