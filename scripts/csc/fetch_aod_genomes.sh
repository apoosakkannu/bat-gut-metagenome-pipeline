#!/usr/bin/env bash
# Patch 37b, addition 2 (patch 37e: curl only): fetch the four published acute oak decline genomes' proteins, ONCE,
# BY HAND, AFTER APPROVAL.
#
#   scripts/csc/fetch_aod_genomes.sh                 plan only: no network call, exit 1
#   scripts/csc/fetch_aod_genomes.sh --lookup        steps 1-2 only (patch 37f): the URLs to approve, exit 0
#   scripts/csc/fetch_aod_genomes.sh --i-approve [<out dir>]
#
# No Snakemake rule runs this and nothing else downloads anything. Without --i-approve or --lookup it only prints the
# plan, makes no network call and exits 1, so it cannot be started by accident.
#
# --lookup (patch 37f) makes only the esearch and esummary requests of steps 1-2 (small JSON answers, same pause),
# downloads no file, writes nothing in resources/ and prints per genome the label, strain, assembly accession chosen,
# FTP folder and the full URLs of md5checksums.txt and the protein file that --i-approve would fetch. It exits 0, or
# stops with the reason when a strain matches no assembly or more than one. --i-approve repeats steps 1-2 itself and
# prints every URL as it fetches it, so its URLs can be compared with the approved --lookup output.
#
# Source: Doonan et al. 2019, Microbial Genomics 5:e000240 — Brenneria goodwinii FRB141 and Gibbsiella quercinecans
# FRB97, FRB124 and N78. The strains and the one accession the paper gives are in
# config/csc/post/plant_aod_genomes_37.tsv.
#
# Tools: curl and python3 (standard library, JSON only). NCBI `datasets` is NOT needed; CSC has no such tool or module.
# Per row, in this order, with a pause of $AOD_PAUSE seconds (default 1; NCBI allows 3 requests a second without a
# key) before EVERY request:
#   1. E-utilities esearch on the assembly database for "<organism>"[Organism]
#   2. E-utilities esummary of the returned ids
#      The assembly is chosen from the summaries, never guessed:
#        - accession row: the summary whose GenBank/RefSeq accession is it (GCA_/GCF_), or, for a WGS master such as
#          MJLX00000000, whose WGS project is MJLX; its strain must also be the configured strain
#        - `resolve` row: the summary whose strain (or isolate) is the configured strain, case, spaces and punctuation
#          ignored
#        - summaries marked replaced (not `latest`) are left out; if no summary or more than one distinct assembly
#          is left, it stops and lists them
#      The RefSeq FTP folder is used when the assembly has one, otherwise the GenBank folder. It must be under
#      https://ftp.ncbi.nlm.nih.gov/genomes/all/, or it stops.
#   3. <folder>/md5checksums.txt; when it lists no <name>_protein.faa.gz the assembly has no protein file and it
#      STOPS and says so (no gene prediction here)
#   4. <folder>/<name>_protein.faa.gz, checked against that md5, then unpacked
#
# Writes <out dir>/<label>.faa (headers `>label|<protein id>`) and <out dir>/provenance.tsv (label, organism, strain,
# accession_requested, accession_used, proteins, sha256, fetched_utc, url). scripts/csc/post/plant_aod_candidates_37.py
# reads that file and stops with this instruction when it is not there.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../.." && pwd)
CFG=${AOD_CONFIG:-$TOP/config/csc/post/plant_aod_genomes_37.tsv}
OUT=${2:-$TOP/resources/plant_pathogen_markers_aod/genomes}
MODE=${1:-}
PAUSE=${AOD_PAUSE:-1}
EUTILS=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
FTP=https://ftp.ncbi.nlm.nih.gov/genomes/all/
TOOL=resistomap_csc_fetch_aod

rows() { grep -v '^#' "$CFG" | awk -F'\t' 'NR>1 && $1!=""'; }

tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
cat > "$tmp/eutils.py" <<'PY'
"""Helpers for fetch_aod_genomes.sh: URL building and choosing the assembly from esummary JSON. No network."""
import json, re, sys, urllib.parse


def norm(s):
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def esearch_url(eutils, tool, organism):
    q = urllib.parse.urlencode({"db": "assembly", "term": f'"{organism}"[Organism]', "retmode": "json",
                                "retmax": "500", "tool": tool})
    print(f"{eutils}/esearch.fcgi?{q}")


def esummary_url(eutils, tool, path):
    r = json.load(open(path))["esearchresult"]
    ids = r.get("idlist", [])
    if not ids:
        sys.exit("esearch returned no assembly")
    if int(r.get("count", len(ids))) > len(ids):
        sys.exit(f"esearch found {r['count']} assemblies but returned {len(ids)}; raise retmax")
    q = urllib.parse.urlencode({"db": "assembly", "id": ",".join(ids), "retmode": "json", "tool": tool})
    print(f"{eutils}/esummary.fcgi?{q}")


def strains(d):
    b = d.get("biosource", {}) or {}
    out = [x.get("sub_value", "") for x in b.get("infraspecieslist", []) or []]
    if b.get("isolate"):
        out.append(b["isolate"])
    return [s for s in out if s]


def pick(path, accession, strain, ftp):
    res = json.load(open(path))["result"]
    docs = [res[u] for u in res.get("uids", [])]
    docs = [d for d in docs if "latest" in (d.get("propertylist") or [])
            or not any(p.startswith("replaced") for p in d.get("propertylist") or [])]
    want = norm(strain)
    if accession == "resolve":
        hit = [d for d in docs if want in {norm(s) for s in strains(d)}]
        why = f"strain {strain}"
    elif re.match(r"^GC[AF]_\d+\.\d+$", accession):
        syn = lambda d: {d.get("assemblyaccession", ""), *(d.get("synonym", {}) or {}).values()}
        hit = [d for d in docs if accession in syn(d)]
        why = f"accession {accession}"
    elif re.match(r"^[A-Z]{4,6}0+$", accession):
        prefix = re.match(r"^[A-Z]+", accession).group(0)
        hit = [d for d in docs if re.match(r"^[A-Z]+", d.get("wgs", "") or "")
               and re.match(r"^[A-Z]+", d["wgs"]).group(0) == prefix]
        why = f"WGS project {prefix} ({accession})"
    else:
        sys.exit(f"accession {accession!r} is neither GCA_/GCF_, a WGS master nor `resolve`")
    groups = {}
    for d in hit:
        key = (d.get("synonym", {}) or {}).get("genbank") or d.get("assemblyaccession", "")
        groups.setdefault(key, d)
    if not groups:
        sys.exit(f"no assembly in the esummary answer has {why}")
    if len(groups) > 1:
        sys.exit(f"{len(groups)} assemblies have {why}, not one: " + ", ".join(sorted(groups))
                 + "; put the right accession into the config")
    d = next(iter(groups.values()))
    if accession != "resolve" and want not in {norm(s) for s in strains(d)}:
        sys.exit(f"{d.get('assemblyaccession')} has {why} but its strain is {strains(d) or 'not given'}, "
                 f"not {strain}")
    folder = (d.get("ftppath_refseq") or d.get("ftppath_genbank") or "").rstrip("/")
    if not folder:
        sys.exit(f"{d.get('assemblyaccession')} has no FTP folder")
    folder = re.sub(r"^ftp://", "https://", folder)
    if not folder.startswith(ftp) or not re.match(r"^[A-Za-z0-9_.\-]+$", folder.rsplit("/", 1)[1]):
        sys.exit(f"FTP folder {folder} is not under {ftp}")
    name = folder.rsplit("/", 1)[1]
    used = re.match(r"^(GC[AF]_\d+\.\d+)", name)
    if not used:
        sys.exit(f"FTP folder name {name} does not start with an assembly accession")
    print(used.group(1), folder, name, sep="\t")


def md5_of(path, fname):
    for line in open(path):
        parts = line.split()
        if len(parts) == 2 and parts[1].lstrip("./") == fname:
            print(parts[0])
            return
    print("")


cmd, *a = sys.argv[1:]
{"esearch-url": esearch_url, "esummary-url": esummary_url, "pick": pick, "md5-of": md5_of}[cmd](*a)
PY
helper() { python3 -I "$tmp/eutils.py" "$@"; }

if [ "$MODE" != "--i-approve" ] && [ "$MODE" != "--lookup" ]; then
  echo "This downloads the protein FASTAs of four published genome assemblies from NCBI with curl."
  echo "Nothing is fetched without approval; this run made no network call."
  echo "Target: $OUT"
  echo
  while IFS=$'\t' read -r label organism strain accession _note; do
    printf '%s  (%s %s, accession %s)\n' "$label" "$organism" "$strain" "$accession"
    echo "  1. $(helper esearch-url "$EUTILS" "$TOOL" "$organism")"
    echo "  2. $EUTILS/esummary.fcgi?db=assembly&id=<ids from 1>&retmode=json&tool=$TOOL"
    echo "  3. ${FTP}<GCF or GCA folder from 2>/md5checksums.txt"
    echo "  4. ${FTP}<GCF or GCA folder from 2>/<name>_protein.faa.gz"
  done < <(rows)
  echo
  echo "Pause before every request: ${PAUSE} s. Run again with --lookup to see the exact URLs (steps 1-2 only,"
  echo "no download), and with --i-approve to fetch them."
  exit 1
fi

command -v curl >/dev/null || { echo "curl is not on PATH"; exit 1; }
get() {  # get <url> <file>: one request, after the pause
  sleep "$PAUSE"
  echo "  GET $1" >&2
  curl --fail --silent --show-error --location --retry 2 --retry-delay 5 --max-time 600 -o "$2" "$1"
}

# Steps 1-2 for one row: sets used, folder, name. Only E-utilities requests; the answers stay in $tmp.
lookup() {  # lookup <label> <organism> <strain> <accession>
  local picked esum
  get "$(helper esearch-url "$EUTILS" "$TOOL" "$2")" "$tmp/$1.esearch.json"
  esum=$(helper esummary-url "$EUTILS" "$TOOL" "$tmp/$1.esearch.json") \
    || { echo "$1: $2: no assembly found by esearch"; exit 1; }
  get "$esum" "$tmp/$1.esummary.json"
  picked=$(helper pick "$tmp/$1.esummary.json" "$4" "$3" "$FTP") \
    || { echo "$1: could not choose an assembly for $2 $3 (see above); nothing written"; exit 1; }
  IFS=$'\t' read -r used folder name <<< "$picked"
}

if [ "$MODE" = "--lookup" ]; then
  echo "Lookup only: esearch and esummary, no file downloaded, nothing written in resources/."
  while IFS=$'\t' read -r label organism strain accession _note; do
    lookup "$label" "$organism" "$strain" "$accession"
    echo "$label"
    echo "  strain:      $strain ($organism)"
    echo "  requested:   $accession"
    echo "  assembly:    $used"
    echo "  ftp folder:  $folder"
    echo "  md5:         $folder/md5checksums.txt"
    echo "  protein:     $folder/${name}_protein.faa.gz"
  done < <(rows)
  echo
  echo "--i-approve would fetch the md5 and protein URLs above (after repeating the esearch/esummary requests)."
  exit 0
fi

mkdir -p "$OUT"
PROV="$OUT/provenance.tsv"
printf 'label\torganism\tstrain\taccession_requested\taccession_used\tproteins\tsha256\tfetched_utc\turl\n' \
  > "$tmp/provenance.tsv"

while IFS=$'\t' read -r label organism strain accession _note; do
  echo "$label: $organism $strain ($accession)"
  lookup "$label" "$organism" "$strain" "$accession"
  get "$folder/md5checksums.txt" "$tmp/$label.md5"
  md5=$(helper md5-of "$tmp/$label.md5" "${name}_protein.faa.gz")
  [ -n "$md5" ] || { echo "$label: $used has no protein file (${name}_protein.faa.gz is not in $folder); the" \
    "assembly is not annotated. Stopped; genes are not predicted here. Tell Anbu."; exit 1; }
  url="$folder/${name}_protein.faa.gz"
  get "$url" "$tmp/$label.faa.gz"
  [ "$(md5sum "$tmp/$label.faa.gz" | cut -d' ' -f1)" = "$md5" ] \
    || { echo "$label: $url does not match its md5 in md5checksums.txt"; exit 1; }
  gzip -dc "$tmp/$label.faa.gz" | awk -v l="$label" '/^>/{print ">" l "|" substr($1,2); next} {print}' \
    > "$tmp/$label.faa"
  n=$(grep -c '^>' "$tmp/$label.faa" || true)
  [ "$n" -gt 0 ] || { echo "$label: $url holds no protein"; exit 1; }
  mv "$tmp/$label.faa" "$OUT/$label.faa"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$label" "$organism" "$strain" "$accession" "$used" "$n" \
    "$(sha256sum "$OUT/$label.faa" | cut -d' ' -f1)" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$url" >> "$tmp/provenance.tsv"
  echo "$label: $used, $n proteins"
done < <(rows)

# Written last, so a run that stops part-way leaves no provenance.tsv and the candidate step keeps refusing to start.
mv "$tmp/provenance.tsv" "$PROV"
echo "done -> $OUT"
