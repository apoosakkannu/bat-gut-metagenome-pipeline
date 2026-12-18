#!/usr/bin/env bash
# Download the reference proteins of the plant marker gene trees (patch 10i). THIS IS THE ONLY STEP THAT DOWNLOADS
# ANYTHING, it is never run by a rule or a job, and it does nothing without --i-approve.
#
#   bash scripts/csc/fetch_plant_tree_references.sh            # says what it would fetch and stops
#   bash scripts/csc/fetch_plant_tree_references.sh --i-approve
#
# What it fetches: the protein FASTA of the reference genomes of docs/plant_marker_gene_trees/tree_members.tsv (the
# distinct GCF accessions of its accession column, source databases.yaml erwiniaceae_references and/or
# plant_pathogen_taxa.tsv), in ONE request to the NCBI Datasets v2 API (about 36 MB zipped).
#
# Where it puts them: resources/plant_marker_gene_trees/references/
#   genomes/<accession>/protein.faa   one protein FASTA per genome
#   accessions.tsv                    the accessions asked for, with the organism and source of tree_members.tsv
#   provenance.tsv                    one row per genome: accession, organism, source, protein_faa, proteins,
#                                     sha256, bytes  (scripts/csc/post/plant_trees_10i.py reads this file)
#   download.json                     the URL, the UTC time, the zip's sha256 and size, and the tool versions
#   README.md                         what this folder is and how it was made
#
# Nothing else in the repository is written. Re-running needs --force (it refuses to overwrite a finished folder).
set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../.." && pwd)
cd "$TOP"

MEMBERS=${MEMBERS:-docs/plant_marker_gene_trees/tree_members.tsv}
OUT=${OUT:-resources/plant_marker_gene_trees/references}
API=${API:-https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession}
approve=no
force=no
for a in "$@"; do
  case $a in
    --i-approve) approve=yes ;;
    --force) force=yes ;;
    *) echo "usage: bash scripts/csc/fetch_plant_tree_references.sh [--i-approve] [--force]" >&2; exit 2 ;;
  esac
done

[ -s "$MEMBERS" ] || { echo "no $MEMBERS" >&2; exit 1; }
accessions=$(awk -F'\t' 'NR > 1 && $5 ~ /^GC[AF]_/ {print $5}' "$MEMBERS" | sort -u)
n=$(printf '%s\n' "$accessions" | grep -c . || true)
[ "$n" -gt 0 ] || { echo "no GCF accessions in $MEMBERS" >&2; exit 1; }
list=$(printf '%s\n' "$accessions" | paste -sd, -)
url="$API/${list}/download?include_annotation_type=PROT_FASTA&filename=plant_tree_references.zip"

echo "reference genomes in $MEMBERS: $n"
printf '%s\n' "$accessions" | sed 's/^/  /'
echo "one request to: $API/<$n accessions>/download?include_annotation_type=PROT_FASTA"
echo "destination:    $OUT"
if [ "$approve" != yes ]; then
  echo
  echo "Nothing was downloaded. Run again with --i-approve to fetch the proteins."
  exit 0
fi
if [ -s "$OUT/provenance.tsv" ] && [ "$force" != yes ]; then
  echo "$OUT/provenance.tsv already exists; add --force to fetch again" >&2
  exit 1
fi

work=$(mktemp -d "${TMPDIR:-/tmp}/plant_tree_refs.XXXXXX")
trap 'rm -rf "$work"' EXIT
started=$(date -u +%Y-%m-%dT%H:%M:%SZ)
curl -sS -L --fail --retry 3 --retry-delay 5 -o "$work/refs.zip" "$url"
zip_sha=$(sha256sum "$work/refs.zip" | cut -d' ' -f1)
zip_bytes=$(stat -c %s "$work/refs.zip")
echo "downloaded $zip_bytes bytes, sha256 $zip_sha"

mkdir -p "$OUT/genomes"
python3 -I - "$work/refs.zip" "$work/unzipped" <<'PY'
import sys, zipfile
z = zipfile.ZipFile(sys.argv[1])
names = [x for x in z.namelist() if x.endswith("protein.faa")]
if not names:
    sys.exit("the zip holds no protein.faa file")
z.extractall(sys.argv[2])
print(f"{len(names)} protein.faa files in the zip")
PY

: > "$work/provenance.tsv"
missing=0
while read -r acc; do
  [ -n "$acc" ] || continue
  src=$(find "$work/unzipped" -path "*${acc}*" -name protein.faa -print -quit)
  if [ -z "$src" ]; then
    echo "WARNING: no protein.faa for $acc (the genome may have no protein annotation)" >&2
    missing=$((missing + 1))
    continue
  fi
  mkdir -p "$OUT/genomes/$acc"
  cp "$src" "$OUT/genomes/$acc/protein.faa"
  organism=$(awk -F'\t' -v a="$acc" 'NR > 1 && $5 == a {print $6; exit}' "$MEMBERS")
  source=$(awk -F'\t' -v a="$acc" 'NR > 1 && $5 == a {print $4; exit}' "$MEMBERS")
  proteins=$(grep -c '^>' "$OUT/genomes/$acc/protein.faa" || true)
  sha=$(sha256sum "$OUT/genomes/$acc/protein.faa" | cut -d' ' -f1)
  bytes=$(stat -c %s "$OUT/genomes/$acc/protein.faa")
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$acc" "$organism" "$source" "genomes/$acc/protein.faa" "$proteins" "$sha" "$bytes" >> "$work/provenance.tsv"
done <<< "$accessions"

{ printf 'accession\torganism\tsource\tprotein_faa\tproteins\tsha256\tbytes\n'; sort "$work/provenance.tsv"; } \
  > "$OUT/provenance.tsv"
{ printf 'accession\torganism\tsource\n'
  awk -F'\t' 'NR > 1 && $5 ~ /^GC[AF]_/ {print $5"\t"$6"\t"$4}' "$MEMBERS" | sort -u; } > "$OUT/accessions.tsv"

got=$(($(wc -l < "$OUT/provenance.tsv") - 1))
cat > "$OUT/download.json" <<JSON
{"source":"NCBI Datasets v2 API","url_prefix":"$API","accession_list":"$MEMBERS",
 "accessions_requested":$n,"genomes_with_proteins":$got,"genomes_without_proteins":$missing,
 "include_annotation_type":"PROT_FASTA","started_utc":"$started",
 "finished_utc":"$(date -u +%Y-%m-%dT%H:%M:%SZ)","zip_sha256":"$zip_sha","zip_bytes":$zip_bytes,
 "curl":"$(curl --version | head -1)","fetched_by":"scripts/csc/fetch_plant_tree_references.sh"}
JSON

cat > "$OUT/README.md" <<MD
# Reference proteins of the plant marker gene trees

The protein FASTA of the $got reference genomes of the plant marker gene trees (patch 10i,
\`docs/csc/post/p10i_plant_trees.md\`). Downloaded once, by hand, with
\`bash scripts/csc/fetch_plant_tree_references.sh --i-approve\`; no rule and no job downloads anything.

* \`accessions.tsv\` — the accessions of \`$MEMBERS\` (its \`accession\` column), with the organism and the
  source list each one comes from.
* \`genomes/<accession>/protein.faa\` — the proteins as NCBI Datasets served them, unchanged.
* \`provenance.tsv\` — one row per genome with the protein count, sha256 and size. Patch 10i reads this file and
  stops when it is missing.
* \`download.json\` — the request, the UTC times, and the zip's sha256 and size.

To refresh the folder, run the script again with \`--i-approve --force\`.
MD

echo "wrote $OUT: $got genomes with proteins, $missing without"
