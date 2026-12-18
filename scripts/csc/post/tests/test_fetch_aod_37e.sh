#!/usr/bin/env bash
# Patch 37e: scripts/csc/fetch_aod_genomes.sh with curl and NCBI E-utilities, on fixture responses. NO NETWORK: a fake
# `curl` first on PATH answers from fixture files and records every URL; a URL it has no fixture for fails the test.
#   (a) without --i-approve: the plan, exit 1, not one request
#   (b) the four rows: esearch, esummary, md5checksums.txt, protein FASTA, in that order; the assembly chosen by
#       WGS project + strain (FRB141) or by strain (the three `resolve` rows); RefSeq folder preferred; a replaced
#       version and other strains left out; provenance.tsv with the url column; headers relabelled
#   (c) the stops: no protein file, two assemblies for one strain, a WGS match with another strain, a folder outside
#       the NCBI FTP genomes tree, an md5 mismatch; none of them leaves a provenance.tsv
#   (d) the text: no `datasets` anywhere in the script, a pause before every request
#   (e) patch 37f, --lookup: only the esearch and esummary requests, no download, nothing written, exit 0; prints per
#       genome the assembly, the FTP folder and the exact md5checksums.txt and protein URLs --i-approve fetches;
#       stops when a strain matches no assembly or more than one
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
S=$TOP/scripts/csc/fetch_aod_genomes.sh
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
export AOD_PAUSE=0

# ---- the fake curl: -o <file> <url>; answers from $W/routes.tsv (url <TAB> fixture file), logs every url ---------
mkdir -p "$W/bin"
cat > "$W/bin/curl" <<'EOF'
#!/usr/bin/env bash
out=""; url=""
while [ $# -gt 0 ]; do
  case "$1" in -o) out=$2; shift 2;; --retry|--retry-delay|--max-time) shift 2;; -*) shift;; *) url=$1; shift;; esac
done
echo "$url" >> "$FAKE_CURL_LOG"
f=$(awk -F'\t' -v u="$url" '$1==u{print $2; exit}' "$FAKE_CURL_ROUTES")
[ -n "$f" ] || { echo "fake curl: no fixture for $url" >&2; exit 22; }
cp "$f" "$out"
EOF
chmod +x "$W/bin/curl"

# ---- fixtures: esearch/esummary JSON in the E-utilities shape, md5checksums.txt and gzipped protein FASTAs --------
cat > "$W/fixtures.py" <<'EOF'
"""Write fixture responses and the routes table for one scenario. Accessions are invented (GC?_9000000xx)."""
import gzip, hashlib, json, os, sys, urllib.parse

w, scenario = sys.argv[1], sys.argv[2]
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
F = "https://ftp.ncbi.nlm.nih.gov/genomes/all"
TOOL = "resistomap_csc_fetch_aod"
d = os.path.join(w, scenario); os.makedirs(d, exist_ok=True)
routes = []


def put(url, name, data):
    p = os.path.join(d, name)
    open(p, "wb").write(data if isinstance(data, bytes) else data.encode())
    routes.append((url, p))


def doc(acc, gb, wgs, strain, rs_folder="", gb_folder="", props=("latest", "latest_genbank"), key="strain"):
    return {"assemblyaccession": acc, "synonym": {"genbank": gb, "refseq": acc if acc.startswith("GCF") else ""},
            "wgs": wgs, "biosource": {"infraspecieslist": [{"sub_type": key, "sub_value": strain}], "isolate": ""},
            "ftppath_refseq": rs_folder, "ftppath_genbank": gb_folder, "propertylist": list(props)}


def organism(org, docs, tag):
    q = urllib.parse.urlencode({"db": "assembly", "term": f'"{org}"[Organism]', "retmode": "json", "retmax": "500",
                                "tool": TOOL})
    ids = [str(i) for i in range(len(docs))]
    ids = [f"{tag}{i}" for i in ids]
    put(f"{E}/esearch.fcgi?{q}", f"{tag}.esearch.json",
        json.dumps({"esearchresult": {"count": str(len(ids)), "idlist": ids}}))
    q = urllib.parse.urlencode({"db": "assembly", "id": ",".join(ids), "retmode": "json", "tool": TOOL})
    put(f"{E}/esummary.fcgi?{q}", f"{tag}.esummary.json",
        json.dumps({"result": {"uids": ids, **dict(zip(ids, docs))}}))


def folder(acc, name, proteins, protein_file=True, bad_md5=False):
    url = f"{F}/{acc[:3]}/{acc[4:7]}/{acc[7:10]}/{acc[10:13]}/{name}"
    gz = gzip.compress("".join(f">{p} hypothetical protein\nMSTNPKPQRK\n" for p in proteins).encode(), mtime=0)
    md5 = hashlib.md5(gz).hexdigest() if not bad_md5 else "0" * 32
    lines = f"{'1' * 32}  ./{name}_genomic.fna.gz\n" + (f"{md5}  ./{name}_protein.faa.gz\n" if protein_file else "")
    put(f"{url}/md5checksums.txt", f"{name}.md5", lines)
    put(f"{url}/{name}_protein.faa.gz", f"{name}.faa.gz", gz)
    return url.replace("https://", "ftp://")


cfg = ["label\torganism\tstrain\taccession\tnote"]
if scenario == "good":
    bg_rs = folder("GCF_900000011.1", "GCF_900000011.1_ASM1v1", ["WP_1.1", "WP_2.1", "WP_3.1"])
    organism("Brenneria goodwinii", [
        doc("GCF_900000011.1", "GCA_900000011.1", "MJLX01", "FRB141", rs_folder=bg_rs, gb_folder=bg_rs),
        doc("GCA_900000012.1", "GCA_900000012.1", "ABCD01", "OBR1")], "bg")
    q97 = folder("GCF_900000021.1", "GCF_900000021.1_ASM21v1", ["WP_97.1", "WP_98.1"])
    q124 = folder("GCA_900000022.2", "GCA_900000022.2_ASM22v2", ["KAB1.1"])
    n78 = folder("GCF_900000023.2", "GCF_900000023.2_ASM23v2", ["WP_78.1", "WP_79.1", "WP_80.1", "WP_81.1"])
    organism("Gibbsiella quercinecans", [
        doc("GCF_900000021.1", "GCA_900000021.1", "AAAA01", "FRB97", rs_folder=q97),
        doc("GCA_900000022.2", "GCA_900000022.2", "AAAB02", "FRB 124", gb_folder=q124),
        doc("GCA_900000023.1", "GCA_900000023.1", "AAAC01", "N78", gb_folder=n78.replace("23.2", "23.1"),
            props=("replaced_genbank",)),
        doc("GCF_900000023.2", "GCA_900000023.2", "AAAC02", "N78", rs_folder=n78),
        doc("GCA_900000024.1", "GCA_900000024.1", "AAAD01", "FRB18", gb_folder=n78)], "gq")
    cfg += ["b_goodwinii_FRB141\tBrenneria goodwinii\tFRB141\tMJLX00000000\tx",
            "g_quercinecans_FRB97\tGibbsiella quercinecans\tFRB97\tresolve\tx",
            "g_quercinecans_FRB124\tGibbsiella quercinecans\tFRB124\tresolve\tx",
            "g_quercinecans_N78\tGibbsiella quercinecans\tN78\tresolve\tx"]
else:
    one = {"noprotein": dict(protein_file=False), "badmd5": dict(bad_md5=True)}.get(scenario, {})
    f = folder("GCA_900000031.1", "GCA_900000031.1_ASM31v1", ["P1.1"], **one)
    docs = [doc("GCA_900000031.1", "GCA_900000031.1", "AAAE01", "FRB97", gb_folder=f)]
    if scenario == "twice":
        docs.append(doc("GCA_900000032.1", "GCA_900000032.1", "AAAF01", "FRB-97", gb_folder=f))
    if scenario == "offsite":
        docs = [doc("GCA_900000031.1", "GCA_900000031.1", "AAAE01", "FRB97", gb_folder="https://example.org/x/GCA_1")]
    accession, strain = {"wgsstrain": ("AAAE00000000", "N78"), "nostrain": ("resolve", "N99")}.get(
        scenario, ("resolve", "FRB97"))
    organism("Gibbsiella quercinecans", docs, "gq")
    cfg += [f"g\tGibbsiella quercinecans\t{strain}\t{accession}\tx"]
open(os.path.join(d, "config.tsv"), "w").write("# fixture\n" + "\n".join(cfg) + "\n")
open(os.path.join(d, "routes.tsv"), "w").write("".join(f"{u}\t{p}\n" for u, p in routes))
EOF

run() {  # run <scenario> [--i-approve]: exit code in $W/<scenario>.rc, output in $W/<scenario>.out
  local s=$1; shift
  $PY -I "$W/fixtures.py" "$W" "$s"
  : > "$W/$s/urls.log"; rm -rf "$W/$s/out"
  set +e
  PATH="$W/bin:$PATH" FAKE_CURL_LOG="$W/$s/urls.log" FAKE_CURL_ROUTES="$W/$s/routes.tsv" \
    AOD_CONFIG="$W/$s/config.tsv" bash "$S" "$@" "$W/$s/out" > "$W/$s.out" 2>&1
  echo $? > "$W/$s.rc"
  set -e
}
prov() { awk -F'\t' -v l="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $1==l{print $h[c]}' \
  "$W/good/out/provenance.tsv"; }

# ---- (a) the plan ---------------------------------------------------------------------------------------------------
run good
ok "without --i-approve it exits 1" '[ "$(cat "$W"/good.rc)" = 1 ]'
ok "without --i-approve it makes no request at all" '[ ! -s "$W"/good/urls.log ]'
ok "without --i-approve it writes nothing" '[ ! -e "$W"/good/out ]'
ok "the plan names every row and its exact esearch URL" \
  '[ "$(grep -c "esearch.fcgi?db=assembly&term=%22.*%22%5BOrganism%5D&retmode=json&retmax=500" "$W"/good.out)" = 4 ] \
   && grep -q "b_goodwinii_FRB141" "$W"/good.out && grep -q "g_quercinecans_N78" "$W"/good.out'
ok "the plan says the run made no network call" 'grep -q "made no network call" "$W"/good.out'

# ---- (b) the four rows ----------------------------------------------------------------------------------------------
run good --i-approve
ok "with --i-approve the fixture run finishes" '[ "$(cat "$W"/good.rc)" = 0 ] || { cat "$W"/good.out; false; }'
ok "four requests per row, 16 in all, in the order esearch, esummary, md5checksums, protein" \
  '[ "$(sed -E "s#.*/(esearch|esummary)\.fcgi.*#\1#; s#.*/md5checksums.txt#md5#; s#.*_protein.faa.gz#faa#" \
       "$W"/good/urls.log | tr "\n" " ")" = "$(printf "esearch esummary md5 faa %.0s" 1 2 3 4)" ]'
ok "every request is to eutils.ncbi.nlm.nih.gov or ftp.ncbi.nlm.nih.gov/genomes/all over https" \
  '! grep -vE "^https://(eutils\.ncbi\.nlm\.nih\.gov/entrez/eutils/|ftp\.ncbi\.nlm\.nih\.gov/genomes/all/)" \
     "$W"/good/urls.log'
ok "only protein FASTAs are downloaded, never a genomic file" '! grep -q "_genomic" "$W"/good/urls.log'
ok "FRB141: the WGS master MJLX00000000 picks the MJLX assembly, RefSeq folder" \
  '[ "$(prov b_goodwinii_FRB141 accession_requested)" = MJLX00000000 ] \
   && [ "$(prov b_goodwinii_FRB141 accession_used)" = GCF_900000011.1 ]'
ok "FRB97 is resolved by strain" '[ "$(prov g_quercinecans_FRB97 accession_used)" = GCF_900000021.1 ]'
ok "FRB124 is resolved although NCBI writes it 'FRB 124'; GenBank folder when there is no RefSeq one" \
  '[ "$(prov g_quercinecans_FRB124 accession_used)" = GCA_900000022.2 ]'
ok "N78: the replaced version is left out and the latest one used" \
  '[ "$(prov g_quercinecans_N78 accession_used)" = GCF_900000023.2 ]'
ok "provenance.tsv has the old columns plus url, one row per genome" \
  '[ "$(head -1 "$W"/good/out/provenance.tsv)" = "$(printf "label\torganism\tstrain\taccession_requested\taccession_used\tproteins\tsha256\tfetched_utc\turl")" ] \
   && [ "$(wc -l < "$W"/good/out/provenance.tsv)" = 5 ]'
ok "url is the protein FASTA actually fetched" \
  '[ "$(prov g_quercinecans_N78 url)" = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/900/000/023/GCF_900000023.2_ASM23v2/GCF_900000023.2_ASM23v2_protein.faa.gz" ] \
   && grep -qxF "$(prov g_quercinecans_N78 url)" "$W"/good/urls.log'
ok "proteins and sha256 describe the written FASTA" \
  '[ "$(prov g_quercinecans_N78 proteins)" = 4 ] && [ "$(prov b_goodwinii_FRB141 proteins)" = 3 ] \
   && [ "$(prov g_quercinecans_FRB97 sha256)" = "$(sha256sum "$W"/good/out/g_quercinecans_FRB97.faa | cut -d" " -f1)" ]'
ok "fetched_utc is an ISO UTC time" '[[ "$(prov g_quercinecans_FRB124 fetched_utc)" =~ ^20[0-9-]{8}T[0-9:]{8}Z$ ]]'
ok "headers are relabelled <label>|<protein id>, as the candidate step expects" \
  '[ "$(grep "^>" "$W"/good/out/g_quercinecans_FRB97.faa | tr "\n" " ")" = ">g_quercinecans_FRB97|WP_97.1 >g_quercinecans_FRB97|WP_98.1 " ]'

# ---- (c) the stops --------------------------------------------------------------------------------------------------
stops() {  # stops <scenario> <message regex>
  run "$1" --i-approve
  [ "$(cat "$W/$1.rc")" != 0 ] && grep -qE "$2" "$W/$1.out" && [ ! -e "$W/$1/out/provenance.tsv" ] \
    && [ ! -e "$W/$1/out/g.faa" ]
}
ok "an assembly without a protein file stops and says so, and nothing is predicted or written" \
  'stops noprotein "has no protein file" && ! grep -q "_protein.faa.gz$" "$W"/noprotein/urls.log'
ok "two assemblies with the same strain stop and are listed" 'stops twice "2 assemblies have strain FRB97, not one: GCA_900000031.1, GCA_900000032.1"'
ok "a WGS match whose strain is another one stops" 'stops wgsstrain "its strain is .*FRB97.*not N78"'
ok "a folder outside the NCBI FTP genomes tree stops before any download from it" \
  'stops offsite "is not under https://ftp.ncbi.nlm.nih.gov/genomes/all/" && ! grep -q example.org "$W"/offsite/urls.log'
ok "a protein file that does not match its md5 stops" 'stops badmd5 "does not match its md5"'

# ---- (d) the text ---------------------------------------------------------------------------------------------------
ok "the script needs no NCBI datasets" '! grep -qE "(^|[^a-z_])datasets +(summary|download)|command -v datasets" "$S"'
ok "every request goes through get(), which pauses first" \
  '[ "$(grep -c "curl --fail" "$S")" = 1 ] && grep -A2 "^get() {" "$S" | grep -q "sleep \"\$PAUSE\""'
ok "the default pause is within NCBI's 3 requests a second" \
  '[ "$(sed -n "s/^PAUSE=\${AOD_PAUSE:-\([0-9.]*\)}$/\1/p" "$S")" = 1 ]'

# ---- (e) patch 37f: --lookup ---------------------------------------------------------------------------------------
cp "$W"/good/urls.log "$W"/approve_urls.log
run good --lookup
ok "--lookup exits 0" '[ "$(cat "$W"/good.rc)" = 0 ] || { cat "$W"/good.out; false; }'
ok "--lookup makes only the esearch and esummary requests, two per genome" \
  '[ "$(wc -l < "$W"/good/urls.log)" = 8 ] \
   && ! grep -vE "^https://eutils\.ncbi\.nlm\.nih\.gov/entrez/eutils/(esearch|esummary)\.fcgi\?" "$W"/good/urls.log'
ok "--lookup downloads nothing and writes no output folder" '[ ! -e "$W"/good/out ]'
ok "--lookup leaves resources/ untouched (no write outside its temp folder in the script)" \
  '[ -z "$(sed -n "/^if \[ \"\$MODE\" = \"--lookup\" \]/,/^fi/p" "$S" | grep -E ">|mkdir|mv |cp " | grep -v "\$tmp/")" ]'
ok "--lookup prints label, strain, chosen assembly and FTP folder per genome" \
  'grep -qx "g_quercinecans_FRB124" "$W"/good.out && grep -q "strain:      FRB124" "$W"/good.out \
   && grep -q "assembly:    GCA_900000022.2" "$W"/good.out \
   && grep -q "ftp folder:  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/900/000/022/GCA_900000022.2_ASM22v2$" "$W"/good.out \
   && [ "$(grep -c "^  assembly:" "$W"/good.out)" = 4 ]'
ok "the md5 and protein URLs --lookup prints are exactly the ones --i-approve fetched" \
  '[ "$(sed -n "s/^  \(md5\|protein\): *//p" "$W"/good.out | sort)" \
     = "$(grep -E "md5checksums.txt$|_protein.faa.gz$" "$W"/approve_urls.log | sort)" ]'
run twice --lookup
ok "--lookup stops when a strain matches more than one assembly" \
  '[ "$(cat "$W"/twice.rc)" != 0 ] && grep -q "2 assemblies have strain FRB97, not one" "$W"/twice.out \
   && ! grep -q "md5checksums" "$W"/twice/urls.log'
run nostrain --lookup
ok "--lookup stops when the strain matches no assembly" \
  '[ "$(cat "$W"/nostrain.rc)" != 0 ] && grep -q "no assembly in the esummary answer has strain N99" "$W"/nostrain.out \
   && grep -q "could not choose an assembly" "$W"/nostrain.out'
run good
ok "without --lookup or --i-approve it is still the plan: exit 1, no request" \
  '[ "$(cat "$W"/good.rc)" = 1 ] && [ ! -s "$W"/good/urls.log ] && grep -q -- "--lookup" "$W"/good.out'

[ "$fail" = 0 ] && echo "all checks passed" || { echo "some checks FAILED"; exit 1; }
