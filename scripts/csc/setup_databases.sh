#!/usr/bin/env bash
# Download, check (sha256) and index every database the CSC route downloads itself, one folder per database under
# DB_ROOT (config/csc/route.env). GTDB-Tk R232, eggNOG 5.0.2, CheckM2 database v3 and Kraken2 PlusPF 2026-02-26 are CSC
# copies and are not downloaded; `kraken2` only checks the CSC copy (md5 + sha256) in a small Slurm job. Values: config/csc/databases_csc.yaml.
#
# Run on a Roihu login node (it has internet: NCBI and GTDB answered 200, Anbu 2026-12-03), AFTER scripts/csc/build_software.sh (the index
# tools come from the CSC modules and the Tykky environments).
#   bash scripts/csc/setup_databases.sh            # all databases
#   bash scripts/csc/setup_databases.sh card bacmet  # only these
# Each database writes <DB_ROOT>/<folder>/RECORD.tsv (file, sha256, expected, status, date) and .done. A folder with
# .done is skipped. Any sha256 mismatch stops the script. Where no sha256 was published or known before
# (geNomad 1.9, PHI-base FASTA 2026-11-23) the value found is recorded as "recorded".
# UNTESTED: written on the workstation without CSC access; nothing has been downloaded with it.
set -euo pipefail
source "$(dirname "$0")/common.sh"
# No module in this shell: makeblastdb and diamond start through scripts/csc/bin/modtool, each with `module purge` and
# only its own module (config/csc/tool_modules.tsv).
if type module > /dev/null 2>&1; then module purge > /dev/null 2>&1 || true; fi
for e in kma amrfinderplus rgi args_oap abricate; do PATH=$ENV_ROOT/$e/bin:$PATH; done
PATH=$TOP/scripts/csc/bin:$PATH
export PATH
mkdir -p "$DB_ROOT"
TODAY=$(date -u +%F)
# record() below (file sha256 -> RECORD.tsv) replaces common.sh's record() (sbatch -> submitted.tsv); the sbatch calls
# of this script use record_submit, the same as common.sh's record().
record_submit() {
  mkdir -p "$(dirname "$SUBMITTED")"
  [ -s "$SUBMITTED" ] || echo -e "time\tkind\tname\tmode\tjobid\thours\tmem_gb\tdisk_gb" > "$SUBMITTED"
  echo -e "$(date -u +%FT%TZ)\t$1\t$2\t$3\t$4\t$5\t$6\t$7" >> "$SUBMITTED"
}

record() {  # <folder> <file> <expected sha256 or -> : check and append to RECORD.tsv
  local d=$1 f=$2 exp=$3 got status
  got=$(sha256sum "$d/$f" | cut -d' ' -f1)
  if [ "$exp" = "-" ]; then status=recorded
  elif [ "$got" = "$exp" ]; then status=ok
  else echo -e "$f\t$got\t$exp\tMISMATCH\t$TODAY" >> "$d/RECORD.tsv"; die "$d/$f: sha256 $got, expected $exp"; fi
  echo -e "$f\t$got\t$exp\t$status\t$TODAY" >> "$d/RECORD.tsv"
  echo "  $f $status"
}
start() { D=$DB_ROOT/$1; [ -e "$D/.done" ] && { echo "skip $1 (done)"; return 1; }; rm -rf "$D"; mkdir -p "$D"; \
          echo -e "file\tsha256\texpected\tstatus\tdate" > "$D/RECORD.tsv"; echo "== $1"; return 0; }
finish() { touch "$D/.done"; }
fetch() { curl -fL --retry 5 -o "$2" "$1"; }
kma_blast() {  # <dir> <fasta> <name>
  mkdir -p "$1/kma" "$1/blast"
  kma_index -i "$2" -o "$1/kma/$3" > "$1/kma/$3.index.log" 2>&1
  makeblastdb -in "$2" -dbtype nucl -out "$1/blast/$3" -title "$3" -parse_seqids > "$1/blast/$3.log" 2>&1 \
    || makeblastdb -in "$2" -dbtype nucl -out "$1/blast/$3" -title "$3" > "$1/blast/$3.log" 2>&1
}
prot() {  # <dir> <faa> <name>
  mkdir -p "$1/diamond" "$1/blast"
  diamond makedb --in "$2" -d "$1/diamond/$3" > "$1/diamond/$3.log" 2>&1
  makeblastdb -in "$2" -dbtype prot -out "$1/blast/$3" -title "$3" > "$1/blast/$3.prot.log" 2>&1
}
join_fsa() {  # <repo dir> <out> [exclude...] : top-level *.fsa in C-locale name order, final newline added
  local repo=$1 out=$2; shift 2
  local list; list=$(cd "$repo" && LC_ALL=C ls *.fsa | LC_ALL=C sort)
  for x in "$@"; do list=$(grep -v -x -e "$x" <<< "$list" || true); done
  (cd "$repo" && for f in $list; do awk 1 "$f"; done) > "$out"
}
conda_pkg_extract() {  # <package.conda> <dest> <member path prefix>: unpack one subtree of a .conda package
  local tmp; tmp=$(mktemp -d); unzip -q -o "$1" 'pkg-*.tar.zst' -d "$tmp"
  tar --zstd -xf "$tmp"/pkg-*.tar.zst -C "$2" "$3"; rm -rf "$tmp"
}

# Kraken2 = CSC's copy of PlusPF 2026-02-26 ($KRAKEN2_DB, Anbu 2026-12-04): nothing is downloaded. hash.k2d is 111 GB,
# so the check runs as a small Slurm job: on a login node this function submits it (DRY=1 prints the sbatch line);
# inside the job it checks every file of pluspf.md5 that is in the folder (one read per file: md5 and sha256) and writes
# <DB_ROOT>/kraken2_pluspf_20260226/RECORD.tsv. The k2_pluspf_20260226.tar.gz line of pluspf.md5 is ignored.
K2_NEED="hash.k2d opts.k2d taxo.k2d seqid2taxid.map names.dmp nodes.dmp"
K2_HASH_BYTES=111000701836
db_kraken2() {
  [ -e "$DB_ROOT/kraken2_pluspf_20260226/.done" ] && { echo "skip kraken2_pluspf_20260226 (done)"; return 0; }
  [ -s "$KRAKEN2_DB/pluspf.md5" ] || die "kraken2: no $KRAKEN2_DB/pluspf.md5"
  if [ -z "${SLURM_JOB_ID:-}" ]; then
    mkdir -p "$TOP/logs/public_bats_csc/slurm"
    local cmd=(sbatch --parsable --job-name pbcsc_kraken2_check --account="$PROJECT" --partition=small --nodes 1 --ntasks 1
         --cpus-per-task 2 --mem 4G --time 02:00:00 --output "$TOP/logs/public_bats_csc/slurm/%x_%j.out"
         --wrap "bash $TOP/scripts/csc/setup_databases.sh kraken2") id
    if [ "${DRY:-0}" = 1 ]; then printf '%q ' "${cmd[@]}"; echo
    else id=$("${cmd[@]}"); id=${id%%;*}; record_submit db_check kraken2 - "$id" 2 4 0
      echo "submitted the Kraken2 check: job $id (log logs/public_bats_csc/slurm/pbcsc_kraken2_check_$id.out)"; fi
    return 0
  fi
  start kraken2_pluspf_20260226 || return 0; cd "$D"
  [ "$(stat -L -c %s "$KRAKEN2_DB/hash.k2d")" = "$K2_HASH_BYTES" ] || die "kraken2: hash.k2d is not $K2_HASH_BYTES bytes"
  local py=python3; [ -x "$ENV_ROOT/snakemake/bin/python" ] && py=$ENV_ROOT/snakemake/bin/python
  "$py" -I - "$KRAKEN2_DB" "$D/RECORD.tsv" "$TODAY" $K2_NEED <<'PY'
import hashlib, os, sys, time
db, rec, today, need = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
listed = {}
for line in open(os.path.join(db, "pluspf.md5")):
    p = line.split()
    if len(p) < 2:
        continue
    name = os.path.basename(p[-1].lstrip("*"))
    if name.endswith(".tar.gz"):
        continue  # the archive itself, not in the folder
    listed[name] = p[0].lower()
print(f"pluspf.md5: {len(listed)} files listed (archive line ignored)", flush=True)
bad = []
with open(rec, "a") as out:
    for name in sorted(listed):
        path = os.path.join(db, name)
        if not os.path.exists(path):
            out.write(f"{name}\t-\tmd5 {listed[name]}\tabsent (not in the CSC copy)\t{today}\n")
            print(f"  {name} absent", flush=True)
            continue
        md5, sha, t = hashlib.md5(), hashlib.sha256(), time.time()
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(64 << 20), b""):
                md5.update(chunk); sha.update(chunk)
        ok = md5.hexdigest() == listed[name]
        out.write(f"{name}\t{sha.hexdigest()}\tmd5 {listed[name]}\t{'ok' if ok else 'MD5 MISMATCH ' + md5.hexdigest()}\t{today}\n")
        print(f"  {name} {'ok' if ok else 'MD5 MISMATCH'} ({time.time() - t:.0f} s)", flush=True)
        if not ok:
            bad.append(f"{name} (md5 mismatch)")
    sha = hashlib.sha256(open(os.path.join(db, "pluspf.md5"), "rb").read()).hexdigest()
    out.write(f"pluspf.md5\t{sha}\t-\trecorded\t{today}\n")
for name in need:
    if name not in listed:
        bad.append(f"{name} (not in pluspf.md5)")
    elif not os.path.exists(os.path.join(db, name)):
        bad.append(f"{name} (missing)")
if bad:
    sys.exit("kraken2: " + ", ".join(bad))
PY
  finish; echo "Kraken2 PlusPF checked: $D/RECORD.tsv"; }

db_checkm1() { start checkm1 || return 0; cd "$D"
  fetch https://data.ace.uq.edu.au/public/CheckM_databases/checkm_data_2015_01_16.tar.gz checkm_data.tar.gz
  record "$D" checkm_data.tar.gz 971ec469348bd6c3d9eb96142f567f12443310fa06c1892643940f35f86ac92c
  tar -xzf checkm_data.tar.gz && rm checkm_data.tar.gz
  got=$(find . -type f ! -name .dmanifest ! -name RECORD.tsv | LC_ALL=C sort | xargs sha256sum | sha256sum | cut -d' ' -f1)
  [ "$got" = 1c15d2866776c58fdd55037c92fd23e3c923f2351ad857ca80417d0362287a0c ] || die "checkm1 folder digest $got"
  echo -e "folder_without_dmanifest\t$got\t1c15d286…\tok\t$TODAY" >> RECORD.tsv; finish; }

db_card() { start card || return 0; cd "$D"; mkdir -p archive rgi
  fetch https://card.mcmaster.ca/download/0/broadstreet-v4.0.2.tar.bz2 broadstreet-v4.0.2.tar.bz2
  record "$D" broadstreet-v4.0.2.tar.bz2 94b89501fc26daafbe65e4151c17a8b007dc1272c4f8201737e44e44cdd4c065
  tar -xjf broadstreet-v4.0.2.tar.bz2 -C archive
  for f in nucleotide_fasta_protein_homolog_model.fasta card.json aro_index.tsv; do cp "$(find archive -name "$f" | head -1)" .; done
  P=$(find archive -name protein_fasta_protein_homolog_model.fasta | head -1); cp "$P" protein_fasta_protein_homolog_model.fasta
  record "$D" nucleotide_fasta_protein_homolog_model.fasta 0958aceb7e0232a887d236811d60f9ab4fbcef1e194ca02cb53bf63712815dbf
  record "$D" protein_fasta_protein_homolog_model.fasta 86346a3e34a381a17101ba1dd8aba6e18161fc5369f61532952a292b25d3c788
  record "$D" card.json d9a0576e6068762b224c9d3b0f6ec76083e3bfd7323e0f73d1584ef8e2ae7c0f
  kma_blast "$D" nucleotide_fasta_protein_homolog_model.fasta card_homolog
  prot "$D" protein_fasta_protein_homolog_model.fasta card_homolog
  (cd rgi && rgi load --card_json ../card.json --local > load.log 2>&1); finish; }

db_resfinder() { start resfinder || return 0; cd "$D"
  git clone -q https://bitbucket.org/genomicepidemiology/resfinder_db.git repo
  git -C repo checkout -q eb6c21ae9876b672950ee084630e7b3dfb1790e7
  join_fsa repo resfinder.fsa
  record "$D" resfinder.fsa e07b6b28e1c908f8d4ef97c9d3fdece6dd60ff50f159322733bfa344303aeaeb
  kma_blast "$D" resfinder.fsa resfinder; finish; }

db_resfinderfg() { start resfinderfg || return 0; cd "$D"
  git clone -q https://bitbucket.org/genomicepidemiology/resfinderfg_db.git repo
  git -C repo checkout -q 51d65e12c35f34a181933cff3a3e2d0b3d68dd2f
  join_fsa repo resfinderfg.fsa all.fsa ARDs_functional_metagenomics_redundant.fsa
  record "$D" resfinderfg.fsa b80688b4c312706195e72887bf47a637ef18a3d0f7c732c8a3d9ca8c7ee9a71e
  kma_blast "$D" resfinderfg.fsa resfinderfg; finish; }

db_amrfinderplus() { start amrfinderplus || return 0; cd "$D"
  # curl, not `wget -r`: wget obeys NCBI's robots.txt and fetched nothing on Roihu (2026-12-03). Every file of the
  # folder is fetched by name from its listing (one page); amrfinder_update fetches the same set. amrfinder_index
  # needs AMR.LIB, AMRProt.fa, taxgroup.tsv and AMR_DNA-<taxgroup>.fa; amrfinder also reads the others below and
  # AMR_DNA-<taxgroup>.tsv (no .tab in database 4.2). Fetched but not read by AMRFinderPlus 4.2.7: amr_targets.fa,
  # mapgenelist.txt, ReferenceGeneCatalog.txt, ReferenceGeneHierarchy.txt, changelog.txt, changes.txt.
  local u=https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/4.2/2026-10-29.1 v=2026-10-29.1 f
  mkdir -p "$v"
  curl -fsSL --retry 5 "$u/" | grep -o 'href="[^"/?]*"' | sed 's/^href="//; s/"$//' | LC_ALL=C sort -u > "$v.files"
  [ -s "$v.files" ] || die "amrfinderplus: no file names in the listing of $u/"
  while read -r f; do fetch "$u/$f" "$v/$f"; done < "$v.files"
  for f in AMR.LIB AMRProt.fa AMRProt-mutation.tsv AMRProt-suppress.tsv AMRProt-susceptible.fa AMRProt-susceptible.tsv \
           AMR_CDS.fa database_format_version.txt fam.tsv taxgroup.tsv version.txt; do
    [ -s "$v/$f" ] || die "amrfinderplus: $v/$f missing or empty after download"; done
  ls "$v"/AMR_DNA-*.fa > /dev/null 2>&1 || die "amrfinderplus: no AMR_DNA-<taxgroup>.fa in $v"
  for f in "$v"/AMR_DNA-*.fa; do [ -s "${f%.fa}.tsv" ] || die "amrfinderplus: ${f%.fa}.tsv missing"; done
  [ "$(cat "$v/version.txt")" = "$v" ] || die "amrfinderplus: $v/version.txt is $(cat "$v/version.txt")"
  echo "  $(wc -l < "$v.files") files fetched, $(ls "$v"/AMR_DNA-*.fa | wc -l) AMR_DNA taxgroups"
  record "$D" 2026-10-29.1/AMR_CDS.fa 12edc653f90c83bf4bb636c0b65a12f58d93eeb8413f44e1fb32eec164e448bb
  record "$D" 2026-10-29.1/AMRProt.fa c60040cddf242e012601cc50beb295bcb4e721d290b8d9fe9e1992034902319f
  amrfinder_index 2026-10-29.1 > amrfinder_index.log 2>&1 && ln -sfn 2026-10-29.1 latest
  kma_blast "$D" latest/AMR_CDS.fa amrfinderplus_cds; finish; }

db_megares() { start megares || return 0; cd "$D"
  fetch https://www.meglab.org/downloads/megares_v3.00.zip megares_v3.00.zip
  record "$D" megares_v3.00.zip bcc0db61c2817fa2368dfa2ec875dd246f02aa806ff1a015209ed396def8550c
  unzip -q -o megares_v3.00.zip -d .
  record "$D" megares_v3.00/megares_database_v3.00.fasta db21c6779379937aec8ecde35bf134c444d07eb77c80876e61e2353154c101e5
  kma_blast "$D" megares_v3.00/megares_database_v3.00.fasta megares_v3.00
  git clone -q https://github.com/Microbial-Ecology-Group/MEGARes_db_maintenance.git v4repo
  git -C v4repo checkout -q d0dcb8b760faa2b153eb291847797f80ebd4f99b
  mkdir -p megares_v4.00 && cp v4repo/database_files/v4/* megares_v4.00/
  record "$D" megares_v4.00/megares_database_v4.00.fasta 6bc6ae2e0c9a83bf2f1f6a98e5b202249e46e9b02de54a8bd7104244850e4cf0
  kma_blast "$D" megares_v4.00/megares_database_v4.00.fasta megares_v4.00; finish; }

db_sarg() { start sarg_argsoap || return 0; cd "$D"; mkdir -p pkg
  # ARGs-OAP 3.2.4, the first manuscript's package (Anbu 2026-12-03: pinned, not 4.0.0); checksums of
  # config/databases.yaml (sarg, cell_count_markers), so SARG and ko30 are byte-identical to the first manuscript.
  fetch https://conda.anaconda.org/bioconda/noarch/args_oap-3.2.4-pyhdfd78af_0.tar.bz2 args_oap.tar.bz2
  record "$D" args_oap.tar.bz2 1f8cb9ca685ed80a7635c5e8ed36b9cd914b9cc7503a94030203aa013d47625b
  tar -xjf args_oap.tar.bz2 -C pkg site-packages/args_oap/db
  cp -p pkg/site-packages/args_oap/db/* . && rm -rf pkg args_oap.tar.bz2
  record "$D" sarg.fasta 2c1aba5afa715f96be4c5913b94464eb7a231e87d3d8e61f1bda9129fedc74a7
  record "$D" single-component_structure.txt 737c30a13936cc670f5784c93326c72fbe6c9639e4c9a5e9545596201799a5da
  record "$D" two-component_structure.txt a56bef31575f70e5a75fdd92f70d229e7d52994a7d43603c1f869c607d6046fe
  record "$D" multi-component_structure.txt 265f365cc2e36fe120320467df9fe6e367bc10a3e6fc5c9bc612e2ac5ef0b150
  record "$D" ko30.fasta ca850df8aa4c37b19e0701c5e893058e6568b1ddaa3c0cda7ae71bd5440831db
  for f in *.fasta; do case $f in sarg.fasta|ko30.fasta) ;; *) record "$D" "$f" - ;; esac; done
  # The indexes ARGs-OAP would otherwise try to build inside its read-only image on first use; scripts/csc/bin/hostexec
  # binds this folder over the package's db folder (2026-12-07). make_db hides diamond/bwa errors: check the files.
  for f in sarg.fasta ko30.fasta gg85.fasta; do args_oap make_db -i "$D/$f" > "make_db_$f.log" 2>&1 || die "args_oap make_db $f (see $D/make_db_$f.log)"; done
  for f in sarg.fasta.dmnd sarg.fasta.pdb ko30.fasta.dmnd ko30.fasta.pdb gg85.fasta.bwt gg85.fasta.ndb; do
    [ -s "$D/$f" ] || die "args_oap make_db: no $D/$f"; done
  finish; }

db_bacmet() { start bacmet || return 0; cd "$D"
  fetch http://bacmet.biomedicine.gu.se/download/BacMet2_EXP_database.fasta BacMet2_EXP_database.fasta
  fetch http://bacmet.biomedicine.gu.se/download/BacMet2_EXP.753.mapping.txt BacMet2_EXP.753.mapping.txt
  record "$D" BacMet2_EXP_database.fasta e62756aafc1c653cdd1408fdbf558fd396ce1ef7ad99f2af50b0a6b67d00dd45
  record "$D" BacMet2_EXP.753.mapping.txt d7f18a9a2b9bb5ae12a906dd37bef43147158e8ec43ecbe300f2c6776f374f8e
  prot "$D" BacMet2_EXP_database.fasta bacmet2_exp; finish; }

db_abricate() { start abricate || return 0; cd "$D"; mkdir -p pkg
  fetch https://conda.anaconda.org/bioconda/noarch/abricate-1.4.0-h05cac1d_0.conda abricate.conda
  record "$D" abricate.conda 757c2b5c9a3ae432da29cb8987691da67082a5482a3ddbe6ca49cfd957217302
  conda_pkg_extract abricate.conda pkg db
  declare -A S=([ncbi]=8ad5aa5610a6eb8a405aa900f1e4fce570ac0a6668674e20a79dbc35d91c0892
                [argannot]=8269a6c3d8224677032447dc1223e4a570ffef4c81da1ebef4336fe2915f6b6c
                [vfdb]=e827dddb1841f7d31cd1bcf03dbfd45a0959648786ee70ae21a647475de15dce
                [victors]=a3a94ca4d26f0db460d7794d87142996c6a2e024a6b44159db12ec51bb927342
                [ecoli_vf]=dfb39a5b0e3c86ae66aa387098cb868128275aaa6c5c2c18f4f792ceef29dcd0)
  for x in ncbi argannot vfdb victors ecoli_vf; do mkdir -p "$x"; cp -p "pkg/db/$x/sequences" "$x/"; record "$D" "$x/sequences" "${S[$x]}"; done
  rm -rf pkg abricate.conda
  abricate --datadir "$D" --setupdb > setupdb.log 2>&1
  for x in ncbi argannot; do kma_index -i "$x/sequences" -o "$x/kma_$x" > "$x/kma.log" 2>&1; done
  finish; }   # VFDB/Victors/ecoli_vf KMA indexes: rule virulence_kma_index (screens patch)

db_phibase() { start phibase || return 0; cd "$D"
  fetch https://github.com/PHI-base/data/raw/HEAD/releases/phi-base_v4-19_2026-11-23.fas phi-base_v4-19_2026-11-23.fas
  fetch https://github.com/PHI-base/data/raw/HEAD/releases/phi-base_v4-19_2026-03-25.csv phi-base_v4-19_2026-03-25.csv
  record "$D" phi-base_v4-19_2026-11-23.fas -
  record "$D" phi-base_v4-19_2026-03-25.csv ddef5db169a91a432831f51a88b1042209ee46717e39546a6258399496d32ffc
  finish; }   # DIAMOND database: rule virulence_phibase_subset (screens patch)

db_genomad() { start genomad_db_v1.9 || return 0; cd "$D"
  fetch https://portal.nersc.gov/genomad/__data__/genomad_db_v1.9.tar.gz genomad_db_v1.9.tar.gz
  [ "$(stat -c %s genomad_db_v1.9.tar.gz)" = 842023773 ] || die "genomad_db_v1.9.tar.gz: unexpected size"
  record "$D" genomad_db_v1.9.tar.gz -
  tar -xzf genomad_db_v1.9.tar.gz && rm genomad_db_v1.9.tar.gz
  [ "$(cat genomad_db/version.txt)" = 1.9 ] || die "genomad_db/version.txt is not 1.9"; finish; }

# CGE VirulenceFinder database (Anbu 2026-12-04, fifth virulence database): virulencefinder_db 2.1.0 = tag
# virulencefinder-3.2.1, commit 065b8d1e (2026-06-18), the copy of the workstation check (7757132). Eight FASTA files,
# each sha256 checked against that copy; the tool reads the folder as it is (BLAST on contigs; no KMA index: no read screen).
db_virulencefinder() { start virulencefinder_db || return 0; cd "$D"
  git clone -q https://bitbucket.org/genomicepidemiology/virulencefinder_db.git repo
  git -C repo checkout -q 065b8d1ea87d1a3373f494833805136a9fb6141e
  [ "$(cat repo/VERSION)" = 2.1.0 ] || die "virulencefinder_db: VERSION is not 2.1.0"
  cp -p repo/config repo/notes.txt repo/VERSION repo/*.fsa .
  record "$D" listeria.fsa e6a875a577b032d3f8ff76d62dfe11d211d3e756f024583488c6bb4945b9cf14
  record "$D" s.aureus_exoenzyme.fsa 7faf6990f48c1886bb60460d6553644106bc7ab5d84f84db48e132976c58ef6c
  record "$D" s.aureus_hostimm.fsa bdeb211de379e8ad45ca8a79470ee8918f8c316684b3bdc89b91afa9bfd87cbc
  record "$D" s.aureus_toxin.fsa 2fd2bc118998868ee9aba8d1e0bf9a0055612569658ea2f94cd2073aed076adc
  record "$D" stx.fsa d38530ec5605612ce1e6309092c21e3bd88d2c8e1df062ee4667efa85d66830f
  record "$D" virulence_ecoli.fsa e94e6c6d4dae1ca6b126edcd1572edda7c9a92efe14b42dd1663f971524fe2de
  record "$D" virulence_ent.fsa 1f35ffb74dc58c7946e8ffcb1ea56c58bcad18ada70b0d724d328179e39149e9
  record "$D" virulence_entfm_entls.fsa 6192034ee8bb64bae30bd8a7e91b6ee15a2b339189c75616b1e073336a382bc5
  finish; }

# Host genomes for host read removal (docs/csc/host_genomes.tsv). host_genomes downloads the nuclear assemblies the
# sample sheet needs (or HOST_IDS="<acc> ..."), human GCF_009914755.1 and the mitochondrial genomes, with the NCBI md5
# checked and every sha256 recorded. host_index then submits one Slurm job per combined index
# (scripts/csc/build_host_index.sh: INDEX_CORES / INDEX_MEM / INDEX_HOURS of route.env, --account=$PROJECT,
# --partition=small); DRY=1 prints the sbatch commands only. Login node: downloads only, no index build there.
source "$TOP/scripts/csc/host_genomes.sh"
host_ids() { if [ -n "${HOST_IDS:-}" ]; then echo $HOST_IDS | tr ' ' '\n'; else hg_indexes_of_sheet; fi; }
fetch_genome() {  # <accession>: nuclear assembly into HG_ROOT/<acc>/, NCBI md5 checked, sha256 recorded
  local a=$1 u d f md5 got; d=$HG_ROOT/$a
  [ -e "$d/.done" ] && { echo "skip genome $a (done)"; return 0; }
  u=$(hg_url "$a"); [ -n "$u" ] || die "no URL for $a in $HG_TSV"
  rm -rf "$d"; mkdir -p "$d"; f=$(basename "$u"); echo "== genome $a"
  echo -e "file\tsha256\texpected\tstatus\tdate" > "$d/RECORD.tsv"
  fetch "$u" "$d/$f"; fetch "$(dirname "$u")/md5checksums.txt" "$d/md5checksums.txt"
  md5=$(awk -v f="./$f" '$2==f{print $1}' "$d/md5checksums.txt"); got=$(md5sum "$d/$f" | cut -d' ' -f1)
  [ -n "$md5" ] && [ "$md5" = "$got" ] || die "$a: md5 $got, NCBI lists '$md5'"
  record "$d" "$f" -; touch "$d/.done"
}
fetch_mito() {  # <accession>: one mitochondrial genome (efetch FASTA, as Stage 2), length checked against the table
  local a=$1 d=$HG_ROOT/mito len exp
  [ -s "$d/$a.fasta" ] && { echo "skip mito $a (have)"; return 0; }
  mkdir -p "$d"; [ -s "$d/RECORD.tsv" ] || echo -e "file\tsha256\texpected\tstatus\tdate" > "$d/RECORD.tsv"
  fetch "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$a&rettype=fasta&retmode=text" "$d/$a.fasta.part"
  head -1 "$d/$a.fasta.part" | grep -q "^>$a" || die "mito $a: unexpected FASTA header"
  len=$(grep -v '^>' "$d/$a.fasta.part" | tr -d '\n' | wc -c)
  exp=$(awk -F'\t' -v a="$a" -v ca="$(hg_col mito_accession)" -v cl="$(hg_col mito_length_bp)" 'NR>1 && $ca==a {print $cl; exit}' "$HG_TSV")
  [ "$len" = "$exp" ] || die "mito $a: $len bp, the table says $exp"
  mv "$d/$a.fasta.part" "$d/$a.fasta"; record "$d" "$a.fasta" -
}
db_host_genomes() {
  local ids; ids=$(host_ids)
  for a in $ids $HUMAN; do fetch_genome "$a"; done
  for m in $(for a in $ids; do hg_mitos "$a"; done | sort -u) $HUMAN_MT; do fetch_mito "$m"; done
  echo "host genomes under $HG_ROOT"
}
db_host_index() {
  mkdir -p "$TOP/logs/public_bats_csc/slurm"
  local todo=() a
  for a in $(host_ids); do [ -e "$HI_ROOT/$a/.done" ] || todo+=("$a"); done
  # Size of each build: INDEX_CORES / INDEX_MEM / INDEX_HOURS of route.env; expected 1.2 h (bowtie2-build --large-index
  # of ~5 Gbp on 16 threads), billed max(0.75 x cores, 0.375 x GiB) per hour; the time limit is the most it can cost.
  local r exp_one max_one exp
  r=$(rate_bu "$INDEX_CORES" "${INDEX_MEM%G}" 0)
  exp_one=$(awk -v r="$r" 'BEGIN{printf "%.1f", 1.2 * r}'); max_one=$(awk -v r="$r" -v h="$INDEX_HOURS" 'BEGIN{printf "%.1f", h * r}')
  exp=$(awk -v n="${#todo[@]}" -v e="$exp_one" 'BEGIN{printf "%.1f", n * e}')
  for a in "${todo[@]}"; do
    echo "index $a: $INDEX_CORES cores, $INDEX_MEM memory, time limit $INDEX_HOURS:00:00, $r CPU BU/h -> expected ~$exp_one CPU BU (1.2 h), at most $max_one CPU BU"
  done
  if [ ${#todo[@]} -gt 0 ]; then
    if [ "${DRY:-0}" = 1 ]; then
      # DRY: show the jobs even when the budget cannot be read; a real run still stops there.
      local rem
      if rem=$(remaining_cpu_bu); then echo "budget: ${#todo[@]} host index build(s) expected $exp CPU BU; x $BUDGET_FACTOR = $(awk -v e="$exp" -v f="$BUDGET_FACTOR" 'BEGIN{printf "%.0f", e * f}') needed; $PROJECT has $rem CPU BU left"
      else echo "WARNING: DRY run: the remaining CPU BU of $PROJECT could not be read (see above); a real run would submit nothing. Expected: $exp CPU BU for ${#todo[@]} host index build(s)." >&2; fi
    else budget_guard "$exp" "${#todo[@]} host index build(s)"; fi
  fi
  for a in $(host_ids); do
    [ -e "$HI_ROOT/$a/.done" ] && { echo "skip index $a (done)"; continue; }
    if [ ! -e "$HG_ROOT/$a/.done" ]; then
      [ "${DRY:-0}" = 1 ] || die "genome $a not downloaded: run setup_databases.sh host_genomes first"
      echo "DRY: genome $a not downloaded yet (host_genomes first); its job would be:"
    fi
    cmd=(sbatch --parsable --job-name "pbcsc_index_$a" --account="$PROJECT" --partition=small --nodes 1 --ntasks 1
         --cpus-per-task "$INDEX_CORES" --mem "$INDEX_MEM" --time "$INDEX_HOURS:00:00"
         --output "$TOP/logs/public_bats_csc/slurm/%x_%j.out" --wrap "bash $TOP/scripts/csc/build_host_index.sh $a")
    if [ "${DRY:-0}" = 1 ]; then printf '%q ' "${cmd[@]}"; echo
    else id=$("${cmd[@]}"); id=${id%%;*}; record_submit index "$a" - "$id" "$INDEX_HOURS" "${INDEX_MEM%G}" 0; echo "submitted index $a: job $id"; fi
  done
}

ALL="kraken2 checkm1 card resfinder resfinderfg amrfinderplus megares sarg bacmet abricate phibase genomad virulencefinder host_genomes host_index"
for db in ${*:-$ALL}; do
  [[ " $ALL " == *" $db "* ]] || die "unknown database '$db' (one of: $ALL)"
  ( "db_$db" )
done
if [ "${DRY:-0}" = 1 ]; then echo "DRY run: host_index submitted nothing"; else echo "databases ready under $DB_ROOT; per-folder checks in <folder>/RECORD.tsv"; fi
