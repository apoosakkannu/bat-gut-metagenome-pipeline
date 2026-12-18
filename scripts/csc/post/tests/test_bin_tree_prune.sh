#!/usr/bin/env bash
# scripts/csc/post/bin_tree_prune.py on a small built tree: removed tips, a left-out representative renamed to its
# cluster's next bin, a reference left without bins, the call-out filter, and nothing left out = files unchanged.
# Needs Biopython: PY=<python with Bio> (default: python3 if it has Bio, else scripts/csc/post/bin/treeplot_python).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
if [ -z "${PY:-}" ]; then
  if python3 -c "import Bio" 2>/dev/null; then PY=python3; else PY="$TOP/scripts/csc/post/bin/treeplot_python"; fi
fi
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
B=$W/bin_phylogeny; X=$W/excluded; mkdir -p $B/work $X
printf 'sample\truns\tdiet\nA1\tSRR1\tfruit\nA2\tSRR2\tinsect\nA3\tSRR3\tinsect\n' > $W/samples.tsv

# Selected bins. Cluster c1: SRR1 bin.1 (representative, LEFT OUT), SRR2 bin.1, SRR3 bin.1 (both kept, species match)
# -> the tip is renamed to SRR2 bin.1 (more complete). Cluster c2: SRR1 bin.2 alone, LEFT OUT -> removed, and its
# genus's reference with it. Cluster c3: SRR2 bin.3 (representative, kept), SRR1 bin.3 (no species match, its own
# tip, LEFT OUT) -> removed, c3 keeps its tip. Cluster c4: SRR3 bin.4 alone, kept.
H='bin_id\thost_group\trun_accession\tsample_id\tbin\tquality\tcheckm2_completeness\tcheckm2_contamination\tsize_bp\tcontigs\tgtdb_classification\tgtdb_domain\tgtdb_phylum\tgtdb_class\tgtdb_order\tgtdb_family\tgtdb_genus\tgtdb_species\tgtdb_closest_reference\thas_species_match\tfasta'
row() { printf '%s\tg\t%s\t%s\t%s\thigh\t%s\t1\t%s\t10\td__Bacteria;p__P;c__C;o__O;f__F;g__%s;s__%s\tBacteria\tP\tC\tO\tF\t%s\t%s\tN/A\t%s\truns/%s/refined_bins/%s.fa\n' \
  "$1__$2" "$1" "$3" "$2" "$4" "$5" "$6" "$7" "$6" "$7" "$8" "$1" "$2"; }
{ printf "$H\n"
  row SRR1 bin.1 A1 99 1000 Ga 'Ga x' yes; row SRR2 bin.1 A2 98 1000 Ga 'Ga x' yes; row SRR3 bin.1 A3 97 1000 Ga 'Ga x' yes
  row SRR1 bin.2 A1 95 1000 Gb 'Gb y' yes
  row SRR2 bin.3 A2 96 1000 Gc 'Gc z' yes; row SRR1 bin.3 A1 90 1000 Gc '' no
  row SRR3 bin.4 A3 92 1000 Gd 'Gd w' yes; } > $B/selected_bins.tsv
printf 'cluster\tcluster_size\tbin_id\tis_representative\tcheckm2_completeness\tsize_bp\thas_species_match\tgtdb_classification\n' > $B/clusters.tsv
awk -F'\t' 'NR>1{c=($5=="bin.1")?"c1":($5=="bin.2")?"c2":($5=="bin.3")?"c3":"c4"; n=(c=="c1")?3:(c=="c3")?2:1;
  rep=($1=="SRR1__bin.1"||$1=="SRR1__bin.2"||$1=="SRR2__bin.3"||$1=="SRR3__bin.4")?"yes":"no";
  print c"\t"n"\t"$1"\t"rep"\t"$7"\t"$9"\t"$20"\t"$11}' $B/selected_bins.tsv | sort >> $B/clusters.tsv
printf "$H\tcluster\tcluster_size\ttip_reason\n" > $B/bin_tips.tsv
awk -F'\t' -v OFS='\t' 'NR>1 && ($1=="SRR1__bin.1"||$1=="SRR1__bin.2"||$1=="SRR2__bin.3"||$1=="SRR1__bin.3"||$1=="SRR3__bin.4"){
  c=($5=="bin.1")?"c1":($5=="bin.2")?"c2":($5=="bin.3")?"c3":"c4"; n=(c=="c1")?3:(c=="c3")?2:1;
  r=($1=="SRR1__bin.3")?"no_species_match":"cluster_representative"; print $0,c,n,r}' $B/selected_bins.tsv | sort >> $B/bin_tips.tsv
{ printf 'tip\ttip_kind\tgtdb_classification\tgtdb_phylum\tlineage\tsource\n'
  for b in SRR1__bin.1 SRR1__bin.2 SRR1__bin.3 SRR2__bin.3 SRR3__bin.4; do printf '%s\tbin\tx\tp__P\t\tbin\n' $b; done
  printf 'REF_A\treference\td__Bacteria;g__Ga\tp__P\tg__Ga\tgtdbtk_nearest_reference\n'
  printf 'REF_B\treference\td__Bacteria;g__Gb\tp__P\tg__Gb\tgtdbtk_nearest_reference\n'
  printf 'OUT1\toutgroup\td__Bacteria;p__T\tp__T\tp__T\toutgroup\nOUT2\toutgroup\td__Bacteria;p__T\tp__T\tp__T\toutgroup\n'; } > $B/tip_sources.tsv
echo '((OUT1:0.1,OUT2:0.2)1.00:0.05,(((SRR1__bin.1:0.01,REF_A:0.02)0.90:0.03,(SRR1__bin.2:0.04,REF_B:0.05)0.80:0.06)0.70:0.07,((SRR2__bin.3:0.01,SRR1__bin.3:0.02)0.95:0.03,SRR3__bin.4:0.08)0.60:0.09)0.99:0.05);' > $B/bin_phylogeny.rooted.nwk
# skani edges reproduce the clusters (c1 is a chain SRR1-SRR2-SRR3, so it does not split without SRR1's bin)
{ printf 'Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\n'
  printf '/x/runs/SRR2/refined_bins/bin.1.fa\t/x/runs/SRR1/refined_bins/bin.1.fa\t99\t80\t80\n'
  printf '/x/runs/SRR2/refined_bins/bin.1.fa\t/x/runs/SRR3/refined_bins/bin.1.fa\t98\t80\t80\n'
  printf '/x/runs/SRR2/refined_bins/bin.3.fa\t/x/runs/SRR1/refined_bins/bin.3.fa\t97\t70\t70\n'
  printf '/x/runs/SRR3/refined_bins/bin.4.fa\t/x/runs/SRR2/refined_bins/bin.1.fa\t80\t30\t30\n'; } > $B/work/skani.tsv
{ printf 'sample\trun_accession\tsample_id\tbin_id\tbin\ttaxon\n'
  printf 'A1\tSRR1\tA1\tSRR1__bin.1\tbin.1\tGa x\nA1\tSRR1\tA1\tSRR1__bin.2\tbin.2\tGb y\nA1\tSRR1\tA1\tSRR1__bin.3\tbin.3\tGc\nA2\tSRR2\tA2\tSRR2__bin.9\tbin.9\tGe\n'; } > $X/excluded_bins.tsv

SET='{"reference_rank":"genus","keep_cluster_tip":true,"drop_orphan_references":true,"skani":"'$B'/work/skani.tsv","cluster_ani":95,"cluster_min_af":50}'
$PY -I scripts/csc/post/bin_tree_prune.py $X $W/samples.tsv $B "$SET" $W/out $B/bin_phylogeny.rooted.nwk > $W/run.log
# the same with SRR1's left-out bin.1 as the only link between SRR2 and SRR3: c1 would split
sed 's|runs/SRR2/refined_bins/bin.1.fa\t/x/runs/SRR3|runs/SRR1/refined_bins/bin.1.fa\t/x/runs/SRR3|' $B/work/skani.tsv > $W/skani_bridge.tsv
$PY -I scripts/csc/post/bin_tree_prune.py $X $W/samples.tsv $B "${SET/$B\/work\/skani.tsv/$W/skani_bridge.tsv}" $W/outb $B/bin_phylogeny.rooted.nwk > /dev/null
mkdir -p $W/x0; head -1 $X/excluded_bins.tsv > $W/x0/excluded_bins.tsv
$PY -I scripts/csc/post/bin_tree_prune.py $W/x0 $W/samples.tsv $B "$SET" $W/out0 $B/bin_phylogeny.rooted.nwk > /dev/null
printf 'bin_id\ttip_kind\tgtdb_species\tgtdb_genus\n' > $W/ann.tsv
printf 'SRR2__bin.1\tbin\tGa x\tg__Ga\nSRR3__bin.4\tbin\tGd w\tg__Gd\n' >> $W/ann.tsv; sed -i '1s/bin_id/tip/' $W/ann.tsv
$PY -I scripts/csc/post/bin_tree_prune.py callouts $W/ann.tsv \
  '{"circular":{"callouts":[{"label":"Ga","species":"Ga x"},{"label":"Gb","species":"Gb y"},{"label":"Gd","genus":"g__Gd"}],"rim_range_labels":[[1,2]],"callout_offset":[2]}}' \
  $W/co.json $W/co_dropped.tsv > /dev/null

$PY - "$W" "$B" <<'PY'
import csv, filecmp, json, sys
from Bio import Phylo
W, B = sys.argv[1:3]; O = f"{W}/out"
ok = True
def check(label, got, want):
    global ok
    if str(got) != str(want):
        print(f"FAIL {label}: got {got!r}, want {want!r}"); ok = False
    else:
        print(f"ok   {label}: {got}")
rd = lambda p: list(csv.DictReader(open(p, newline=""), delimiter="\t"))
tree = Phylo.read(f"{O}/bin_phylogeny.rooted.nwk", "newick")
check("tree tips", sorted(t.name for t in tree.get_terminals()), ["OUT1", "OUT2", "REF_A", "SRR2__bin.1", "SRR2__bin.3", "SRR3__bin.4"])
check("renamed tip keeps the left-out tip's branch", round(tree.find_any(name="SRR2__bin.1").branch_length, 6), 0.01)
check("merged branch: SRR2 bin.3 after its sister left", round(tree.find_any(name="SRR2__bin.3").branch_length, 6), 0.04)
check("patristic SRR3 bin.4 - OUT1 unchanged", round(tree.distance("SRR3__bin.4", "OUT1"), 6), round(0.08 + 0.09 + 0.05 + 0.05 + 0.1, 6))
tips = {r["bin_id"]: r for r in rd(f"{O}/bin_tips.tsv")}
check("bin tips", sorted(tips), ["SRR2__bin.1", "SRR2__bin.3", "SRR3__bin.4"])
check("renamed tip row: new representative, cluster size 2", (tips["SRR2__bin.1"]["cluster"], tips["SRR2__bin.1"]["cluster_size"], tips["SRR2__bin.1"]["tip_reason"]), ("c1", "2", "cluster_representative"))
check("c3 tip size after", tips["SRR2__bin.3"]["cluster_size"], "1")
cl = rd(f"{O}/clusters.tsv")
check("clusters", sorted({r["cluster"] for r in cl}), ["c1", "c3", "c4"])
check("c1 representative", [r["bin_id"] for r in cl if r["cluster"] == "c1" and r["is_representative"] == "yes"], ["SRR2__bin.1"])
check("selected bins", len(rd(f"{O}/selected_bins.tsv")), 4)
src = [r["tip"] for r in rd(f"{O}/tip_sources.tsv")]
check("tip sources", src, ["SRR2__bin.1", "SRR2__bin.3", "SRR3__bin.4", "REF_A", "OUT1", "OUT2"])
ch = {(r["tip"], r["action"]) for r in rd(f"{O}/tip_changes.tsv")}
check("changes", sorted(ch), sorted({("SRR1__bin.1", "renamed"), ("SRR1__bin.2", "removed"), ("SRR1__bin.3", "removed"),
                                     ("REF_B", "removed"), ("SRR2__bin.9", "not_in_tree")}))
cnt = {(r["item"], r["source"]): (r["before"], r["after"]) for r in rd(f"{O}/tip_counts.tsv")}
check("all tips before/after", cnt[("all tips", "tip_sources.tsv")], ("9", "6"))
check("tree tips before/after", cnt[("tree tips", "bin_phylogeny.rooted.nwk")], ("9", "6"))
check("no cluster splits (c1 is a chain through SRR2)", cnt[("clusters that would split without their left-out bins (skani, 95 % ANI)", "work/skani.tsv")][1], "0")
cb = {r["item"]: r["after"] for r in rd(f"{W}/outb/tip_counts.tsv")}
check("left-out bridge bin: c1 would split", cb["clusters that would split without their left-out bins (skani, 95 % ANI)"], "1")
check("split cluster listed", [(r["cluster"], r["action"]) for r in rd(f"{W}/outb/tip_changes.tsv") if r["action"] == "would_split"], [("c1", "would_split")])
check("nothing left out: tables and tree unchanged", [filecmp.cmp(f"{B}/{f}", f"{W}/out0/{f}", shallow=False) for f in
      ("selected_bins.tsv", "clusters.tsv", "bin_tips.tsv", "tip_sources.tsv")], [True] * 4)
t0 = Phylo.read(f"{W}/out0/bin_phylogeny.rooted.nwk", "newick")
check("nothing left out: same tips", len(t0.get_terminals()), 9)
co = json.load(open(f"{W}/co.json"))["circular"]
check("call-outs kept", [c["label"] for c in co["callouts"]], ["Ga", "Gd"])
check("hand layout emptied", (co["rim_range_labels"], co["callout_offset"]), ([], []))
check("call-out dropped", [r["label"] for r in rd(f"{W}/co_dropped.tsv")], ["Gb"])
print("ALL OK" if ok else "SOME CHECKS FAILED")
sys.exit(0 if ok else 1)
PY
