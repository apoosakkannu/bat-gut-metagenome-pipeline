"""S1 plus extract_dna_ng_per_ul (last column), for the 508 and the unfiltered S1, and
their dictionaries plus one row. Every existing cell and dictionary line is kept unchanged.
usage: s1_extract_dna.py dna.tsv S1_508 S1_508_cols S1_all S1_all_cols out_508 out_508_cols out_all out_all_cols"""
import csv, sys
dna_p, a, ac, b, bc, oa, oac, ob, obc = sys.argv[1:10]
DNA = {r["sample_id"]: r["extract_dna_ng_per_ul"] for r in csv.DictReader(open(dna_p, encoding="utf-8"), delimiter="\t")}
ROW = ("extract_dna_ng_per_ul\tDNA concentration of the extract (ng/µl, Qubit dsDNA HS), from the laboratory sample sheet "
       "bird_samples_08092022.xlsx (column `DNA quantity (ng/µl)`); blank for the 18 bats (pending), the wood pigeon "
       "7A_Oittila (no row in the sheet) and the two extraction blanks. Sheet and row per sample in "
       "resources/extract_dna_concentration.tsv.\tresources/extract_dna_concentration.tsv\n")
def table(src, dst):
    lines = open(src, encoding="utf-8").read().split("\n")
    assert lines[-1] == ""
    hdr = lines[0].split("\t"); sid = hdr.index("sample_id"); out = [lines[0] + "\textract_dna_ng_per_ul"]
    for l in lines[1:-1]:
        out.append(l + "\t" + DNA[l.split("\t")[sid]])
    open(dst, "w", encoding="utf-8").write("\n".join(out) + "\n")
def cols(src, dst):
    t = open(src, encoding="utf-8").read(); assert t.endswith("\n") and "extract_dna_ng_per_ul" not in t
    open(dst, "w", encoding="utf-8").write(t + ROW)
table(a, oa); cols(ac, oac); table(b, ob); cols(bc, obc)
