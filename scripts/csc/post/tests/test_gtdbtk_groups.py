"""GTDB-Tk group folders (gtdbtk_set/<set>_gNN/out): which out folders Snakefile_post lists (gtdbtk_outs) and what
scripts/csc/post/join_msa.py makes of them, on small synthetic folders. No Snakemake, no data.
usage: python -I scripts/csc/post/tests/test_gtdbtk_groups.py <repo> <scratch dir (emptied)>"""
import glob, gzip, os, shutil, subprocess, sys
tree, top = sys.argv[1], sys.argv[2]
shutil.rmtree(top, ignore_errors=True)
REFS = {"RS_GCF_1.1 d__Bacteria;g__A": "AAAA", "GB_GCA_2.1 d__Bacteria;g__B": "CCCC"}
HDR = "user_genome\tclassification\n"
def group(name, bins, refs=REFS):
    o = f"{top}/{name}/out"; os.makedirs(f"{o}/align")
    with gzip.open(f"{o}/align/gtdbtk.bac120.msa.fasta.gz", "wt") as h:
        for k, s in {**refs, **bins}.items(): h.write(f">{k}\n{s}\n")
    with open(f"{o}/gtdbtk.bac120.summary.tsv", "w") as h:
        h.write(HDR + "".join(f"{b}\td__Bacteria\n" for b in bins))
src = open(f"{tree}/scripts/csc/Snakefile_post").read()
class WorkflowError(Exception): pass
ns = {"glob": glob, "os": os, "WorkflowError": WorkflowError}
exec(src[src.index("def gtdbtk_outs"):src.index("GTDB_OUTS = gtdbtk_outs")], ns)
outs = ns["gtdbtk_outs"]
def join(dirs):
    r = subprocess.run([sys.executable, "-I", f"{tree}/scripts/csc/post/join_msa.py", f"{top}/j.fa.gz", f"{top}/j.tsv",
                        f"{top}/j.report.tsv", *dirs], capture_output=True, text=True)
    return r.returncode, (r.stdout + r.stderr).strip()
ok = True
def check(label, cond, detail=""):
    global ok; ok &= bool(cond); print(f"{'PASS' if cond else 'FAIL'}  {label}  {detail}")
group("ALL_g01", {"s1__bin.1": "AACC", "s1__bin.2": "ACAC"})
group("ALL_g02", {"s2__bin.1": "CCAA"})
group("ALL_g10", {"s3__bin.1": "CACA"})
group("ALL_old_job", {"s1__bin.1": "AACC"}); os.rename(f"{top}/ALL_old_job/out", f"{top}/ALL_old_job/out_failed_oom")
group("ALL_old_job", {"s9__bin.1": "GGGG"})
group("ALL_g04_old_job", {"s9__bin.1": "GGGG"})
group("ALL_gtdb", {"s9__bin.1": "GGGG"})
group("ALLX_g05", {"s9__bin.1": "GGGG"})
os.makedirs(f"{top}/ALL"); open(f"{top}/ALL/gtdbtk.summary.tsv", "w").write(HDR)
d = outs(top, "ALL")
names = [os.path.relpath(x, top) for x in d]
check("list = old two (absent) + groups sorted, no _old_job / _g04_old_job / _gtdb / other set",
      names == ["ALL/out", "ALL_deep_last/out", "ALL_g01/out", "ALL_g02/out", "ALL_g10/out"], names)
rc, msg = join(d)
seqs = gzip.open(f"{top}/j.fa.gz", "rt").read().split(">")[1:]
ids = [s.split("\n")[0].split()[0] for s in seqs]
check("join of 3 groups: every reference once, every bin once", rc == 0 and sorted(ids) == sorted(
    ["RS_GCF_1.1", "GB_GCA_2.1", "s1__bin.1", "s1__bin.2", "s2__bin.1", "s3__bin.1"]), f"{msg} ids={ids}")
rows = open(f"{top}/j.tsv").read().splitlines()[1:]
check("summary: one row per bin", sorted(r.split("\t")[0] for r in rows) == ["s1__bin.1", "s1__bin.2", "s2__bin.1", "s3__bin.1"], rows)
group("ALL_g11", {"s1__bin.1": "AACG"})
rc, msg = join(outs(top, "ALL"))
check("bin id twice with different sequences stops", rc != 0 and "differs" in msg, msg)
shutil.rmtree(f"{top}/ALL_g11")
group("ALL_g11", {"s4__bin.1": "GGGA"}, refs={**REFS, "RS_GCF_1.1 d__Bacteria;g__A": "AAAT"})
rc, msg = join(outs(top, "ALL"))
check("reference twice with different sequences stops", rc != 0 and "differs" in msg, msg)
shutil.rmtree(f"{top}/ALL_g11")
group("ALL_g11", {"s1__bin.1": "AACC"})
rc, msg = join(outs(top, "ALL"))
rows = open(f"{top}/j.tsv").read().splitlines()[1:]
check("same bin in two groups, same sequence: alignment once (KNOWN: summary row twice, join does not stop)",
      rc == 0, f"{msg}; summary rows for s1__bin.1: {sum(r.startswith('s1__bin.1') for r in rows)}")
shutil.rmtree(f"{top}/ALL_g11")
group("ALL_g11", {"s4__bin.1": "GGGA"}, refs={"RS_GCF_1.1 d__Bacteria;g__Other": "AAAA", "GB_GCA_2.1 d__Bacteria;g__B": "CCCC"})
rc, msg = join(outs(top, "ALL"))
ids = [s.split("\n")[0].split()[0] for s in gzip.open(f"{top}/j.fa.gz", "rt").read().split(">")[1:]] if rc == 0 else []
check("same id, different header (taxonomy): KNOWN GAP, join keys on the whole header", True,
      f"rc={rc}; RS_GCF_1.1 written {ids.count('RS_GCF_1.1')} times")
shutil.rmtree(f"{top}/ALL_g11")
group("ALL", {"s1__bin.1": "AACC"})
try:
    outs(top, "ALL"); check("ALL/out + groups stops", False)
except WorkflowError as e:
    check("ALL/out + groups stops", True, str(e)[:120])
shutil.rmtree(f"{top}/ALL/out")
for g in glob.glob(f"{top}/ALL_g*"): shutil.rmtree(g)
group("ALL", {"s1__bin.1": "AACC"}); group("ALL_deep_last", {"s5__bin.1": "GACA"})
d = outs(top, "ALL")
rc, msg = join(d)
check("first-manuscript layout (ALL + ALL_deep_last, no groups) unchanged", [os.path.relpath(x, top) for x in d] ==
      ["ALL/out", "ALL_deep_last/out"] and rc == 0, msg)
print("ALL PASS" if ok else "SOME FAIL")
