"""Select the CDS annotated as protein secretion system components.

Input is the CDS table of one reference; output is the same columns plus a
`system` column. The rule is the product wording: it must match one of
POSITIVE and none of NEGATIVE. POSITIVE is written against RefSeq/PGAP wording
for the machineries themselves (T1SS-T6SS, Sec, Tat, autotransporter
assembly), not their substrates, so a toxin-antitoxin system or a product such
as "type I DNA topoisomerase" cannot pull a gene in on "type I"/"type III"
alone.

Effectors are excluded with one deliberate exception: Hcp (= TssD), which
RefSeq labels "Hcp family type VI secretion system effector" although it is
the T6SS tube protein.
"""

import re

POSITIVE = re.compile(
    r"(type\s+(I|II|III|IV|V|VI)B?\s+secret)"
    r"|(secretion system)"
    r"|(secretory system)"
    r"|(secretion protein)"
    r"|(protein translocase)"
    r"|(translocase subunit)"
    r"|(twin-arginine transloc)"
    r"|(autotransporter assembly)"
    r"|(Hcp family)"
    r"|(Vgr family)"
    r"|(HlyD family)"
    r"|(VirB\d)"
    r"|(IcmH/DotU)"
    r"|(TolC family outer membrane)"
    r"|(outer membrane channel protein TolC)",
    re.I,
)
NEGATIVE = re.compile(r"toxin-antitoxin", re.I)
EFFECTOR = re.compile(r"secretion system effector|secreted effector", re.I)
KEEP_EFFECTOR = re.compile(r"Hcp family", re.I)

# System assignment, first match wins; checked against the gene symbol, then
# against the product.
SYSTEMS = [
    ("T6SS", re.compile(r"type VI secretion|Hcp family|Vgr family|^tss|^tag[A-Z]$|^vas[A-Z]$", re.I)),
    ("T3SS_flagellar", re.compile(r"flagellar type III", re.I)),
    ("T3SS_Hrp", re.compile(r"type III secretion|^sct[A-Z]|^hrp|^hrc", re.I)),
    ("T2SS", re.compile(r"type II secretion|^gsp[A-Z]", re.I)),
    ("T4SS", re.compile(r"type IV secret|type IVB secret|VirB\d|IcmH/DotU|conjugative DNA transfer", re.I)),
    ("T5SS", re.compile(r"autotransporter assembly|^tam[AB]$", re.I)),
    ("T1SS", re.compile(r"HlyD family|type I secretion|TolC", re.I)),
    ("Sec", re.compile(r"preprotein translocase|protein translocase subunit Sec|^sec[AEGY]$|^yajC$", re.I)),
    ("Tat", re.compile(r"twin-arginine|Sec-independent protein translocase|^tat[ABCE]$", re.I)),
]


def classify(gene, product):
    for name, pattern in SYSTEMS:
        if (gene and pattern.search(gene)) or pattern.search(product):
            return name
    return "other_secretion"


rows = []
with open(snakemake.input.cds) as handle:
    for line in handle:
        f = line.rstrip("\n").split("\t")
        if len(f) < 8:
            continue
        gene, protein, product = f[5], f[6], f[7]
        if not protein:
            continue
        if NEGATIVE.search(product) or not POSITIVE.search(product):
            continue
        if EFFECTOR.search(product) and not KEEP_EFFECTOR.search(product):
            continue
        rows.append(f[:8] + [classify(gene, product)])

rows.sort(key=lambda r: (r[0], int(r[1])))
with open(snakemake.output.table, "w") as out:
    for row in rows:
        out.write("\t".join(row) + "\n")

with open(snakemake.log[0], "w") as out:
    out.write(f"secretion CDS {len(rows)}\n")
