"""Table 2 at the final rules: the domain composition of the assemblies by host group, B_clean_density.

Input: docs/taxonomy_b_clean_density/table2_numbers.tsv (one row per length tier and host group, every value for
version B and for B_clean_density). Output: the printed Table 2 layout (header and number format of
results/manuscript/table2_domain_composition.tsv, rule table2) filled with the B_clean_density columns of the chosen
length tier. Check before writing: the version B columns of that tier reproduce the existing Table 2 cell by cell,
so the two tables differ only by the blank cleaning.

usage: manuscript_table2_final.py <table2_numbers.tsv> <table2_domain_composition.tsv> <length tier> <out.tsv>
"""
import csv
import sys

# Printed columns of Table 2 and the table2_numbers.tsv column each one is built from (version suffix added).
COLUMNS = [
    ("bacteria (% of bases)", "bacteria_pct", "pct"),
    ("unclassified (% of bases)", "unclassified_pct", "pct"),
    ("eukaryota (% of bases)", "eukaryota_pct", "pct"),
    ("archaea (% of bases)", "archaea_pct", "pct"),
    ("viruses (% of bases)", "viruses_pct", "pct"),
    ("contigs (n)", "contigs", "int"),
    ("assembled bases (Mb)", "assembled_mb", "mb"),
    ("unclassified, contigs of at least 5 kb (% of their bases)", "unclassified_ge5kb_pct", "pct"),
    ("bacterial, contigs of at least 5 kb (% of their bases)", "bacteria_ge5kb_pct", "pct"),
]


def fmt(value, kind):
    if kind == "int":
        return f"{int(float(value)):,}"
    if kind == "mb":
        return f"{float(value):,.1f}"
    return f"{float(value):.1f}"


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    numbers_path, table2_path, tier, out_path = sys.argv[1:]
    numbers = [r for r in rd(numbers_path) if r["length_tier"] == tier]
    if not numbers:
        sys.exit(f"{numbers_path}: no rows for length tier {tier}")
    by_group = {r["group"]: r for r in numbers}
    printed = rd(table2_path)
    header = list(printed[0].keys())
    expected = ["Group"] + [c for c, _, _ in COLUMNS]
    if header != expected:
        sys.exit(f"{table2_path}: columns {header} are not the Table 2 layout {expected}")

    mismatches, rows = [], []
    for row in printed:
        group = row["Group"]
        if group not in by_group:
            sys.exit(f"{numbers_path}: no {tier} row for group {group}")
        src = by_group[group]
        out = {"Group": group}
        for col, key, kind in COLUMNS:
            unfiltered = fmt(src[f"{key}_B"], kind)
            if unfiltered != row[col]:
                mismatches.append(f"{group} / {col}: Table 2 {row[col]}, version B {unfiltered}")
            out[col] = fmt(src[f"{key}_B_clean_density"], kind)
        rows.append(out)
    if mismatches:
        sys.exit("version B does not reproduce Table 2:\n  " + "\n  ".join(mismatches))

    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, expected, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out_path}: {len(rows)} groups, version B_clean_density, tier {tier}")


if __name__ == "__main__":
    main()
