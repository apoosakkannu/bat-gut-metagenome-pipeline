"""The release set: results/manuscript/ with stable names, and the checksum manifest of the repository archive.

Every deliverable with a label in the numbering file is copied to `<label>[_<part>][_unfiltered].<ext>` (spaces in
the label become `_`; no commit hash in any name). The unfiltered twin is written only when it differs from the
cleaned file byte for byte; otherwise the manifest says `unfiltered identical`. Folders (S9, the S13 trees) are copied
whole under the label. Deliverables without a label are not released and are listed as `unnumbered`.

Outputs
  release_manifest.tsv   one row per released file: name, sha256, bytes, deliverable, kind, label, part, state,
                         source path, source sha256 (equal to sha256: the copy is checked), numbering
  release_environments.tsv  every conda environment file of envs/: whether each dependency is pinned with `==`
                         (upper bounds `<` only for transitive packages are listed), sha256 of the yaml and of its
                         linux-64 pin file
  SHA256SUMS             `sha256sum -c` format over every file of the release folder (the manifest included)

usage: manuscript_release.py <spec json> <release dir>   (the three tables above are written inside it)
"""
import csv
import glob
import hashlib
import json
import os
import re
import shutil
import sys


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def files_of(path):
    if os.path.isdir(path):
        return sorted(p for p in glob.glob(f"{path}/**/*", recursive=True) if os.path.isfile(p))
    return [path]


def same(a, b):
    fa, fb = files_of(a), files_of(b)
    if len(fa) != len(fb):
        return False
    return all(sha256(x) == sha256(y) for x, y in zip(fa, fb))


def ext_of(path):
    base = os.path.basename(path.rstrip("/"))
    for e in (".tsv.gz", ".columns.tsv"):
        if base.endswith(e):
            return ".tsv.gz" if e == ".tsv.gz" else ".tsv"
    return os.path.splitext(base)[1]


def env_rows(envs_dir):
    rows = []
    for y in sorted(glob.glob(f"{envs_dir}/*.yaml")):
        deps, unpinned, bounded = [], [], []
        in_deps = False
        for line in open(y):
            s = line.strip()
            if s.startswith("dependencies:"):
                in_deps = True
                continue
            if in_deps and s.startswith("- ") and not s.startswith("- pip:"):
                d = s[2:].split("#")[0].strip()
                deps.append(d)
                if "==" in d:
                    continue
                (bounded if re.search(r"[<>]", d) else unpinned).append(d)
            elif in_deps and s and not s.startswith("#") and not line.startswith((" ", "\t")):
                in_deps = False
        pin = y[:-5] + ".linux-64.pin.txt"
        rows.append({"environment": os.path.relpath(y, os.path.dirname(envs_dir)),
                     "dependencies": len(deps), "pinned_exact": len(deps) - len(unpinned) - len(bounded),
                     "upper_bound_only": ";".join(bounded), "unpinned": ";".join(unpinned),
                     "status": "pinned" if not unpinned else "NOT PINNED",
                     "yaml_sha256": sha256(y),
                     "pin_file": os.path.relpath(pin, os.path.dirname(envs_dir)) if os.path.exists(pin) else "",
                     "pin_sha256": sha256(pin) if os.path.exists(pin) else ""})
    return rows


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    spec = json.load(open(sys.argv[1]))
    out_dir = sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)
    manifest, envs_out, sums = (os.path.join(out_dir, n) for n in
                                ("release_manifest.tsv", "release_environments.tsv", "SHA256SUMS"))
    labels, numbering, paths = spec["labels"], spec["numbering"], spec["paths"]
    used = {}
    for i, lab in labels.items():
        if lab and lab in used:
            sys.exit(f"label {lab} given to both {used[lab]} and {i}")
        used[lab] = i

    rows = []
    for d in spec["deliverables"]:
        label = labels.get(d["id"])
        for f in d["files"]:
            if not label:
                rows.append({"name": "", "sha256": "", "bytes": "", "deliverable": d["id"], "kind": d["kind"],
                             "label": "", "part": f.get("part", ""), "state": "unnumbered",
                             "source": f.get("cleaned", ""), "numbering": numbering})
                continue
            stem = label.replace(" ", "_") + (f"_{f['part']}" if f.get("part") else "")
            cleaned = paths[f["cleaned"]]
            twin = paths.get(f["unfiltered"]) if f.get("unfiltered") else None
            # `state` on a file entry labels its first file (a part that is itself an unfiltered version)
            states = [(f.get("state", "cleaned"), cleaned, stem)]
            if twin:
                if same(cleaned, twin):
                    rows.append({"name": "", "sha256": "", "bytes": "", "deliverable": d["id"], "kind": d["kind"],
                                 "label": label, "part": f.get("part", ""), "state": "unfiltered identical",
                                 "source": f["unfiltered"], "numbering": numbering})
                else:
                    states.append(("unfiltered", twin, stem + "_unfiltered"))
            for state, src, name_stem in states:
                if os.path.isdir(src):
                    dst_dir = os.path.join(out_dir, name_stem)
                    shutil.copytree(src, dst_dir)
                    for p in files_of(dst_dir):
                        rel = os.path.relpath(p, out_dir)
                        srcp = os.path.join(src, os.path.relpath(p, dst_dir))
                        digest = sha256(p)
                        if digest != sha256(srcp):
                            sys.exit(f"copy of {srcp} differs")
                        rows.append({"name": rel, "sha256": digest, "bytes": os.path.getsize(p), "deliverable": d["id"],
                                     "kind": d["kind"], "label": label, "part": f.get("part", ""), "state": state,
                                     "source": os.path.relpath(srcp, spec["repo"]), "numbering": numbering})
                    continue
                name = name_stem + ext_of(src)
                dst = os.path.join(out_dir, name)
                if os.path.exists(dst):
                    sys.exit(f"two deliverables write {dst}")
                shutil.copyfile(src, dst)
                digest = sha256(dst)
                if digest != sha256(src):
                    sys.exit(f"copy of {src} differs")
                rows.append({"name": name, "sha256": digest, "bytes": os.path.getsize(dst), "deliverable": d["id"],
                             "kind": d["kind"], "label": label, "part": f.get("part", ""), "state": state,
                             "source": os.path.relpath(src, spec["repo"]) if os.path.isabs(src) else src,
                             "numbering": numbering})

    cols = ["name", "sha256", "bytes", "deliverable", "kind", "label", "part", "state", "source", "numbering"]
    with open(manifest, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    erows = env_rows(spec["envs_dir"])
    with open(envs_out, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(erows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(erows)
    with open(sums, "w") as fh:
        for r in rows:
            if r["name"]:
                fh.write(f"{r['sha256']}  {r['name']}\n")
        for extra in (manifest, envs_out):
            fh.write(f"{sha256(extra)}  {os.path.relpath(extra, out_dir)}\n")
    released = sum(1 for r in rows if r["name"])
    print(f"released {released} files; {sum(1 for r in rows if r['state'] == 'unnumbered')} unnumbered; "
          f"{sum(1 for e in erows if e['status'] != 'pinned')} environment(s) not pinned")


if __name__ == "__main__":
    main()
