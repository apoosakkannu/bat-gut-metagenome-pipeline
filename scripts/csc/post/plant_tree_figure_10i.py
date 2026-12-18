"""Patch 10i: the plant marker gene tree figures (scripts/csc/post/rules/p10i_plant_trees.smk).

usage: treeplot_python -I plant_tree_figure_10i.py SETTINGS TREE_DIR OUT_DIR

SETTINGS is the JSON of the rule: markers (markers.tsv), bat_hits (bat_hits.tsv), reference_copies
(reference_copies.tsv), outgroup_genera, highlight (a genus drawn in its own colour, the nearest reference of most
bat sequences), pdf (the one file with every marker) and dpi.

figures.tsv records how each tree was rooted; plant_trees_10i.py `tables` reads that column, so the rooting the
supplementary table reports is always the rooting the drawing used.

One drawing per marker in the style of the amsA pilot: a rectangular cladogram with branch lengths, the bat
sequences in colour, bootstrap support at the internal nodes, a scale bar, rooted on the outgroup genera when they
form a clade and at the midpoint when they do not. Each marker is written as its own PNG and all of them, in the
order of markers.tsv, into one PDF. Matplotlib only; nothing is downloaded and no table is rewritten.
"""
import csv
import json
import os
import re
import sys

sys.setrecursionlimit(20000)

import matplotlib                                                        # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                          # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages                     # noqa: E402

BAT_COLOUR = "#c0392b"
HIGHLIGHT_COLOUR = "#1f6f8b"
REF_COLOUR = "#222222"
BRANCH_COLOUR = "#444444"
SUPPORT_COLOUR = "#777777"


def die(msg):
    sys.exit(f"plant_tree_figure_10i: {msg}")


def rd(path):
    with open(path, newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


class Tree:
    """A Newick tree as an undirected graph, so it can be rerooted on any edge."""

    def __init__(self, newick):
        self.adj = {}
        self.leaf = {}
        self.support = {}
        self._n = 0
        self._s = newick.strip().rstrip(";")
        self._i = 0
        root, _ = self._parse()
        self.root = root

    def _new(self):
        self._n += 1
        self.adj[self._n] = []
        return self._n

    def _link(self, a, b, length):
        self.adj[a].append((b, length))
        self.adj[b].append((a, length))

    def _parse(self):
        s = self._s
        node = self._new()
        if s[self._i] == "(":
            self._i += 1
            while True:
                child, _ = self._parse()
                m = re.match(r"([^:,()]*):?(-?[0-9.eE+-]*)", s[self._i:])
                label, length = m.group(1), m.group(2)
                self._i += m.end()
                self._link(node, child, float(length) if length else 0.0)
                if label and child not in self.leaf:
                    self.support[child] = label
                if self._i < len(s) and s[self._i] == ",":
                    self._i += 1
                    continue
                self._i += 1                                              # the closing bracket
                break
            return node, self._i
        m = re.match(r"[^:,()]+", s[self._i:])
        if not m:
            die(f"cannot read the tree at character {self._i}")
        self.leaf[node] = m.group(0)
        self._i += m.end()
        return node, self._i

    def leaves_beyond(self, a, b):
        """The leaves on b's side of the edge a-b."""
        stack, seen, out = [b], {a, b}, set()
        while stack:
            x = stack.pop()
            if x in self.leaf:
                out.add(x)
            for y, _ in self.adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        return out

    def edges(self):
        done = set()
        for a in self.adj:
            for b, length in self.adj[a]:
                if (b, a) in done:
                    continue
                done.add((a, b))
                yield a, b, length

    def reroot(self, a, b, length, at=0.5):
        r = self._new()
        self.adj[a] = [(y, x) for y, x in self.adj[a] if y != b]
        self.adj[b] = [(y, x) for y, x in self.adj[b] if y != a]
        self._link(r, a, length * at)
        self._link(r, b, length * (1 - at))
        self.root = r
        return r

    def root_on(self, outgroup):
        """On the edge that separates exactly the outgroup leaves; midpoint when there is no such edge."""
        if outgroup:
            for a, b, length in self.edges():
                if self.leaves_beyond(a, b) == outgroup:
                    self.reroot(a, b, length)
                    return "outgroup"
        return self.midpoint()

    def midpoint(self):
        best = (-1.0, None)
        leaves = list(self.leaf)
        for x in leaves:
            d = self._distances(x)
            for y in leaves:
                if y in d and d[y][0] > best[0]:
                    best = (d[y][0], d[y][1])
        total, path = best
        if not path:
            self.reroot(*next(self.edges()))
            return "midpoint"
        walked = 0.0
        for a, b, length in path:
            if walked + length >= total / 2:
                self.reroot(a, b, length, at=(total / 2 - walked) / length if length else 0.5)
                return "midpoint"
            walked += length
        self.reroot(*next(self.edges()))
        return "midpoint"

    def _distances(self, start):
        out = {start: (0.0, [])}
        stack = [start]
        while stack:
            x = stack.pop()
            d, path = out[x]
            for y, length in self.adj[x]:
                if y not in out:
                    out[y] = (d + length, path + [(x, y, length)])
                    stack.append(y)
        return out


def layout(tree, order_key):
    x, y, order = {}, {}, []

    def walk(node, parent, depth):
        x[node] = depth
        kids = [(c, l) for c, l in tree.adj[node] if c != parent]
        if not kids:
            order.append(node)
            y[node] = len(order) - 1
            return
        for c, l in sorted(kids, key=lambda t: order_key(tree, t[0], node)):
            walk(c, node, depth + l)
        y[node] = (min(y[c] for c, _ in kids) + max(y[c] for c, _ in kids)) / 2

    walk(tree.root, None, 0.0)
    return x, y, order


def draw(ax, tree, x, y, labels, colours, show_support):
    def walk(node, parent):
        kids = [c for c, _l in tree.adj[node] if c != parent]
        for c in kids:
            ax.plot([x[node], x[c]], [y[c], y[c]], color=BRANCH_COLOUR, lw=1.0)
            walk(c, node)
        if kids:
            ax.plot([x[node]] * 2, [min(y[c] for c in kids), max(y[c] for c in kids)], color=BRANCH_COLOUR, lw=1.0)
        if show_support and parent is not None and kids and tree.support.get(node):
            ax.text(x[node], y[node] + 0.25, tree.support[node], fontsize=5.5, ha="right", color=SUPPORT_COLOUR)

    walk(tree.root, None)
    span = max(x.values()) or 1.0
    for node, name in tree.leaf.items():
        ax.text(x[node] + span * 0.012, y[node], labels.get(name, name), fontsize=6.5, va="center",
                color=colours.get(name, REF_COLOUR),
                fontweight="bold" if colours.get(name, REF_COLOUR) != REF_COLOUR else "normal")
    return span


def nice_scale(span):
    for step in (0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5):
        if span / 4 <= step:
            return step
    return 1.0


def one_figure(key, row, newick, bat, refs, settings):
    tree = Tree(newick)
    ref_by_label = {r["label"]: r for r in refs}
    bat_by_label = {r["label"]: r for r in bat}
    genera = [g.lower() for g in settings["outgroup_genera"]]
    outgroup = {n for n, name in tree.leaf.items()
                if name in ref_by_label and any(g in ref_by_label[name]["organism"].lower() for g in genera)}
    rooting = tree.root_on(outgroup)

    labels, colours = {}, {}
    for name in tree.leaf.values():
        if name in bat_by_label:
            r = bat_by_label[name]
            gtdb = r["gtdb_name"] if r["gtdb_name"] not in ("", "NA") else "no GTDB name"
            labels[name] = f'{r["sample"]} {r["bin"]} — {gtdb}'
            colours[name] = BAT_COLOUR
        elif name in ref_by_label:
            r = ref_by_label[name]
            labels[name] = f'{r["organism"]} ({r["accession"]})'
            if settings.get("highlight") and settings["highlight"].lower() in r["organism"].lower():
                colours[name] = HIGHLIGHT_COLOUR

    def order_key(t, node, parent):
        names = {t.leaf[n] for n in t.leaves_beyond(parent, node)} if node not in t.leaf else {t.leaf[node]}
        return (0 if names & set(bat_by_label) else 1, sorted(names)[0])

    x, y, order = layout(tree, order_key)
    height = max(3.0, 0.21 * len(order) + 1.4)
    fig, ax = plt.subplots(figsize=(10.0, height))
    span = draw(ax, tree, x, y, labels, colours, settings.get("show_support", True))
    ax.set_xlim(-span * 0.02, span * 1.75)
    ax.set_ylim(-1.6, len(order))
    ax.axis("off")
    step = nice_scale(span)
    ax.plot([0, step], [-1.0, -1.0], color="k", lw=1.5)
    ax.text(step / 2, -0.7, f"{step:g} substitutions per site", fontsize=6.5, ha="center")
    root_text = ("rooted on " + " and ".join(settings["outgroup_genera"])) if rooting == "outgroup" \
        else "midpoint rooted"
    ax.set_title(f'{row["marker"]} ({row["panel"].replace("_", " ")}) protein tree: '
                 f'{row["bat_sequences"]} bat sequences (in colour) and {row["reference_sequences"]} reference '
                 f'copies, {root_text}, bootstrap support at the nodes', fontsize=8.5)
    fig.tight_layout()
    return fig, rooting


def main():
    settings = json.loads(sys.argv[1])
    tree_dir, out_dir = sys.argv[2], sys.argv[3]
    os.makedirs(out_dir, exist_ok=True)
    build = [r for r in rd(settings["markers"]) if r["tree_built"] == "yes"]
    bat = rd(settings["bat_hits"])
    refs = rd(settings["reference_copies"])
    bat_by_key, ref_by_key = {}, {}
    for r in bat:
        bat_by_key.setdefault(r["tree_key"], []).append(r)
    for r in refs:
        ref_by_key.setdefault(r["tree_key"], []).append(r)

    rows = []
    with PdfPages(settings["pdf"]) as pdf:
        for row in build:
            key = row["tree_key"]
            path = f"{tree_dir}/{key}.contree"
            if not os.path.exists(path):
                die(f"{key}: no {path}")
            fig, rooting = one_figure(key, row, open(path).read(), bat_by_key.get(key, []),
                                      ref_by_key.get(key, []), settings)
            fig.savefig(f"{out_dir}/{key}.png", dpi=int(settings.get("dpi", 170)))
            pdf.savefig(fig)
            plt.close(fig)
            rows.append({"tree_key": key, "panel": row["panel"], "marker": row["marker"], "rooting": rooting,
                         "png": f"{key}.png"})
    with open(f"{out_dir}/figures.tsv", "w", newline="") as h:
        w = csv.DictWriter(h, ["tree_key", "panel", "marker", "rooting", "png"], delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"figures: {len(rows)} markers -> {settings['pdf']}", file=sys.stderr)


if __name__ == "__main__":
    main()
