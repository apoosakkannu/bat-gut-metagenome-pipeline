"""Host structure of the Stage 3m bins on the bin phylogeny. EXPLORATORY.

Four outputs, all from tables that already exist:

1. Per-cluster host composition: every species-level cluster of the tree's bins, single-host or shared, and the
   lineages that are shared between hosts.
2. Host signal on the tree, mallard against bat: the minimum number of host changes on the tree (parsimony) and the
   ratio of mean between-host to mean within-host patristic distance, each against 999 permutations of the host
   labels, once over bins and once over whole samples (a sample's bins move together).
3. Weighted UniFrac between samples, from each bin's mean read depth (relative within the sample) on the tree.
4. One-way PERMANOVA on that distance (pseudo-F, R2, permutation p) by host, country and sample type over all
   samples, and within mallards by country (= hunted status), sex and age, with a dispersion test beside each.

Every cluster member that is not itself a tree tip is grafted onto its cluster representative with a zero-length
branch (members are >= 95 % ANI, the same species), so every one of the tree's bins carries its own host and depth.
Reference and outgroup tips are pruned after rooting.

Usage: bin_phylogeny_host_structure.py SELECTED CLUSTERS TREE ANALYSIS_BINS SAMPLES BIOSAMPLE SETTINGS OUTDIR
"""

import itertools
import json
import os
import sys

import numpy as np
import pandas as pd
from Bio import Phylo

STATUS = "exploratory"
sys.setrecursionlimit(100000)


class Node:
    __slots__ = ("name", "length", "children", "parent")

    def __init__(self, name=None, length=0.0):
        self.name = name
        self.length = length
        self.children = []
        self.parent = None


def from_bio(clade):
    node = Node(clade.name if clade.is_terminal() else None, clade.branch_length or 0.0)
    for child in clade.clades:
        c = from_bio(child)
        c.parent = node
        node.children.append(c)
    return node


def leaves(node):
    stack, out = [node], []
    while stack:
        n = stack.pop()
        if n.children:
            stack.extend(n.children)
        else:
            out.append(n)
    return out


def postorder(node):
    out, stack = [], [(node, False)]
    while stack:
        n, done = stack.pop()
        if done or not n.children:
            out.append(n)
        else:
            stack.append((n, True))
            stack.extend((c, False) for c in n.children)
    return out


def graft(root, members_by_rep, tips):
    """Hang every cluster member that is not a tip under its representative, at zero length."""
    by_name = {leaf.name: leaf for leaf in leaves(root)}
    grafted = 0
    for rep, members in members_by_rep.items():
        missing = [m for m in members if m != rep and m not in tips]
        if not missing:
            continue
        leaf = by_name[rep]
        holder = Node(None, leaf.length)
        holder.parent = leaf.parent
        leaf.parent.children[leaf.parent.children.index(leaf)] = holder
        for name in [rep] + missing:
            child = leaf if name == rep else Node(name, 0.0)
            child.length = 0.0
            child.parent = holder
            holder.children.append(child)
        grafted += len(missing)
    return grafted


def prune(root, keep):
    """Drop every leaf not in `keep`; fold unary nodes into their child, summing lengths."""
    def walk(node):
        if not node.children:
            return node if node.name in keep else None
        kids = [k for k in (walk(c) for c in node.children) if k is not None]
        if not kids:
            return None
        if len(kids) == 1 and node.parent is not None:
            kids[0].length += node.length
            return kids[0]
        node.children = kids
        for k in kids:
            k.parent = node
        return node
    new = walk(root)
    new.parent = None
    while len(new.children) == 1:          # a unary root carries nothing
        new = new.children[0]
        new.parent = None
    new.length = 0.0
    return new


def to_newick(node):
    if not node.children:
        return f"{node.name}:{node.length:.8f}"
    inner = ",".join(to_newick(c) for c in node.children)
    return f"({inner}):{node.length:.8f}"


def patristic(root, names):
    """All-pairs tip distance: depth_i + depth_j - 2 depth_lca."""
    index = {n: i for i, n in enumerate(names)}
    depth = {}
    stack = [(root, 0.0)]
    while stack:
        n, d = stack.pop()
        depth[id(n)] = d
        stack.extend((c, d + c.length) for c in n.children)
    tipd = np.array([depth[id(leaf)] for leaf in sorted(leaves(root), key=lambda x: index[x.name])])
    dist = np.zeros((len(names), len(names)))
    below = {}
    for n in postorder(root):
        if not n.children:
            below[id(n)] = [index[n.name]]
            continue
        groups = [below.pop(id(c)) for c in n.children]
        for a, b in itertools.combinations(groups, 2):
            ia, ib = np.array(a), np.array(b)
            block = tipd[ia][:, None] + tipd[ib][None, :] - 2 * depth[id(n)]
            dist[np.ix_(ia, ib)] = block
            dist[np.ix_(ib, ia)] = block.T
        below[id(n)] = [i for g in groups for i in g]
    return dist


def parsimony_changes(order, children_idx, leaf_state):
    """Minimum number of state changes for a binary trait on a multifurcating tree (exact, Sankoff 0/1 costs).
    `leaf_state` maps leaf position -> 0/1 per permutation column (shape tips x perms)."""
    cost = {}
    for node_id, kids, leaf_pos in order:
        if leaf_pos is not None:
            s = leaf_state[leaf_pos]
            cost[node_id] = (np.where(s == 0, 0, np.inf), np.where(s == 1, 0, np.inf))
            continue
        c0 = np.zeros(leaf_state.shape[1])
        c1 = np.zeros(leaf_state.shape[1])
        for k in kids:
            k0, k1 = cost.pop(k)
            c0 += np.minimum(k0, k1 + 1)
            c1 += np.minimum(k1, k0 + 1)
        cost[node_id] = (c0, c1)
    root0, root1 = cost[order[-1][0]]
    return np.minimum(root0, root1)


def host_signal(root, bins, hosts, sample_of, perms, rng):
    names = [leaf.name for leaf in leaves(root)]
    pos = {n: i for i, n in enumerate(names)}
    order = []
    for n in postorder(root):
        order.append((id(n), [id(c) for c in n.children], pos[n.name] if not n.children else None))
    state = np.array([1 if hosts[n] == bins["b"] else 0 for n in names])
    dist = patristic(root, names)
    iu = np.triu_indices(len(names), 1)
    dvec = dist[iu]

    def ratio(states):
        same = states[iu[0]] == states[iu[1]]
        return dvec[~same].mean() / dvec[same].mean()

    samples = np.array([sample_of[n] for n in names])
    uniq = np.unique(samples)
    sample_state = {s: state[samples == s][0] for s in uniq}
    rows = []
    for scheme in ("bins", "samples"):
        perm_states = np.empty((len(names), perms), dtype=int)
        for j in range(perms):
            if scheme == "bins":
                perm_states[:, j] = rng.permutation(state)
            else:
                shuffled = dict(zip(uniq, rng.permutation([sample_state[s] for s in uniq])))
                perm_states[:, j] = [shuffled[s] for s in samples]
        obs_steps = parsimony_changes(order, None, state[:, None])[0]
        null_steps = parsimony_changes(order, None, perm_states)
        obs_ratio = ratio(state)
        null_ratio = np.array([ratio(perm_states[:, j]) for j in range(perms)])
        rows.append(dict(statistic="parsimony_host_changes", permute=scheme, observed=obs_steps,
                         null_mean=null_steps.mean(), null_sd=null_steps.std(ddof=1),
                         null_min=null_steps.min(), null_max=null_steps.max(),
                         p_value=(1 + (null_steps <= obs_steps).sum()) / (perms + 1),
                         direction="fewer changes than chance = host-structured"))
        rows.append(dict(statistic="between_over_within_patristic", permute=scheme, observed=obs_ratio,
                         null_mean=null_ratio.mean(), null_sd=null_ratio.std(ddof=1),
                         null_min=null_ratio.min(), null_max=null_ratio.max(),
                         p_value=(1 + (null_ratio >= obs_ratio).sum()) / (perms + 1),
                         direction="ratio above chance = host-structured"))
    n_a = int((state == 0).sum())
    n_b = int((state == 1).sum())
    for r in rows:
        r.update(n_tips=len(names), **{f"n_{bins['a']}_bins": n_a, f"n_{bins['b']}_bins": n_b},
                 n_samples=len(uniq), permutations=perms)
    return rows


def weighted_unifrac(root, abundance):
    """Normalised weighted UniFrac (Lozupone et al. 2007). `abundance`: DataFrame bins x samples, columns sum 1."""
    names = list(abundance.index)
    pos = {n: i for i, n in enumerate(names)}
    a = abundance.to_numpy()
    lengths, props = [], []
    below = {}
    depth = {}
    stack = [(root, 0.0)]
    while stack:
        n, d = stack.pop()
        depth[id(n)] = d
        stack.extend((c, d + c.length) for c in n.children)
    for n in postorder(root):
        if not n.children:
            v = a[pos[n.name]]
        else:
            v = sum(below.pop(id(c)) for c in n.children)
        below[id(n)] = v
        if n is not root:
            lengths.append(n.length)
            props.append(v)
    lengths = np.array(lengths)
    props = np.array(props)                 # branches x samples
    tipdepth = np.array([depth[id(leaf)] for leaf in sorted(leaves(root), key=lambda x: pos[x.name])])
    m = a.shape[1]
    out = np.zeros((m, m))
    for i in range(m):
        for j in range(i + 1, m):
            num = (lengths * np.abs(props[:, i] - props[:, j])).sum()
            den = (tipdepth * (a[:, i] + a[:, j])).sum()
            out[i, j] = out[j, i] = num / den
    return out


def permanova(dist, groups, perms, rng):
    """One-way PERMANOVA (Anderson 2001): pseudo-F, R2 and permutation p. Plus PERMDISP (distance to group
    centroid, permutation ANOVA) so a location effect can be told apart from a spread effect."""
    n = len(groups)
    d2 = dist ** 2
    levels = np.unique(groups)
    a = len(levels)

    def ss_w(g):
        total = 0.0
        for lev in levels:
            idx = np.where(g == lev)[0]
            total += d2[np.ix_(idx, idx)].sum() / 2 / len(idx)
        return total

    ss_t = d2.sum() / 2 / n
    w = ss_w(groups)
    f_obs = ((ss_t - w) / (a - 1)) / (w / (n - a))
    f_null = np.empty(perms)
    for j in range(perms):
        pw = ss_w(rng.permutation(groups))
        f_null[j] = ((ss_t - pw) / (a - 1)) / (pw / (n - a))
    p = (1 + (f_null >= f_obs - 1e-12).sum()) / (perms + 1)

    # PERMDISP: squared distance to the group centroid in the full (Euclidean-embedded) space.
    z = np.empty(n)
    for lev in levels:
        idx = np.where(groups == lev)[0]
        sub = d2[np.ix_(idx, idx)]
        k = len(idx)
        z[idx] = np.sqrt(np.maximum(sub.mean(axis=1) - sub.sum() / (2 * k * k), 0))

    def anova_f(g):
        grand = z.mean()
        between = sum(len(z[g == lev]) * (z[g == lev].mean() - grand) ** 2 for lev in levels)
        within = sum(((z[g == lev] - z[g == lev].mean()) ** 2).sum() for lev in levels)
        return (between / (a - 1)) / (within / (n - a)) if within > 0 else np.nan

    disp_obs = anova_f(groups)
    disp_null = np.array([anova_f(rng.permutation(groups)) for _ in range(perms)])
    disp_p = (1 + (disp_null >= disp_obs - 1e-12).sum()) / (perms + 1)
    return dict(pseudo_F=f_obs, R2=(ss_t - w) / ss_t, p_value=p, dispersion_F=disp_obs, dispersion_p=disp_p)


def main():
    selected_p, clusters_p, tree_p, bins_p, samples_p, biosample_p, settings, outdir = sys.argv[1:9]
    cfg = json.loads(settings)["host_structure"]
    perms = int(cfg["permutations"])
    os.makedirs(os.path.join(outdir, "work"), exist_ok=True)
    missing_levels = set(cfg["missing_levels"])

    selected = pd.read_csv(selected_p, sep="\t", dtype=str, keep_default_na=False)
    clusters = pd.read_csv(clusters_p, sep="\t", dtype=str, keep_default_na=False)
    abins = pd.read_csv(bins_p, sep="\t", dtype=str, keep_default_na=False)
    abins["bin_id"] = abins["run_accession"] + "__" + abins["bin"]
    depth = abins.set_index("bin_id")["mean_depth"].astype(float)
    samples = pd.read_csv(samples_p, sep="\t", dtype=str, keep_default_na=False)
    bios = pd.read_csv(biosample_p, sep="\t", dtype=str, keep_default_na=False)
    bios["sample_type"] = bios["env_medium"].str.replace(r"\s+\d+$", "", regex=True)

    sel = selected.merge(clusters[["bin_id", "cluster", "cluster_size", "is_representative"]], on="bin_id",
                         how="left", validate="one_to_one")
    assert sel["cluster"].ne("").all() and sel["cluster"].notna().all(), "bin without a cluster"
    host = dict(zip(sel["bin_id"], sel["host_group"]))
    sample_of = dict(zip(sel["bin_id"], sel["run_accession"]))
    print(f"bins on the tree (all cluster members): {len(sel)}")

    # 1. Cluster host composition ---------------------------------------------------------------------------
    rows = []
    for cl, g in sel.groupby("cluster", sort=True):
        counts = g["host_group"].value_counts()
        rep = g[g["is_representative"] == "yes"].iloc[0]
        hosts = sorted(counts.index)
        rows.append(dict(
            analysis_status=STATUS, cluster=cl, n_bins=len(g), n_samples=g["run_accession"].nunique(),
            n_hosts=len(hosts), host_status="shared" if len(hosts) > 1 else "single_host",
            hosts="+".join(hosts),
            bins_per_host=";".join(f"{h}:{counts[h]}" for h in hosts),
            samples_per_host=";".join(f"{h}:{g.loc[g['host_group'] == h, 'run_accession'].nunique()}"
                                      for h in hosts),
            representative=rep["bin_id"], gtdb_phylum=rep["gtdb_phylum"], gtdb_family=rep["gtdb_family"],
            gtdb_genus=rep["gtdb_genus"], gtdb_species=rep["gtdb_species"],
            gtdb_classification=rep["gtdb_classification"],
            members=",".join(sorted(g["bin_id"]))))
    comp = pd.DataFrame(rows)
    comp.to_csv(os.path.join(outdir, "cluster_host_composition.tsv"), sep="\t", index=False)
    shared = comp[comp["host_status"] == "shared"].sort_values(["n_hosts", "n_bins"], ascending=False)
    shared.drop(columns="members").to_csv(os.path.join(outdir, "shared_lineages.tsv"), sep="\t", index=False)
    summary = (comp.assign(singleton=comp["n_bins"] == 1)
               .groupby(["host_status", "hosts"]).agg(clusters=("cluster", "size"), bins=("n_bins", "sum"),
                                                    singleton_clusters=("singleton", "sum"))
               .reset_index())
    summary.insert(0, "analysis_status", STATUS)
    summary.to_csv(os.path.join(outdir, "cluster_host_summary.tsv"), sep="\t", index=False)
    print(f"clusters {len(comp)}: shared {len(shared)}, single-host {len(comp) - len(shared)}")

    # The same question one rank up: GTDB genera (bins without a genus are left out) and how many of their
    # species clusters are in each host. A genus seen in two hosts through different species is not a shared
    # lineage at species level; this table says how often that happens.
    grows = []
    for genus, g in sel[sel["gtdb_genus"] != ""].groupby("gtdb_genus", sort=True):
        hosts = sorted(g["host_group"].unique())
        per_host = {h: g[g["host_group"] == h] for h in hosts}
        grows.append(dict(
            analysis_status=STATUS, gtdb_genus=genus, gtdb_family=g["gtdb_family"].iloc[0],
            gtdb_phylum=g["gtdb_phylum"].iloc[0], n_bins=len(g), n_clusters=g["cluster"].nunique(),
            n_hosts=len(hosts), host_status="shared" if len(hosts) > 1 else "single_host", hosts="+".join(hosts),
            bins_per_host=";".join(f"{h}:{len(per_host[h])}" for h in hosts),
            clusters_per_host=";".join(f"{h}:{per_host[h]['cluster'].nunique()}" for h in hosts),
            shared_clusters=",".join(sorted(set(g["cluster"]) & set(shared["cluster"])))))
    genera = pd.DataFrame(grows).sort_values(["n_hosts", "n_bins"], ascending=False)
    genera.to_csv(os.path.join(outdir, "genus_host_composition.tsv"), sep="\t", index=False)
    print(f"genera {len(genera)}: shared between hosts {(genera['host_status'] == 'shared').sum()}")

    # Tree: graft members, prune to bins ---------------------------------------------------------------------
    tree = from_bio(Phylo.read(tree_p, "newick").root)
    tips = {leaf.name for leaf in leaves(tree)}
    members_by_rep = {}
    for _, g in sel.groupby("cluster"):
        members_by_rep[g.loc[g["is_representative"] == "yes", "bin_id"].iloc[0]] = list(g["bin_id"])
    grafted = graft(tree, members_by_rep, tips)
    all_bins = set(sel["bin_id"])
    on_tree = all_bins & {leaf.name for leaf in leaves(tree)}
    assert on_tree == all_bins, f"bins missing from the tree: {sorted(all_bins - on_tree)[:5]}"
    bin_tree = prune(tree, all_bins)
    with open(os.path.join(outdir, "work", "bins_expanded.nwk"), "w") as fh:
        fh.write(to_newick(bin_tree) + ";\n")
    print(f"grafted {grafted} cluster members onto their representatives; bin tree has {len(leaves(bin_tree))} tips")

    # 2. Host signal, mallard against bat --------------------------------------------------------------------
    rng = np.random.default_rng(int(cfg["seed"]))
    a_host, b_host = cfg["signal_hosts"]
    signal_rows = []
    for tree_set in ("all_cluster_members", "tree_tips_only"):
        keep = {b for b in all_bins if host[b] in (a_host, b_host)}
        if tree_set == "tree_tips_only":
            keep &= tips
        sub = prune(from_bio_copy(bin_tree), keep)
        for r in host_signal(sub, {"a": a_host, "b": b_host}, host, sample_of, perms, rng):
            signal_rows.append(dict(analysis_status=STATUS, tree_set=tree_set, contrast=f"{a_host}_vs_{b_host}", **r))
    signal = pd.DataFrame(signal_rows)
    lead = ["analysis_status", "tree_set", "contrast", "statistic", "permute", "observed", "null_mean", "null_sd",
            "null_min", "null_max", "p_value", "permutations"]
    signal = signal[lead + [c for c in signal.columns if c not in lead]]
    signal.to_csv(os.path.join(outdir, "host_signal.tsv"), sep="\t", index=False)
    print(signal[["tree_set", "statistic", "permute", "observed", "null_mean", "p_value"]].to_string())

    # 3. Weighted UniFrac between samples ---------------------------------------------------------------------
    sel["mean_depth"] = sel["bin_id"].map(depth)
    assert sel["mean_depth"].notna().all(), "bin without a depth in the analysis set"
    meta = samples.merge(bios[["sra_run_accession", "sample_type"]], left_on="run_accession",
                         right_on="sra_run_accession", how="left")
    meta["host"] = meta["batch"]
    per_sample = (sel.groupby("run_accession")
                  .agg(n_bins=("bin_id", "size"), summed_depth=("mean_depth", "sum")).reset_index())
    sample_table = per_sample.merge(meta, on="run_accession", how="left", validate="one_to_one")
    factor_cols = sorted(set(cfg["all_sample_factors"]) | set(cfg["within_host_factors"]))
    for col in factor_cols:
        if col not in sample_table.columns:
            sample_table[col] = ""
    keep_cols = ["run_accession", "sample_id", "host", "n_bins", "summed_depth"] + \
        [c for c in factor_cols if c != "host"]
    sample_table = sample_table[keep_cols].sort_values(["host", "sample_id"]).reset_index(drop=True)
    sample_table.insert(0, "analysis_status", STATUS)
    sample_table.to_csv(os.path.join(outdir, "sample_bins.tsv"), sep="\t", index=False)

    order = list(sample_table["run_accession"])
    ab = (sel.pivot_table(index="bin_id", columns="run_accession", values="mean_depth", aggfunc="sum",
                          fill_value=0.0).reindex(columns=order))
    ab = ab / ab.sum(axis=0)
    uni = weighted_unifrac(bin_tree, ab)
    labels = list(sample_table["sample_id"])
    pd.DataFrame(uni, index=labels, columns=labels).to_csv(
        os.path.join(outdir, "weighted_unifrac.tsv"), sep="\t", float_format="%.6f")
    print(f"weighted UniFrac over {len(order)} samples")

    # 4. PERMANOVA --------------------------------------------------------------------------------------------
    perm_rows = []
    within = cfg["within_host"]
    tests = [("all_samples", f) for f in cfg["all_sample_factors"]] + \
            [(f"within_{within}", f) for f in cfg["within_host_factors"]]
    for min_bins in cfg["min_bins_per_sample"]:
        for scope, factor in tests:
            st = sample_table
            if scope != "all_samples":
                st = st[st["host"] == within]
            st = st[st["n_bins"] >= int(min_bins)]
            base = dict(analysis_status=STATUS, min_bins_per_sample=int(min_bins), scope=scope, factor=factor)
            if factor not in samples.columns and factor not in ("host", "sample_type"):
                perm_rows.append(dict(base, n_samples=len(st), result="not_tested",
                                      note=f"no `{factor}` column in {samples_p} or the BioSample metadata"))
                continue
            st = st[~st[factor].isin(missing_levels)]
            counts = st[factor].value_counts()
            levels = ";".join(f"{k}:{v}" for k, v in sorted(counts.items()))
            if len(counts) < 2 or (counts >= 2).sum() < 2:
                perm_rows.append(dict(base, n_samples=len(st), levels=levels, result="not_tested",
                                      note="fewer than two levels with at least two samples"))
                continue
            idx = [order.index(r) for r in st["run_accession"]]
            res = permanova(uni[np.ix_(idx, idx)], st[factor].to_numpy(), perms, rng)
            note = ""
            if factor == "sample_type":
                note = "sample type is bat feces vs bird cloacal swab: the same split as bat vs bird"
            if (counts < 2).any():
                note = (note + "; " if note else "") + "a level has a single sample"
            perm_rows.append(dict(base, n_samples=len(st), levels=levels, result="tested", **res,
                                  permutations=perms, note=note))
    pm = pd.DataFrame(perm_rows)
    lead = ["analysis_status", "min_bins_per_sample", "scope", "factor", "result", "n_samples", "levels",
            "pseudo_F", "R2", "p_value", "dispersion_F", "dispersion_p", "permutations", "note"]
    pm = pm.reindex(columns=lead)
    pm["permutations"] = pm["permutations"].astype("Int64")
    pm.to_csv(os.path.join(outdir, "permanova.tsv"), sep="\t", index=False, float_format="%.4f")
    print(pm[["min_bins_per_sample", "scope", "factor", "n_samples", "R2", "p_value", "dispersion_p"]].to_string())


def from_bio_copy(node):
    """Deep copy of a Node tree (prune rewires parents in place)."""
    new = Node(node.name, node.length)
    for c in node.children:
        k = from_bio_copy(c)
        k.parent = new
        new.children.append(k)
    return new


if __name__ == "__main__":
    main()
