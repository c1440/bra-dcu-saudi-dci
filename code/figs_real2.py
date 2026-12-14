"""Figure 4 of the proposal: dataset characterization and challenge curves.

(a) degree distribution of Cogent, GEANT and the Saudi model
(b) Cogent: largest connected component (LCC) under random failures vs adaptive degree / betweenness attacks
(c) Cogent: global efficiency under the same challenges
(d) Saudi model: LCC under the adaptive degree attack, T0 vs BRA-DCU vs random augmentation
(e) Saudi model: packet delivery ratio (demand served) under random site failures
(f) Saudi model: global efficiency under the adaptive degree attack

Random failures: seeds 0..99, mean with 95% confidence band. Random augmentation: seeds 0..29.
Run: python3 figs_real.py   (needs data/Cogentco.graphml, data/Geant2012.graphml)
"""
import collections, json, random, statistics, sys
import networkx as nx
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import saudi_model as sm

SEEDS_FAIL = range(100)
SEEDS_AUG = range(30)


def load(path):
    G = nx.Graph(nx.read_graphml(path)); G.remove_edges_from(nx.selfloop_edges(G)); return G


def order_random(G, seed):
    ns = sorted(G.nodes(), key=str); random.Random(seed).shuffle(ns); return ns


def curve(G, mode, seed=0, weight=None):
    """Remove nodes one by one; return LCC fraction and global efficiency after each removal (q = 0..N-1)."""
    H = G.copy(); N = G.number_of_nodes(); lcc = [1.0]; eff = [nx.global_efficiency(G)]
    rnd = order_random(G, seed) if mode == "random" else None
    for q in range(N - 1):
        if mode == "random":
            v = rnd[q]
        elif mode == "degree":
            v = max(sorted(H.degree, key=lambda x: str(x[0])), key=lambda x: x[1])[0]
        else:
            b = nx.betweenness_centrality(H)
            v = max(sorted(b, key=str), key=lambda n: b[n])
        H.remove_node(v)
        lcc.append(len(max(nx.connected_components(H), key=len)) / N)
        # global efficiency normalized by the original N(N-1)
        n = H.number_of_nodes(); e = nx.global_efficiency(H) * n * (n - 1) / (N * (N - 1)) if n > 1 else 0
        eff.append(e)
    return np.array(lcc), np.array(eff)


def served(net, G, removed):
    H = G.copy(); H.remove_nodes_from(removed)
    m = {}
    for i, cc in enumerate(nx.connected_components(H)):
        for x in cc: m[x] = i
    # demand between surviving sites that is still routable (traffic of a failed site cannot be delivered by any design)
    pairs = [(a, b, w) for a, b, w in net.demand_pairs(G) if a in m and b in m]; tot = sum(w for _, _, w in pairs)
    return sum(w for a, b, w in pairs if m[a] == m[b]) / tot


def mean_ci(rows):
    a = np.array(rows); mu = a.mean(0); ci = 1.96 * a.std(0, ddof=1) / np.sqrt(len(a)); return mu, ci


def main():
    cog = load("data/Cogentco.graphml"); gea = load("data/Geant2012.graphml")
    net = sm.Net(sm.CITY.keys())
    B = 0.20 * net.total_cost()
    G1, added = sm.greedy(net, B, sm.objective("DCU", net))
    BETAS = {0.10: "#9ecae1", 0.20: "#1f6fb4", 0.30: "#08306b"}
    GB = {b: sm.greedy(net, b * net.total_cost(), sm.objective("DCU", net))[0] for b in BETAS}
    aug = [sm.random_aug(net, B, s) for s in SEEDS_AUG]
    out = {"bra_dcu_links": added, "budget": B}

    fig, ax = plt.subplots(2, 3, figsize=(10.5, 6.6))
    C = {"T0": "#555555", "T1": "#1f6fb4", "T2": "#e08a1e", "rand": "#555555", "deg": "#c0392b", "betw": "#7d3c98"}

    # (a) degree distribution
    a = ax[0, 0]
    for name, G, mk in (("Cogent", cog, "o"), ("GÉANT", gea, "s"), ("Saudi", net.G, "^")):
        h = collections.Counter(d for _, d in G.degree()); ks = sorted(h)
        a.plot(ks, [h[k] / G.number_of_nodes() for k in ks], marker=mk, ms=3.5, lw=1, label=name)
    a.set_xlabel("degree k"); a.set_ylabel("P(k)"); a.set_title("(a) Degree distribution", fontsize=11); a.legend(fontsize=8.5)

    # (b, c) Cogent challenges
    N = cog.number_of_nodes(); x = np.arange(N) / N
    rl, re_ = zip(*[curve(cog, "random", s) for s in SEEDS_FAIL])
    dl, de = curve(cog, "degree"); bl, be = curve(cog, "betweenness")
    for axx, rows, d, b, ttl in ((ax[0, 1], rl, dl, bl, "(b) Cogent: LCC"), (ax[0, 2], re_, de, be, "(c) Cogent: global efficiency")):
        mu, ci = mean_ci(rows)
        axx.plot(x, mu, color=C["rand"], lw=1, label="random (100 seeds)"); axx.fill_between(x, mu - ci, mu + ci, color=C["rand"], alpha=.2)
        axx.plot(x, d, color=C["deg"], lw=1, label="degree attack"); axx.plot(x, b, color=C["betw"], lw=1, ls="--", label="betweenness attack")
        axx.set_xlim(0, .3); axx.set_xlabel("fraction of nodes removed"); axx.set_title(ttl, fontsize=11)
    ax[0, 1].legend(fontsize=8.5)
    out["cogent_R_degree"] = float(dl[1:].sum() / N); out["cogent_R_random"] = float(np.mean([r[1:].sum() / N for r in rl]))
    out["cogent_R_betweenness"] = float(bl[1:].sum() / N)

    # (d, f) Saudi under degree attack; (e) Saudi PDR under random failures
    Ns = net.G.number_of_nodes(); xs = np.arange(Ns) / Ns
    l, e = curve(net.G, "degree")
    ax[1, 0].plot(xs, l, color=C["T0"], lw=1.8, label="T0 original"); ax[1, 2].plot(xs, e, color=C["T0"], lw=1.8, label="T0 original")
    for b, col in BETAS.items():
        l, e = curve(GB[b], "degree")
        lab = f"T1 BRA-DCU, $\\beta$={int(b*100)}%"
        ax[1, 0].plot(xs, l, color=col, lw=1.8, label=lab); ax[1, 2].plot(xs, e, color=col, lw=1.8, label=lab)
        out[f"saudi_T1_b{int(b*100)}_lcc_deg"] = l.tolist()
    lr, er = zip(*[curve(G, "degree") for G in aug])
    for axx, rows in ((ax[1, 0], lr), (ax[1, 2], er)):
        mu, ci = mean_ci(rows); axx.plot(xs, mu, color=C["T2"], lw=1.2, label="T2 random aug. (30), $\\beta$=20%"); axx.fill_between(xs, mu - ci, mu + ci, color=C["T2"], alpha=.2)
    ax[1, 0].set_title("(d) Saudi: LCC, degree attack", fontsize=11); ax[1, 2].set_title("(f) Saudi: efficiency, degree attack", fontsize=11)
    ax[1, 0].legend(fontsize=8)

    ks = range(0, 8)
    def pdr_curve(G):
        rows = []
        for s in SEEDS_FAIL:
            o = order_random(G, s); rows.append([served(net, G, o[:k]) for k in ks])
        return mean_ci(rows)
    mu, ci = pdr_curve(net.G); ax[1, 1].errorbar(np.array(ks) / Ns, mu, yerr=ci, color=C["T0"], lw=1.8, capsize=2, label="T0 original")
    out["saudi_T0_pdr_random"] = mu.tolist()
    for b, col in BETAS.items():
        mu, ci = pdr_curve(GB[b]); ax[1, 1].errorbar(np.array(ks) / Ns, mu, yerr=ci, color=col, lw=1.8, capsize=2, label=f"T1 BRA-DCU, $\\beta$={int(b*100)}%")
        out[f"saudi_T1_b{int(b*100)}_pdr_random"] = mu.tolist()
    rows = [pdr_curve(G)[0] for G in aug[:10]]
    mu = np.mean(rows, 0); ax[1, 1].plot(np.array(ks) / Ns, mu, color=C["T2"], lw=1.2, label="T2 random aug.")
    out["saudi_T2_pdr_random"] = mu.tolist()
    ax[1, 1].set_title("(e) Saudi: PDR, random failures", fontsize=11); ax[1, 1].legend(fontsize=8.5)
    for axx in ax[1]: axx.set_xlabel("fraction of sites removed"); axx.set_xlim(0, .3)
    ax[1, 0].set_ylabel("LCC fraction"); ax[0, 1].set_ylabel("LCC fraction"); ax[0, 2].set_ylabel("global efficiency")
    ax[1, 1].set_ylabel("PDR"); ax[1, 2].set_ylabel("global efficiency")

    for axx in ax.flat:
        axx.tick_params(labelsize=9.5); axx.xaxis.label.set_size(10); axx.yaxis.label.set_size(10)
        axx.spines[["top", "right"]].set_visible(False); axx.grid(alpha=.25, lw=.5)
    fig.tight_layout()
    fig.savefig("../figures/fig_challenges.pdf"); print(json.dumps({k: v for k, v in out.items() if not isinstance(v, list) or len(v) < 10}, indent=1))
    json.dump(out, open("results_challenges_v2.json", "w"), indent=1)


if __name__ == "__main__":
    main()
