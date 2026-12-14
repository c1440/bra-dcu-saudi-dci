"""Figure 3 (revised): (a) degree distributions of the three networks, (b) Cogent backbone with bridges and articulation points."""
import collections, networkx as nx, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import saudi_model as sm
plt.rcParams.update({"font.family": "serif", "font.size": 8})
def load(n):
    G = nx.Graph(nx.read_graphml("data/" + n + ".graphml")); G.remove_edges_from(nx.selfloop_edges(G)); return G
C = load("Cogentco"); E = load("Geant2012"); S = sm.Net(sm.CITY.keys()).G
fig = plt.figure(figsize=(7.0, 2.9)); gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.55], wspace=0.08, left=0.07, right=0.995, top=0.92, bottom=0.17)
a = fig.add_subplot(gs[0, 0])
for name, G, mk, col in (("Cogent", C, "o", "#1f6fb4"), ("GÉANT", E, "s", "#e08a1e"), ("SA-DCI network", S, "^", "#2e8b57")):
    h = collections.Counter(d for _, d in G.degree()); ks = sorted(h)
    a.plot(ks, [h[k] / G.number_of_nodes() for k in ks], marker=mk, ms=4, lw=1.1, label=name, color=col)
a.set_xlabel("degree $k$"); a.set_ylabel("fraction of nodes with degree $k$"); a.legend(fontsize=7.5, frameon=False); a.grid(alpha=.25, lw=.5)
a.spines[["top", "right"]].set_visible(False); a.set_title("(a) Degree distribution", fontsize=8.5, loc="left", weight="bold")
b = fig.add_subplot(gs[0, 1])
pos = {n: (float(d["x"]), -float(d["y"])) for n, d in C.nodes(data=True)}
br = set(map(frozenset, nx.bridges(C))); ap = set(nx.articulation_points(C))
nx.draw_networkx_edges(C, pos, edgelist=[e for e in C.edges() if frozenset(e) not in br], edge_color="#9aa4ad", width=0.6, ax=b)
nx.draw_networkx_edges(C, pos, edgelist=[tuple(e) for e in br], edge_color="#c0392b", width=1.5, ax=b)
nx.draw_networkx_nodes(C, pos, nodelist=[n for n in C if n not in ap], node_size=7, node_color="#2c3e50", ax=b)
nx.draw_networkx_nodes(C, pos, nodelist=list(ap), node_size=18, node_color="#e67e22", ax=b)
b.legend(handles=[Line2D([], [], color="#c0392b", lw=1.5, label=f"bridge ({len(br)})"), Line2D([], [], marker="o", ls="", color="#e67e22", ms=4, label=f"articulation PoP ({len(ap)})"),
                  Line2D([], [], marker="o", ls="", color="#2c3e50", ms=3, label="other PoP")], loc="upper center", fontsize=7, frameon=False, bbox_to_anchor=(0.5, 0.02), ncol=3)
b.axis("off"); b.set_title("(b) Cogent: bridges and articulation points", fontsize=8.5, loc="left", weight="bold")
fig.savefig("../figures/fig_datasets.pdf"); fig.savefig("/tmp/fig_datasets.png", dpi=130)
