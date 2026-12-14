"""Figure 2: Saudi DCI model, regenerated from the model itself with non-overlapping labels."""
import networkx as nx, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import saudi_model as sm
net = sm.Net(sm.CITY.keys()); B = 0.2 * net.total_cost()
G1, added = sm.greedy(net, B, sm.objective("DCU", net))
br = {frozenset(e) for e in nx.bridges(net.G)}
def cpair(G, u, v, d): return frozenset(d["city_pair"])
orig, bridge = set(), set()
for u, v, d in net.G.edges(data=True):
    if d["intra"]: continue
    (bridge if frozenset((u, v)) in br else orig).add(frozenset(d["city_pair"]))
add = {frozenset(p) for p in added}
xy = {c: (v[1], v[0]) for c, v in sm.CITY.items()}
# nudge the two crowded west-coast cities apart for readability only
xy["Makkah"] = (xy["Makkah"][0] + 0.55, xy["Makkah"][1] - 0.35); xy["Jeddah"] = (xy["Jeddah"][0] - 0.35, xy["Jeddah"][1])
off = {"Riyadh": (-0.7, 0.75, "right"), "Jeddah": (-0.6, -0.1, "right"), "Makkah": (0.6, -0.55, "left"), "Dammam": (0.45, 0.3, "left"),
       "Hofuf": (0.5, 0.0, "left"), "Jubail": (-0.5, 0.1, "right"), "Kharj": (0.5, -0.45, "left"), "Taif": (0.55, 0.3, "left"),
       "Madinah": (0.5, 0.4, "left"), "Yanbu": (-0.5, 0.1, "right"), "NEOM": (-0.5, 0.1, "right"), "Tabuk": (-0.4, 0.55, "right"),
       "Hail": (0.5, 0.1, "left"), "Buraidah": (0.5, 0.35, "left"), "Sakaka": (0.5, 0.1, "left"), "Arar": (0.5, 0.1, "left"),
       "Abha": (-0.5, 0.1, "right"), "Najran": (0.5, 0.0, "left"), "Jazan": (0.5, -0.3, "left")}
plt.rcParams["font.family"] = "serif"
fig, ax = plt.subplots(figsize=(8.6, 7.4))
def seg(p, **k): a, b = tuple(p); ax.plot(*zip(xy[a], xy[b]), **k)
for p in orig: seg(p, color="#9a9a9a", lw=1.6, zorder=1)
for p in bridge: seg(p, color="#c0392b", lw=3, zorder=2)
for p in add: seg(p, color="#16a085", lw=2.8, ls=(0, (4, 2)), zorder=3)
for c, (x, y) in xy.items():
    dc = c in sm.DC_CITIES
    ax.scatter(x, y, s=40 + sm.CITY[c][2] / 6e3, color="#e67e22" if dc else "#2c3e50", zorder=4, edgecolor="white", lw=.8)
    dx, dy, ha = off[c]; ax.text(x + dx, y + dy, c, fontsize=11, ha=ha, va="center", weight="bold" if dc else "normal", zorder=5,
                                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=.8))
ax.set_aspect(1.1); ax.axis("off"); ax.set_xlim(33.8, 52.6); ax.set_ylim(15.7, 31.8)
from matplotlib.lines import Line2D
h = [Line2D([], [], marker="o", color="w", mfc="#e67e22", ms=10, label="Data center city"),
     Line2D([], [], marker="o", color="w", mfc="#2c3e50", ms=7, label="Other city (size = population)"),
     Line2D([], [], color="#c0392b", lw=3, label="Bridge corridor"), Line2D([], [], color="#9a9a9a", lw=1.6, label="Other corridor"),
     Line2D([], [], color="#16a085", lw=2.8, ls=(0, (4, 2)), label="Added by BRA-DCU, $\\beta$ = 20%")]
ax.legend(handles=h, loc="lower left", fontsize=10, frameon=False)
fig.tight_layout(); fig.savefig("../figures/saudi_model.png", dpi=200); print(added)
