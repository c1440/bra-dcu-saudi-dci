"""Figure 2 (revised): map of the 19-city model + insets showing the three sites of Jeddah (with Makkah and Taif), Riyadh and Dammam
and the corridor that lands at each site. Everything is drawn from saudi_model.py."""
import math, networkx as nx, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import saudi_model as sm
plt.rcParams.update({"font.family": "serif", "font.size": 8})
net = sm.Net(sm.CITY.keys()); B = 0.2 * net.total_cost()
G1, added = sm.greedy(net, B, sm.objective("DCU", net))
br = {frozenset(e) for e in nx.bridges(net.G)}
orig, bridge = set(), set()
for u, v, d in net.G.edges(data=True):
    if d["intra"]: continue
    (bridge if frozenset((u, v)) in br else orig).add(frozenset(d["city_pair"]))
add = {frozenset(p) for p in added}
xy = {c: (v[1], v[0]) for c, v in sm.CITY.items()}
xy["Makkah"] = (xy["Makkah"][0] + 0.75, xy["Makkah"][1] - 0.45); xy["Jeddah"] = (xy["Jeddah"][0] - 0.35, xy["Jeddah"][1] + 0.1)
xy["Taif"] = (xy["Taif"][0] + 0.55, xy["Taif"][1] + 0.55)
off = {"Riyadh": (-0.5, 0.65, "right"), "Jeddah": (-0.45, 0.0, "right"), "Makkah": (0.5, -0.45, "left"), "Dammam": (0.4, 0.45, "left"),
       "Hofuf": (0.5, -0.05, "left"), "Jubail": (-0.45, 0.2, "right"), "Kharj": (0.5, -0.4, "left"), "Taif": (0.5, 0.3, "left"),
       "Madinah": (0.5, 0.4, "left"), "Yanbu": (-0.5, 0.1, "right"), "NEOM": (-0.5, 0.1, "right"), "Tabuk": (-0.4, 0.55, "right"),
       "Hail": (0.5, 0.1, "left"), "Buraidah": (0.5, 0.35, "left"), "Sakaka": (0.5, 0.1, "left"), "Arar": (0.5, 0.1, "left"),
       "Abha": (-0.5, 0.1, "right"), "Najran": (0.5, 0.0, "left"), "Jazan": (0.5, -0.3, "left")}
fig = plt.figure(figsize=(7.0, 5.9))
gs = fig.add_gridspec(3, 2, width_ratios=[1.45, 1], hspace=0.28, wspace=0.05, left=0.0, right=0.995, top=0.97, bottom=0.02)
ax = fig.add_subplot(gs[:, 0])
def seg(p, **k): a, b = tuple(p); ax.plot(*zip(xy[a], xy[b]), **k)
for p in orig: seg(p, color="#9a9a9a", lw=1.2, zorder=1)
for p in bridge: seg(p, color="#c0392b", lw=2.2, zorder=2)
for p in add: seg(p, color="#16a085", lw=2.2, ls=(0, (4, 2)), zorder=3)
for c, (x, y) in xy.items():
    dc = c in sm.DC_CITIES
    ax.scatter(x, y, s=22 + sm.CITY[c][2] / 9e3, color="#e67e22" if dc else "#2c3e50", zorder=4, edgecolor="white", lw=.6)
    dx, dy, ha = off[c]; ax.text(x + dx, y + dy, c, fontsize=7.5, ha=ha, va="center", weight="bold" if dc else "normal", zorder=5,
                                bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=.85))
for (lab, cx, cy, w, h) in (("b", 39.9, 21.45, 2.5, 1.7), ("c", 46.8, 24.75, 1.6, 1.3), ("d", 50.0, 26.5, 1.5, 1.3)):
    pass
ax.text(32.3, 31.9, "(a)", fontsize=9, weight="bold", va="bottom")
ax.set_aspect(1.1); ax.axis("off"); ax.set_xlim(32.2, 52.6); ax.set_ylim(15.7, 32.4)
h = [Line2D([], [], marker="o", color="w", mfc="#e67e22", ms=7, label="Data center city"),
     Line2D([], [], marker="o", color="w", mfc="#2c3e50", ms=5, label="Other city"),
     Line2D([], [], color="#c0392b", lw=2.2, label="Bridge corridor"), Line2D([], [], color="#9a9a9a", lw=1.2, label="Other corridor"),
     Line2D([], [], color="#16a085", lw=2.2, ls=(0, (4, 2)), label="Added, $\\beta$ = 20%")]
ax.legend(handles=h, loc="lower right", bbox_to_anchor=(1.0, 0.0), fontsize=6.5, frameon=False)
ax.text(32.4, 31.7, "Circle size = population.\nJeddah, Makkah, Taif drawn\napart; see (b).", fontsize=6.5, ha="left", va="top", style="italic")


# ---- schematic insets: which corridor lands at which site ----
corr = []
for u, v, d in net.G.edges(data=True):
    if not d["intra"]: corr.append((*d["city_pair"], "bridge" if frozenset((u, v)) in br else "orig"))
for a, b in added: corr.append((a, b, "add"))
STY = {"orig": dict(color="#6b6b6b", lw=1.2), "bridge": dict(color="#c0392b", lw=1.8), "add": dict(color="#16a085", lw=1.8, ls=(0, (4, 2)))}
def kind_of(a, b):
    for x, y, k in corr:
        if {x, y} == {a, b}: return k
def inset(axx, title, nodes, ring_edges, links, stubs, xlim, ylim, labels):
    for a, b in ring_edges: axx.plot(*zip(nodes[a], nodes[b]), color="#2c3e50", lw=1.4, zorder=2)
    for a, b, ca, cb, rad in links:
        k = kind_of(ca, cb); axx.annotate("", xy=nodes[b], xytext=nodes[a], arrowprops=dict(arrowstyle="-", connectionstyle=f"arc3,rad={rad}", shrinkA=0, shrinkB=0, **STY[k]), zorder=2)
    for node, partners, base in stubs:
        n = len(partners); span = 70 if n > 1 else 0
        for i, (cityA, partner) in enumerate(partners):
            ang = math.radians(base + (span * (i / (n - 1) - 0.5) if n > 1 else 0)); L = 0.95
            ex, ey = nodes[node][0] + L * math.cos(ang), nodes[node][1] + L * math.sin(ang); k = kind_of(cityA, partner)
            axx.plot([nodes[node][0], ex], [nodes[node][1], ey], zorder=2, **STY[k])
            c = math.cos(ang); ha = "left" if c > 0.35 else ("right" if c < -0.35 else "center"); va = "bottom" if math.sin(ang) > 0.5 and ha == "center" else ("top" if math.sin(ang) < -0.5 and ha == "center" else "center")
            axx.text(ex + (0.06 if ha == "left" else -0.06 if ha == "right" else 0), ey + (0.06 if va == "bottom" else -0.06 if va == "top" else 0), partner, fontsize=7, ha=ha, va=va,
                     color="#0e7c66" if k == "add" else "black")
    for n_, (x, y) in nodes.items():
        kind = labels[n_][0]
        axx.scatter(x, y, s=44 if kind == "dc" else 30, color={"dc": "#e67e22", "land": "#7f8c8d", "city": "#2c3e50"}[kind], zorder=4, edgecolor="white", lw=.6)
        dx, dy, ha, va = labels[n_][2]
        axx.text(x + dx, y + dy, labels[n_][1], fontsize=6.8, ha=ha, va=va, zorder=5, weight="bold" if kind == "dc" else "normal", bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=.9))
    axx.set_xlim(*xlim); axx.set_ylim(*ylim); axx.set_xticks([]); axx.set_yticks([])
    for s_ in axx.spines.values(): s_.set_color("#999"); s_.set_linewidth(.6)
    axx.set_title(title, fontsize=8, loc="left", weight="bold", pad=2)
# (b) Jeddah ring + Makkah + Taif
nb = {"JA": (0, .55), "JD": (-0.75, -0.25), "JB": (0, -0.95), "Mk": (2.0, -0.95), "Tf": (4.1, -0.95)}
inset(fig.add_subplot(gs[0, 1]), "(b) Jeddah, Makkah, Taif", nb, [("JA", "JB"), ("JA", "JD"), ("JB", "JD")],
      [("JB", "Mk", "Jeddah", "Makkah", 0), ("Mk", "Tf", "Makkah", "Taif", 0), ("JB", "Tf", "Jeddah", "Taif", 0.40)],
      [("JA", [("Jeddah", "Yanbu"), ("Jeddah", "Madinah"), ("Jeddah", "Riyadh")], 90), ("Mk", [("Makkah", "Yanbu")], 60), ("Tf", [("Taif", "Abha")], 0)],
      (-1.9, 6.1), (-2.2, 1.95),
      {"JA": ("land", "Jeddah\nnorth site", (-0.12, 0.02, "right", "center")), "JD": ("dc", "Jeddah\nDC site", (-0.1, 0, "right", "center")),
       "JB": ("land", "Jeddah\nsouth site", (-0.05, -0.12, "center", "top")), "Mk": ("city", "Makkah", (-0.1, 0.1, "right", "bottom")), "Tf": ("city", "Taif", (0, 0.12, "center", "bottom"))})
# (c) Riyadh ring
nc = {"RA": (1.0, 0), "RB": (-1.0, 0), "RD": (0, -1.0)}
inset(fig.add_subplot(gs[1, 1]), "(c) Riyadh", nc, [("RA", "RB"), ("RA", "RD"), ("RB", "RD")], [],
      [("RA", [("Riyadh", "Kharj"), ("Riyadh", "Hofuf"), ("Riyadh", "Dammam")], 0), ("RB", [("Riyadh", "Buraidah"), ("Riyadh", "Jeddah")], 180)],
      (-3.2, 3.2), (-1.9, 1.3),
      {"RA": ("land", "Riyadh east site", (0.05, -0.14, "center", "top")), "RB": ("land", "Riyadh west site", (-0.05, -0.14, "center", "top")), "RD": ("dc", "Riyadh DC site", (0, -0.12, "center", "top"))})
# (d) Dammam ring
nd = {"DA": (0, 0.7), "DB": (0, -0.7), "DD": (-0.8, 0)}
inset(fig.add_subplot(gs[2, 1]), "(d) Dammam", nd, [("DA", "DB"), ("DA", "DD"), ("DB", "DD")], [],
      [("DA", [("Dammam", "Jubail")], 90), ("DB", [("Dammam", "Riyadh"), ("Dammam", "Hofuf")], -90)],
      (-2.4, 2.4), (-2.0, 2.0),
      {"DA": ("land", "Dammam\nnorth site", (0.1, 0, "left", "center")), "DB": ("land", "Dammam\nsouth site", (0.1, 0, "left", "center")), "DD": ("dc", "Dammam\nDC site", (-0.1, 0, "right", "center"))})
fig.text(0.995, 0.004, "Insets are schematic: they show which corridor lands at which site (red = bridge, green dashed = added).", fontsize=6, ha="right", style="italic")
fig.savefig("../figures/saudi_model.pdf"); fig.savefig("/tmp/saudi_model_preview.png", dpi=130); print(added)
