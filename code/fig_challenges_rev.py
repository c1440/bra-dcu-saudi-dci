"""Figure 5 (revised): the challenges. (a,b) Cogent under random site failures and adaptive attacks; (c) Saudi LCC under the degree attack;
(d) Saudi PDR under random site failures; (e) Saudi PDR under random LINK failures (new); (f) Saudi efficiency under the degree attack.
Random failures: seeds 0-99 (95% CI); random augmentation: seeds 0-29. Run: python3 fig_challenges_rev.py"""
import json, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import saudi_model as sm, eval_core as ec
from figs_real2 import load, curve, order_random, served, mean_ci
plt.rcParams.update({"font.family": "serif", "font.size": 8})
SEEDS_FAIL, SEEDS_AUG = range(100), range(30)
cog = load("data/Cogentco.graphml"); net = sm.Net(sm.CITY.keys()); D, B, C0 = ec.all_designs(net, include_ablations=False)
BETAS = {0.10: "#9ecae1", 0.20: "#1f6fb4", 0.30: "#08306b"}
GB = {b: sm.greedy(net, b * C0, sm.objective("DCU", net))[0] for b in BETAS}
aug = D["T2"]; G3 = D["T3"]["G"]; rev = json.load(open("results_revision.json"))["link_failures"]
fig, ax = plt.subplots(2, 3, figsize=(7.0, 5.0))
C = {"T0": "#555555", "T2": "#e08a1e", "T3": "#2e8b57", "rand": "#555555", "deg": "#c0392b", "betw": "#7d3c98"}
N = cog.number_of_nodes(); x = np.arange(N) / N
rl, re_ = zip(*[curve(cog, "random", s) for s in SEEDS_FAIL]); dl, de = curve(cog, "degree"); bl, be = curve(cog, "betweenness")
for axx, rows, d, b, ttl, yl in ((ax[0, 0], rl, dl, bl, "(a) Cogent: LCC", "LCC fraction"), (ax[0, 1], re_, de, be, "(b) Cogent: global efficiency", "global efficiency")):
    mu, ci = mean_ci(rows)
    axx.plot(x, mu, color=C["rand"], lw=1.1, label="random site failures"); axx.fill_between(x, mu - ci, mu + ci, color=C["rand"], alpha=.2)
    axx.plot(x, d, color=C["deg"], lw=1.1, label="degree attack"); axx.plot(x, b, color=C["betw"], lw=1.1, ls="--", label="betweenness attack")
    axx.set_xlim(0, .3); axx.set_xlabel("fraction of sites removed"); axx.set_title(ttl, fontsize=6.6, loc="left", weight="bold"); axx.set_ylabel(yl)
ax[0, 0].legend(fontsize=6.3, frameon=False)
Ns = net.G.number_of_nodes(); xs = np.arange(Ns) / Ns
def lines(axx, fn_T0, fn_T1, fn_T2, fn_T3, ci=True):
    pass
# (c) and (f): degree attack
l0, e0 = curve(net.G, "degree"); l3, e3 = curve(G3, "degree"); lr, er = zip(*[curve(G, "degree") for G in aug])
for axx, y0, y3, rows in ((ax[0, 2], l0, l3, lr), (ax[1, 2], e0, e3, er)):
    axx.plot(xs, y0, color=C["T0"], lw=1.5, label="T0 original")
mu, ci = mean_ci(lr)
for b, col in BETAS.items():
    l, e = curve(GB[b], "degree")
    ax[0, 2].plot(xs, l, color=col, lw=1.5, label=f"T1, $\\beta$={int(b*100)}%"); ax[1, 2].plot(xs, e, color=col, lw=1.5)
for axx, y3, rows in ((ax[0, 2], l3, lr), (ax[1, 2], e3, er)):
    m, c_ = mean_ci(rows); axx.plot(xs, m, color=C["T2"], lw=1.1, label="T2 random, $\\beta$=20%"); axx.fill_between(xs, m - c_, m + c_, color=C["T2"], alpha=.2)
    axx.plot(xs, y3, color=C["T3"], lw=1.1, ls="--", label="T3 $\\lambda_2$, $\\beta$=20%")
ax[0, 2].set_title("(c) SA-DCI: LCC, degree attack", fontsize=6.6, loc="left", weight="bold"); ax[1, 2].set_title("(f) SA-DCI: efficiency, degree attack", fontsize=6.6, loc="left", weight="bold")
ax[0, 2].set_ylabel("LCC fraction"); ax[1, 2].set_ylabel("global efficiency")
for axx in (ax[0, 2], ax[1, 2]): axx.set_xlabel("fraction of sites removed"); axx.set_xlim(0, .3)
# (d) random site failures -> PDR
ks = range(0, 8)
def pdr_curve(G, seeds=SEEDS_FAIL):
    rows = []
    for s in seeds: o = order_random(G, s); rows.append([served(net, G, o[:k]) for k in ks])
    return mean_ci(rows)
mu, ci = pdr_curve(net.G); ax[1, 0].errorbar(np.array(ks) / Ns, mu, yerr=ci, color=C["T0"], lw=1.5, capsize=1.5, label="T0 original")
for b, col in BETAS.items():
    mu, ci = pdr_curve(GB[b]); ax[1, 0].errorbar(np.array(ks) / Ns, mu, yerr=ci, color=col, lw=1.5, capsize=1.5, label=f"T1, $\\beta$={int(b*100)}%")
mu = np.mean([pdr_curve(G, seeds=range(10 * i, 10 * i + 10))[0] for i, G in enumerate(aug)], 0); ax[1, 0].plot(np.array(ks) / Ns, mu, color=C["T2"], lw=1.1, label="T2 random")
mu, ci = pdr_curve(G3); ax[1, 0].plot(np.array(ks) / Ns, mu, color=C["T3"], lw=1.1, ls="--", label="T3 $\\lambda_2$")
ax[1, 0].set_title("(d) SA-DCI: PDR, random site failures", fontsize=6.6, loc="left", weight="bold"); ax[1, 0].set_ylabel("PDR"); ax[1, 0].set_xlabel("fraction of sites removed"); ax[1, 0].set_xlim(0, .3)
# (e) random link failures -> PDR
P = [0, .05, .10, .15, .20, .25, .30]
def draw(key, **kw):
    r = rev[key]; m = [r[str(p)][0] for p in P]; c_ = [r[str(p)][1] for p in P]
    if kw.pop("err", False): ax[1, 1].errorbar(P, m, yerr=c_, capsize=1.5, **kw)
    else: ax[1, 1].plot(P, m, **kw)
draw("T0", color=C["T0"], lw=1.5, err=True, label="T0 original")
for b, col in BETAS.items(): draw(f"T1_{int(b*100)}", color=col, lw=1.5, err=True, label=f"T1, $\\beta$={int(b*100)}%")
draw("T2", color=C["T2"], lw=1.1, label="T2 random"); draw("T3", color=C["T3"], lw=1.1, ls="--", label="T3 $\\lambda_2$")
ax[1, 1].set_title("(e) SA-DCI: PDR, random link failures", fontsize=6.6, loc="left", weight="bold"); ax[1, 1].set_xlabel("probability that a link fails"); ax[1, 1].set_ylabel("PDR"); ax[1, 1].set_xlim(0, .3)
for axx in ax.flat:
    axx.tick_params(labelsize=7.5); axx.spines[["top", "right"]].set_visible(False); axx.grid(alpha=.25, lw=.5)
from matplotlib.lines import Line2D
hs = [Line2D([], [], color=C["T0"], lw=1.5, label="T0 original")] + [Line2D([], [], color=c_, lw=1.5, label=f"T1 BRA-DCU, $\\beta$={int(b*100)}%") for b, c_ in BETAS.items()] + \
     [Line2D([], [], color=C["T2"], lw=1.1, label="T2 random, $\\beta$=20%"), Line2D([], [], color=C["T3"], lw=1.1, ls="--", label="T3 $\\lambda_2$, $\\beta$=20%")]
fig.legend(handles=hs, loc="lower center", ncol=6, fontsize=6.6, frameon=False, columnspacing=1.0, handlelength=1.6)
fig.tight_layout(pad=0.6, w_pad=0.8, h_pad=1.0, rect=(0, 0.05, 1, 1)); fig.savefig("../figures/fig_challenges.pdf"); fig.savefig("/tmp/fig_challenges.png", dpi=130)
json.dump(dict(cogent_R_degree=float(dl[1:].sum() / N), cogent_R_random=float(np.mean([r[1:].sum() / N for r in rl])), cogent_R_betweenness=float(bl[1:].sum() / N),
               cogent_lcc_deg_2pct=float(dl[round(0.02 * N)]), cogent_lcc_rand_2pct=float(np.mean([r[round(0.02 * N)] for r in rl]))), open("results_fig5.json", "w"), indent=1)
print(open("results_fig5.json").read())
