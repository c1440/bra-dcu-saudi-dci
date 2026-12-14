"""Figure 4: pilot 11-city network, S_DC against budget; regenerated with the 30-seed protocol and the BRA-DCU name."""
import statistics, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import costmodel as cm
k, F = 1.4, 50
C0 = cm.total_cost(k, F)
betas = list(range(0, 41, 2))
J_, R_ = [], []
mean_r, sd_r = [], []
for b in betas:
    B = b / 100 * C0
    H1, _ = cm.greedy(B, cm.J, k, F); H2, _ = cm.greedy(B, cm.R, k, F)
    J_.append(cm.SDC(H1)); R_.append(cm.SDC(H2))
    rs = [cm.SDC(cm.random_aug(B, s, k, F)) for s in range(30)]
    mean_r.append(statistics.mean(rs)); sd_r.append(statistics.pstdev(rs))
plt.rcParams.update({"font.size": 12, "font.family": "serif"})
fig, ax = plt.subplots(figsize=(7.2, 5.0))
m, s = np.array(mean_r), np.array(sd_r)
ax.fill_between(betas, m - s, m + s, color="#cfd6e0", alpha=.7, label="Random $\\pm$1 SD (30 seeds)")
ax.plot(betas, m, color="#44546a", lw=1.8, label="Random, same budget (mean of 30)")
ax.plot(betas, J_, color="#e07b1a", lw=2.2, marker="o", ms=4, label="BRA-DCU (proposed)")
ax.plot(betas, R_, color="#1f2d3d", lw=1.6, ls="--", label="Greedy on $R$ only")
ax.set_xlabel("Budget $\\beta$ (% of existing network cost)"); ax.set_ylabel("$S_{DC}$")
ax.legend(loc="upper center", bbox_to_anchor=(0.5,-0.2), ncol=2, fontsize=10, frameon=False); ax.grid(alpha=.25)
fig.tight_layout(); fig.savefig("../figures/budget_curve.png", dpi=220)
print(list(zip(betas, [round(x,3) for x in J_]))[:14], round(m[-1],3))
