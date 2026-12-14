"""Second-review experiments (all on the authors' saudi_model.py):
 1. greedy trace for the ablation objectives (why J_DC keeps adding links)
 2. sensitivity of BRA-DCU to w, F, kappa and the rocky shares on the full model
 3. random LINK failures (new challenge)
 4. run times
Writes results_revision.json"""
import json, time, statistics, itertools, random
import numpy as np, networkx as nx
import saudi_model as sm, fixed_metrics as fm, eval_core as ec

out = {}
net = sm.Net(sm.CITY.keys()); C0 = net.total_cost(); B = 0.2 * C0

# ---- 1. greedy trace of J_DC and J_DCU ----
def trace(name):
    J = sm.objective(name, net); G = net.G.copy(); left = B; added = []; rows = []
    cand = net.candidates()
    while True:
        pool = [(a, b, c) for a, b, c in cand if c <= left and (a, b) not in added]
        if not pool: break
        base = J(G); best = None; bg = 0
        for a, b, c in pool:
            H = G.copy(); net.add_corridor(H, a, b); g = (J(H) - base) / c
            if g > bg + 1e-12: bg, best = g, (a, b, c)
        if not best: break
        a, b, c = best; s0 = sm.S_DC(net, G); r0 = sm.R(G); su0 = sm.S_U(net, G)
        net.add_corridor(G, a, b); left -= c; added.append((a, b))
        rows.append(dict(link=f"{a}-{b}", cost=round(c), dS_DC=round(sm.S_DC(net, G) - s0, 4), dS_U=round(sm.S_U(net, G) - su0, 4),
                         dR=round(sm.R(G) - r0, 4), cuts_sep=fm.cuts_sep(net, G.copy())))
    return rows
out["trace_DC"] = trace("DC"); out["trace_DCU"] = trace("DCU"); out["trace_U"] = trace("U"); out["trace_R"] = trace("R")

# ---- 2. sensitivity ----
orig_city = dict(sm.CITY)
def patch_rho(f):
    for c, v in orig_city.items(): sm.CITY[c] = (v[0], v[1], v[2], f(v[3]))
def run_variant(label, kappa=1.4, F=50.0, w=0.25, rho=None):
    patch_rho(rho or (lambda r: r))
    n = sm.Net(sm.CITY.keys(), kappa=kappa, F_=F); c0 = n.total_cost(); b = 0.2 * c0
    G, added = sm.greedy(n, b, sm.objective("DCU", n, w=w))
    cost = sum(c for a_, b_, c in n.candidates() if (a_, b_) in set(added))
    rnd = [sm.random_aug(n, b, s) for s in range(30)]
    r = dict(label=label, kappa=kappa, F=F, w=w, C0=round(c0), B=round(b), added=[f"{a}-{b_}" for a, b_ in added], cost=round(cost),
             cuts_sep=fm.cuts_sep(n, G.copy()), worst=round(fm.worst_cut_demand_lost(n, G.copy()), 4),
             S_DC=round(sm.S_DC(n, G), 3), S_U=round(sm.S_U(n, G), 3),
             T0_cuts=fm.cuts_sep(n, n.G.copy()), T2_cuts=round(statistics.mean(fm.cuts_sep(n, g.copy()) for g in rnd), 2),
             T2_worst=round(statistics.mean(fm.worst_cut_demand_lost(n, g.copy()) for g in rnd), 4),
             R=round(sm.R(G), 3))
    patch_rho(lambda r: r); return r
sens = []
for w in (0.0, 0.1, 0.25, 0.5, 1.0): sens.append(run_variant(f"w={w}", w=w))
for F in (0, 25, 50, 75, 100): sens.append(run_variant(f"F={F}", F=float(F)))
for k in (1.0, 1.2, 1.4, 1.6, 1.8): sens.append(run_variant(f"kappa={k}", kappa=k))
sens.append(run_variant("rho x0.5", rho=lambda r: r * 0.5))
sens.append(run_variant("rho x1.5", rho=lambda r: min(1.0, r * 1.5)))
sens.append(run_variant("rho all 0.30", rho=lambda r: 0.30))
out["sensitivity"] = sens

# ---- 3. random link failures (Bernoulli, each link fails with prob p; seeds 0..99) ----
net = sm.Net(sm.CITY.keys())
D, B, C0 = ec.all_designs(net)
def betas():
    return {b: sm.greedy(net, b * C0, sm.objective("DCU", net))[0] for b in (0.10, 0.20, 0.30)}
GB = betas()
P = [0, .05, .10, .15, .20, .25, .30]
def link_fail_curve(G, seeds=range(100)):
    pairs = net.demand_pairs(G); tot = sum(w for _, _, w in pairs); dcp = list(itertools.combinations(net.dc, 2))
    edges = list(G.edges()); res = {p: ([], []) for p in P}
    for p in P:
        for s in seeds:
            rng = random.Random(1000 * s + round(p * 100)); H = G.copy()
            H.remove_edges_from([e for e in edges if rng.random() < p]); m = sm._comp(H)
            res[p][0].append(sum(w for a, b, w in pairs if m[a] == m[b]) / tot)
            res[p][1].append(sum(m[a] == m[b] for a, b in dcp) / len(dcp))
    return {p: (float(np.mean(v[0])), float(1.96 * np.std(v[0], ddof=1) / np.sqrt(len(v[0]))),
                float(np.mean(v[1])), float(1.96 * np.std(v[1], ddof=1) / np.sqrt(len(v[1])))) for p, v in res.items()}
lf = {"T0": link_fail_curve(D["T0"]["G"])}
for b, G in GB.items(): lf[f"T1_{int(b*100)}"] = link_fail_curve(G)
lf["T3"] = link_fail_curve(D["T3"]["G"]); lf["Tstar"] = link_fail_curve(D["Tstar"]["G"])
rows = [link_fail_curve(g, seeds=range(10 * i, 10 * i + 10)) for i, g in enumerate(D["T2"])]   # 30 graphs x 10 distinct failure seeds
lf["T2"] = {p: tuple(float(np.mean([r[p][i] for r in rows])) for i in range(4)) for p in P}
out["link_failures"] = {k: {str(p): v for p, v in d.items()} for k, d in lf.items()}

# ---- 4. run times ----
t = time.time(); sm.greedy(net, B, sm.objective("DCU", net)); out["time_bra"] = time.time() - t
t = time.time(); fm.lambda2_greedy(net, B); out["time_t3"] = time.time() - t
t = time.time(); fm.exact_min_cost_general(net, sm.objective("DCU", net), B, kmax=4); out["time_tstar"] = time.time() - t
# number of budget-feasible sets
cand = sorted(net.candidates(), key=lambda x: x[2]); n_feas = 0
for k in range(1, 5):
    for S in itertools.combinations(cand, k):
        if sum(x[2] for x in S) <= B: n_feas += 1
out["tstar_sets"] = n_feas
json.dump(out, open("results_revision.json", "w"), indent=1)
print(json.dumps({k: out[k] for k in ("time_bra", "time_t3", "time_tstar", "tstar_sets")}, indent=1))
for r in out["sensitivity"]: print(r)
for k in ("trace_DC", "trace_DCU", "trace_U", "trace_R"): print(k, out[k])
for k, v in out["link_failures"].items(): print(k, [round(v[str(p)][0], 3) for p in P], [round(v[str(p)][2], 3) for p in P])
