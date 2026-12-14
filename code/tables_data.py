"""All table values for the revised manuscript, computed on the authors' saudi_model.py. Writes tables_data.json"""
import json, statistics, itertools
import numpy as np
import saudi_model as sm, fixed_metrics as fm, eval_core as ec

net = sm.Net(sm.CITY.keys()); D, B, C0 = ec.all_designs(net)
cand = {(a, b): c for a, b, c in net.candidates()}
def metrics(G, added):
    od = ec.order_attack(G, "degree"); d = sm.delays(net, G); sc = sm.single_cut_delay(net, G)
    iso, pop = ec.isolation_union(net, G); r1, r2 = ec.response_times(net, G); pairs, tot = ec.city_pairs_disconnectable(net, G)
    cost = sum(cand[tuple(a)] for a in added)
    return dict(cost_units=cost, cost_SAR_M=cost * ec.SAR_PER_UNIT, links=len(added),
        S_DC=sm.S_DC(net, G), S_U=sm.S_U(net, G), cuts_sep=fm.cuts_sep(net, G.copy()), worst=fm.worst_cut_demand_lost(net, G.copy()),
        R_deg=ec.R_index(G, "degree"), R_betw=ec.R_index(G, "betweenness"),
        sep_deg=ec.attacks_until(net, G, "degree", "sep"), sep_betw=ec.attacks_until(net, G, "betweenness", "sep"),
        pdr50_deg=ec.attacks_until(net, G, "degree", "pdr"), pdr50_betw=ec.attacks_until(net, G, "betweenness", "pdr"),
        served1=ec.served(net, G, od[:1]), served2=ec.served(net, G, od[:2]),
        DK=d["D_K"], D3=d["D_3"], DK_worst=sc["D_K_worst"], D3_worst=sc["D_3_worst"],
        resp=r1, resp_fail=r2, iso_cities=len(iso), iso_pop_M=pop, iso_share=pop * 1e6 / sum(net.pop.values()),
        pairs=pairs, pairs_tot=tot, bridges=len(list(__import__("networkx").bridges(G))))
res = {}
for k, v in D.items():
    if k == "T2": continue
    res[k] = metrics(v["G"], v["added"]); res[k]["added"] = [f"{a}-{b}" for a, b in v["added"]]
rows = [metrics(g, [(a, b) for a, b, _ in []] ) for g in []]
t2 = []
for s, g in enumerate(D["T2"]):
    added = [(d["city_pair"][0], d["city_pair"][1]) for u, v, d in g.edges(data=True) if not d["intra"] and "city_pair" in d and frozenset(d["city_pair"]) not in {frozenset(d2["city_pair"]) for _, _, d2 in net.G.edges(data=True) if not d2["intra"]}]
    t2.append(metrics(g, added))
keys = [k for k in t2[0] if isinstance(t2[0][k], (int, float))]
res["T2"] = {k: float(np.mean([r[k] for r in t2])) for k in keys}
res["T2_median_attacks"] = {k: float(np.median([r[k] for r in t2])) for k in ("sep_deg", "sep_betw", "pdr50_deg", "pdr50_betw")}
res["T2_sd"] = {k: float(np.std([r[k] for r in t2], ddof=1)) for k in ("S_DC", "S_U", "cuts_sep", "worst")}
res["meta"] = dict(C0=C0, B=B, N=net.G.number_of_nodes(), M=net.G.number_of_edges(), SAR_PER_UNIT=ec.SAR_PER_UNIT,
                   pop_total=sum(net.pop.values()), Tstar_J=D["Tstar"]["J"], J_T1=sm.objective("DCU", net)(D["T1"]["G"]))
# does a cut-closing set exist within budget when F is small? (exhaustive, <=4 links)
def closure(F):
    n = sm.Net(sm.CITY.keys(), F_=float(F)); b = 0.2 * n.total_cost(); cs = sorted(n.candidates(), key=lambda x: x[2]); best = None
    for k in range(1, 5):
        for S in itertools.combinations(cs, k):
            c = sum(x[2] for x in S)
            if c > b or (best and c >= best[0]): continue
            G = n.G.copy()
            for a, bb, _ in S: n.add_corridor(G, a, bb)
            if fm.cuts_sep(n, G) == 0: best = (c, [f"{a}-{bb}" for a, bb, _ in S])
    return dict(F=F, B=b, best=best)
res["closure_F"] = [closure(F) for F in (0, 25, 50)]
json.dump(res, open("tables_data.json", "w"), indent=1)
for k, v in res.items():
    if k in ("meta", "closure_F", "T2_median_attacks", "T2_sd"): print(k, v); continue
    print(k, {a: (round(b, 3) if isinstance(b, float) else b) for a, b in v.items()})
