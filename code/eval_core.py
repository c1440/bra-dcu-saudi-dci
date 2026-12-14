"""Shared evaluation routines for the revision (all on the authors' saudi_model.py).
Every number in Tables 6-12 and the sweeps is produced by functions in this file."""
import itertools, statistics, random
import numpy as np, networkx as nx
import saudi_model as sm
import fixed_metrics as fm

SAR_PER_UNIT = 15.73 * 3280.84 * 3.75 / 1e6     # SAR million per cost unit (one km of soft-earth build)

def design_cost(net, added):
    return sum(c for a, b, c in net.candidates() if (a, b) in set(map(tuple, added)))

def order_attack(G, mode, seed=0):
    """Full adaptive removal order of nodes (degree: highest degree first; betweenness: recomputed each step)."""
    H = G.copy(); order = []
    ns = None
    if mode == "random":
        ns = sorted(G.nodes(), key=str); random.Random(seed).shuffle(ns); return ns
    while H.number_of_nodes() > 1:
        if mode == "degree":
            v = max(sorted(H.degree), key=lambda x: x[1])[0]
        else:
            b = nx.betweenness_centrality(H); v = max(sorted(b, key=str), key=lambda n: b[n])
        H.remove_node(v); order.append(v)
    return order

def R_index(G, mode):
    N = G.number_of_nodes(); order = order_attack(G, mode); H = G.copy(); t = 0.0
    for v in order:
        H.remove_node(v)
        if H.number_of_nodes(): t += len(max(nx.connected_components(H), key=len)) / N
    return t / N

def served(net, G, removed):
    """PDR: share of gravity demand between SURVIVING nodes whose endpoints are still connected."""
    H = G.copy(); H.remove_nodes_from(removed); m = sm._comp(H)
    pairs = [(a, b, w) for a, b, w in net.demand_pairs(G) if a in m and b in m]
    tot = sum(w for _, _, w in pairs)
    return sum(w for a, b, w in pairs if m[a] == m[b]) / tot if tot else 1.0

def dcs_separated(net, G, removed):
    H = G.copy(); H.remove_nodes_from(removed); m = sm._comp(H)
    alive = [d for d in net.dc if d in H]
    return any(m[a] != m[b] for a, b in itertools.combinations(alive, 2))

def attacks_until(net, G, mode, kind, thr=0.5):
    order = order_attack(G, mode)
    for k in range(1, len(order) + 1):
        rem = order[:k]
        if kind == "sep" and dcs_separated(net, G, rem): return k
        if kind == "pdr" and served(net, G, rem) < thr: return k
    return len(order)

def isolation_union(net, G):
    """Union over all single-link cuts of non-DC cities cut off from every DC site; (n cities, population)."""
    iso = {}; H = G.copy()
    for u, v, d in list(G.edges(data=True)):
        H.remove_edge(u, v); m = sm._comp(H)
        for n in H.nodes():
            c = net.city_of[n]
            if c in sm.DC_CITIES: continue
            if not any(m[n] == m[dc] for dc in net.dc): iso[c] = iso.get(c, 0) + 0
        H.add_edge(u, v, **d)
    pop = {}
    for n in G.nodes(): pop[net.city_of[n]] = pop.get(net.city_of[n], 0) + net.pop[n]
    return sorted(iso), sum(pop[c] for c in iso) / 1e6

def city_pairs_disconnectable(net, G):
    """City pairs (of C(19,2)) that some single-link cut disconnects (a city is represented by its first/DC node)."""
    rep = {}
    for n in G.nodes():
        c = net.city_of[n]
        if c not in rep or n.endswith("-DC"): rep[c] = n
    cities = sorted(rep); bad = set(); H = G.copy()
    for u, v, d in list(G.edges(data=True)):
        H.remove_edge(u, v); m = sm._comp(H)
        for a, b in itertools.combinations(cities, 2):
            if m[rep[a]] != m[rep[b]]: bad.add((a, b))
        H.add_edge(u, v, **d)
    return len(bad), len(list(itertools.combinations(cities, 2)))

def response_times(net, G, proc_ms=1.0):
    """Population-weighted round-trip response time to the nearest DC site (2*delay + proc), and to the second nearest."""
    dist = dict(nx.all_pairs_dijkstra_path_length(G, weight="L"))
    rep = {}
    for n in G.nodes():
        c = net.city_of[n]
        if c not in rep or n.endswith("-DC"): rep[c] = n
    pop = {}
    for n in G.nodes(): pop[net.city_of[n]] = pop.get(net.city_of[n], 0) + net.pop[n]
    tot = sum(pop.values()); r1 = r2 = 0.0
    for c, n in rep.items():
        ds = sorted(dist[n][d] for d in net.dc if d in dist[n])
        r1 += pop[c] * (2 * ds[0] / 200 + proc_ms); r2 += pop[c] * (2 * ds[1] / 200 + proc_ms)
    return r1 / tot, r2 / tot

def all_designs(net, beta=0.20, seeds=range(30), include_ablations=True):
    """Returns dict name -> dict(G, added, ...) for T0, ablations, T1, T3, T*; T2 as list of graphs."""
    C0 = net.total_cost(); B = beta * C0; out = {}
    out["T0"] = dict(G=net.G.copy(), added=[])
    if include_ablations:
        for key, nm in (("DC", "J_DC"), ("U", "J_U"), ("R", "J_R")):
            G, a = sm.greedy(net, B, sm.objective(key, net)); out[nm] = dict(G=G, added=a)
    G, a = sm.greedy(net, B, sm.objective("DCU", net)); out["T1"] = dict(G=G, added=a)
    G, a = fm.lambda2_greedy(net, B); out["T3"] = dict(G=G, added=a)
    bj, bs = fm.exact_min_cost_general(net, sm.objective("DCU", net), B, kmax=4)
    G = net.G.copy()
    for a_, b_, _ in bs: net.add_corridor(G, a_, b_)
    out["Tstar"] = dict(G=G, added=[(a_, b_) for a_, b_, _ in bs], J=bj)
    out["T2"] = [sm.random_aug(net, B, s) for s in seeds]
    return out, B, C0
