"""Professor-feedback fixes computed on the AUTHORS' OWN saudi_model.py code
(real OSRM distances, real census populations, real greedy/random/exact routines).

Adds:
  - cuts_sep / worst_cut_demand_lost : replacement for Eqs. 4-5 (Point 2) that
    cannot rise from a link that closes no bridge.
  - lambda2_greedy : T3, the cost-aware algebraic-connectivity heuristic
    (Alenazi et al. 2014), missing from the submitted code (Point 3).
  - exact_min_cost(..., kmax=4) : extends T* from 3 to 4 links (Point 3/19).
  - budget sweep at 10/20/30% for Figure 4 / Point 26.
  - isolation stats for Table 10 / Point 28.
"""
import itertools, statistics, random
import networkx as nx
import saudi_model as sm


def cuts_sep(net, G):
    """Number of single-link cuts that still separate at least one DC pair."""
    pairs = list(itertools.combinations(net.dc, 2))
    count = 0
    for e in list(G.edges()):
        G.remove_edge(*e)
        comp = sm._comp(G)
        if any(comp[a] != comp[b] for a, b in pairs):
            count += 1
        G.add_edge(*e)
    return count


def worst_cut_demand_lost(net, G, pairs=None):
    """Fraction of total gravity demand lost in the single WORST cut (not the
    average over cuts, which Eqs. 4-5 computed)."""
    pairs = pairs or net.demand_pairs(G)
    tot = sum(w for _, _, w in pairs)
    worst = 0.0
    for e in list(G.edges(data=True)):
        u, v, d = e
        G.remove_edge(u, v)
        comp = sm._comp(G)
        lost = sum(w for a, b, w in pairs if comp[a] != comp[b])
        worst = max(worst, lost / tot)
        G.add_edge(u, v, **d)
    return worst


def lambda2(G):
    return nx.algebraic_connectivity(G, weight=None)


def lambda2_greedy(net, B):
    """T3: cost-aware algebraic-connectivity greedy (Alenazi et al. 2014),
    added here because it is absent from the submitted code."""
    G = net.G.copy()
    left = B
    added = []
    cand = net.candidates()
    while True:
        pool = [(a, b, c) for a, b, c in cand if c <= left and (a, b) not in added]
        if not pool:
            break
        base = lambda2(G)
        best, bg = None, 0.0
        for a, b, c in pool:
            H = G.copy()
            net.add_corridor(H, a, b)
            g = (lambda2(H) - base) / c
            if g > bg + 1e-12:
                bg, best = g, (a, b, c)
        if not best:
            break
        net.add_corridor(G, best[0], best[1])
        left -= best[2]
        added.append(best[:2])
    return G, added


def exact_min_cost_general(net, J_target, budget, kmax=4):
    """T*: best J found by exhaustive search over up to kmax candidate links
    whose total cost fits the budget (extends the submitted exact_min_cost,
    which only tested a pass/fail predicate, to optimize J directly, and
    raises kmax from 3 to 4 per the feedback)."""
    cand = sorted(net.candidates(), key=lambda x: x[2])  # full candidate pool (budget filter below keeps this tractable)
    best_J, best_set = J_target(net.G), ()
    for k in range(1, kmax + 1):
        for S in itertools.combinations(cand, k):
            c = sum(x[2] for x in S)
            if c > budget:
                continue
            G = net.G.copy()
            for a, b, _ in S:
                net.add_corridor(G, a, b)
            Jv = J_target(G)
            if Jv > best_J:
                best_J, best_set = Jv, S
    return best_J, best_set


def isolation_stats(net, G):
    """For each single-link cut: cities (other than DC cities) that lose ALL
    paths to every DC site. Returns (max cities isolated, max population at
    risk, in millions) over all single cuts -- Table 10 / Point 28."""
    worst_cities, worst_pop = 0, 0.0
    for e in list(G.edges()):
        G.remove_edge(*e)
        comp = sm._comp(G)
        isolated = set()
        pop = 0.0
        for n in G.nodes():
            city = net.city_of[n]
            if city in sm.DC_CITIES:
                continue
            if not any(comp.get(n) == comp.get(dc) for dc in net.dc):
                isolated.add(city)
                pop += net.pop[n]
        worst_cities = max(worst_cities, len(isolated))
        worst_pop = max(worst_pop, pop)
        G.add_edge(*e)
    return worst_cities, worst_pop / 1e6


if __name__ == "__main__":
    net = sm.Net(sm.CITY.keys())
    C0 = net.total_cost()
    print(f"C0 = {C0:.1f}")

    print("\n=== Point 2: fixed survivability metrics, beta=20% ===")
    B20 = 0.20 * C0
    G0 = net.G
    G_dcu, added_dcu = sm.greedy(net, B20, sm.objective("DCU", net))
    print("T0 Original: cuts_sep =", cuts_sep(net, G0.copy()),
          " worst_cut_demand_lost = %.4f" % worst_cut_demand_lost(net, G0.copy()))
    print("T1 BRA-DCU : cuts_sep =", cuts_sep(net, G_dcu.copy()),
          " worst_cut_demand_lost = %.4f" % worst_cut_demand_lost(net, G_dcu.copy()))

    print("\n=== Point 3: T3 (lambda2 greedy), beta=20% ===")
    G_t3, added_t3 = lambda2_greedy(net, B20)
    print("added:", added_t3, " S_DC=%.4f S_U=%.4f" % (sm.S_DC(net, G_t3), sm.S_U(net, G_t3)),
          " cuts_sep=", cuts_sep(net, G_t3.copy()))

    print("\n=== Point 3/19: T* exhaustive to 4 links, beta=20% ===")
    J_dcu = sm.objective("DCU", net)
    bestJ, bestset = exact_min_cost_general(net, J_dcu, B20, kmax=4)
    print("best J =", bestJ, " links =", [(a, b) for a, b, _ in bestset])

    print("\n=== Point 26: budget sweep 10/20/30% (fixed metric) ===")
    for beta in (0.10, 0.20, 0.30):
        B = beta * C0
        G, added = sm.greedy(net, B, sm.objective("DCU", net))
        print(f"beta={int(beta*100)}%: cuts_sep={cuts_sep(net, G.copy())}  "
              f"worst_cut_lost={worst_cut_demand_lost(net, G.copy()):.4f}  added={added}")

    print("\n=== Point 28: isolation stats, beta=20% ===")
    c0, p0 = isolation_stats(net, G0.copy())
    c1, p1 = isolation_stats(net, G_dcu.copy())
    print(f"T0 Original: {c0} cities isolated by worst cut, {p0:.2f}M population at risk")
    print(f"T1 BRA-DCU : {c1} cities isolated by worst cut, {p1:.2f}M population at risk")
