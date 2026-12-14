"""Saudi DCI model with a terrain-aware construction cost.

c(u,v) = F + L_road(u,v) * alpha(u,v)
  L_road : driving distance from OpenStreetMap (OSRM table service, mean of both directions)
  alpha  : 1 + rho(u,v) * (kappa - 1), rho = rocky share of the route,
           kappa = rocky / soft-earth underground cost (FBA/Cartesian 2025: $22.00 vs $15.73 per ft = 1.40)
  F      : fixed cost per new link (terminal equipment, splicing), in flat-km equivalents
Fixed + per-distance form follows the ResiliNets topology cost model C = fc + delta*d.
"""
import itertools, random, statistics, math, json, sys
import networkx as nx

CITIES = ["Riyadh", "Jeddah", "Dammam", "Makkah", "NEOM", "Madinah", "Buraidah", "Tabuk", "Taif", "Abha", "Hofuf"]
COORD = {"Riyadh": (24.7136, 46.6753), "Jeddah": (21.4858, 39.1925), "Dammam": (26.4207, 50.0888),
         "Makkah": (21.3891, 39.8579), "NEOM": (27.55, 35.55), "Madinah": (24.5247, 39.5692),
         "Buraidah": (26.3260, 43.9750), "Tabuk": (28.3835, 36.5662), "Taif": (21.2703, 40.4158),
         "Abha": (18.2164, 42.5053), "Hofuf": (25.3833, 49.5858)}
# OSRM driving distances in metres, rows/cols in CITIES order (fetched 2026-11-03)
OSRM = [
 [0, 947988.4, 409548.7, 869181.6, 1550705.3, 836277.3, 346462.8, 1349419.3, 787680.5, 945580.5, 326317.8],
 [945035.4, 0, 1352835.6, 83560.2, 829255.1, 413215.8, 902921.6, 994062.5, 165424.4, 680883.3, 1269604.8],
 [411904.8, 1354807.5, 0, 1276000.6, 1949032.8, 1234604.8, 744790.3, 1747746.8, 1194499.5, 1352399.5, 151198],
 [866681.2, 88453, 1274481.4, 0, 881147.1, 445109, 934814.8, 1045954.4, 83371.6, 678031.5, 1191250.5],
 [1547760.6, 830176.7, 1944938, 884809.4, 0, 730584.3, 1218504.4, 219233.3, 964348.9, 1502632.1, 1861707.3],
 [837689.8, 413738.6, 1234867.3, 445705.4, 733815.7, 0, 510537.8, 681786.3, 525244.9, 1086194, 1151636.3],
 [347116.4, 905279.9, 744293.9, 937246.8, 1225357.1, 510929.1, 0, 1004503.8, 750621.2, 1286780.8, 661063],
 [1350886.9, 995971.4, 1748064.3, 1050604, 219951.9, 683762.1, 1003849.5, 0, 1130143.5, 1668426.8, 1664833.4],
 [787878.2, 167958.3, 1195678.4, 84313.3, 960652.4, 524614.3, 751912.4, 1125459.6, 0, 533313.9, 1112447.5],
 [944464.4, 681997.4, 1352264.6, 629616.8, 1502606.1, 1086566.8, 1288581.8, 1667413.5, 545558.4, 0, 1269033.8],
 [327445.5, 1270348.1, 146856.3, 1191541.3, 1864573.4, 1150145.4, 660330.9, 1663287.5, 1110040.1, 1267940.1, 0]]
IDX = {c: i for i, c in enumerate(CITIES)}
def road_km(u, v): return (OSRM[IDX[u]][IDX[v]] + OSRM[IDX[v]][IDX[u]]) / 2000
# Rocky share of terrain around each city: Sarawat/Hejaz mountains, western plain, central/eastern plain
ROCK = {"Taif": 0.6, "Abha": 0.6, "Tabuk": 0.6, "NEOM": 0.6,
        "Jeddah": 0.3, "Makkah": 0.3, "Madinah": 0.3,
        "Riyadh": 0.05, "Buraidah": 0.05, "Dammam": 0.05, "Hofuf": 0.05}
def rho(u, v): return (ROCK[u] + ROCK[v]) / 2
DC = {"Riyadh", "Jeddah", "Dammam", "Makkah", "NEOM"}
EDGES = [("Riyadh", "Dammam"), ("Riyadh", "Jeddah"), ("Jeddah", "Makkah"), ("Jeddah", "Madinah"),
         ("Madinah", "Tabuk"), ("Tabuk", "NEOM"), ("Riyadh", "Buraidah"), ("Buraidah", "Madinah"),
         ("Makkah", "Taif"), ("Taif", "Abha"), ("Dammam", "Hofuf"), ("Hofuf", "Riyadh")]
G0 = nx.Graph(); G0.add_nodes_from(CITIES); G0.add_edges_from(EDGES)
PAIRS = list(itertools.combinations(sorted(DC), 2))

def cost(u, v, kappa=1.4, F=50.0): return F + road_km(u, v) * (1 + rho(u, v) * (kappa - 1))
def R(G):
    H = G.copy(); N = G.number_of_nodes(); t = 0
    for _ in range(N - 1):
        v = max(sorted(H.degree), key=lambda x: x[1])[0]; H.remove_node(v)
        t += len(max(nx.connected_components(H), key=len)) / N
    return t / N
def SDC(G):
    vals = []
    for e in list(G.edges()):
        G.remove_edge(*e); vals.append(sum(nx.has_path(G, a, b) for a, b in PAIRS) / len(PAIRS)); G.add_edge(*e)
    return statistics.mean(vals)
W_R = 0.25  # R kept secondary: it can drop when a link is added
def J(G): return SDC(G) + W_R * R(G)

def candidates(kappa, F):
    cmax = max(cost(u, v, kappa, F) for u, v in EDGES)
    return [(u, v) for u, v in itertools.combinations(CITIES, 2) if not G0.has_edge(u, v) and cost(u, v, kappa, F) <= cmax]
def greedy(B, score, kappa, F):
    H = G0.copy(); left = B; added = []; cand = candidates(kappa, F)
    while True:
        pool = [e for e in cand if cost(*e, kappa, F) <= left and not H.has_edge(*e)]
        if not pool: break
        base = score(H); best, bg = None, 0
        for e in pool:
            H.add_edge(*e); g = (score(H) - base) / cost(*e, kappa, F); H.remove_edge(*e)
            if g > bg + 1e-12: bg, best = g, e
        if not best: break
        H.add_edge(*best); left -= cost(*best, kappa, F); added.append(best)
    return H, added
def random_aug(B, seed, kappa, F):
    rng = random.Random(seed); H = G0.copy(); left = B; cand = candidates(kappa, F)
    while True:
        pool = [e for e in cand if cost(*e, kappa, F) <= left and not H.has_edge(*e)]
        if not pool: break
        e = rng.choice(pool); H.add_edge(*e); left -= cost(*e, kappa, F)
    return H
def total_cost(kappa, F): return sum(cost(u, v, kappa, F) for u, v in EDGES)
def nb(G): return len(list(nx.bridges(G)))

if __name__ == "__main__":
    out = {"edges": {f"{u}-{v}": {"gc_km": None, "road_km": round(road_km(u, v)), "rho": rho(u, v),
                                  "cost": round(cost(u, v))} for u, v in EDGES}}
    out["total_cost_base"] = round(total_cost(1.4, 50)); out["total_road_km"] = round(sum(road_km(*e) for e in EDGES))
    out["R0"] = round(R(G0), 3); out["S0"] = round(SDC(G0), 3)
    for beta in (0.10, 0.20, 0.30):
        k, F = 1.4, 50; B = beta * total_cost(k, F)
        H1, a1 = greedy(B, J, k, F); H2, a2 = greedy(B, R, k, F)
        rs = [random_aug(B, s, k, F) for s in range(50)]
        out[f"base_b{int(beta*100)}"] = {
            "B": round(B),
            "BRA_DC": {"added": [f"{u}-{v} ({round(cost(u,v,k,F))})" for u, v in a1], "R": round(R(H1), 3), "S": round(SDC(H1), 3), "bridges": nb(H1)},
            "BRA_R": {"added": [f"{u}-{v} ({round(cost(u,v,k,F))})" for u, v in a2], "R": round(R(H2), 3), "S": round(SDC(H2), 3), "bridges": nb(H2)},
            "Random": {"R": round(statistics.mean(R(x) for x in rs), 3), "S": round(statistics.mean(SDC(x) for x in rs), 3),
                       "S_sd": round(statistics.stdev(SDC(x) for x in rs), 3), "bridges": round(statistics.mean(nb(x) for x in rs), 1)}}
    sens = []
    for k in (1.0, 1.4, 1.8):
        for F in (0, 50, 100):
            B = 0.20 * total_cost(k, F); H, a = greedy(B, J, k, F)
            rs = [random_aug(B, s, k, F) for s in range(50)]
            sens.append({"kappa": k, "F": F, "added": [f"{u}-{v}" for u, v in a], "S": round(SDC(H), 3), "R": round(R(H), 3),
                         "rand_S": round(statistics.mean(SDC(x) for x in rs), 3)})
    out["sensitivity_b20"] = sens
    json.dump(out, open("/home/claude/proposal/saudi/results_terrain.json", "w"), indent=1)
    print(json.dumps(out, indent=1))
