"""Extended Saudi DCI model (professor feedback, 4 Nov 2026).

* 19 cities; Riyadh, Jeddah and Dammam are each three nodes in a ring (one data center site + two landing sites).
* Population (2022 census) weights users: gravity demand T_uv ~ P_u * P_v between nodes of different cities.
* Cost c = F + L_road * alpha. Inter-city: alpha = 1 + rho (kappa - 1). Intra-city: alpha = urban factor 1.72
  (FBA & Cartesian 2025: urban $20.38 vs extremely rural $11.88 per ft underground).
* Delay = propagation along the shortest path by length, 200 km per ms.
"""
import itertools, math, random, statistics
import networkx as nx

# ---------------- cities ----------------
CITY = {  # lat, lon, population (2022 census), rocky share
 "Riyadh":   (24.7136, 46.6753, 6924566, 0.05), "Jeddah": (21.4858, 39.1925, 3712917, 0.30),
 "Dammam":   (26.4207, 50.0888, 1386166 + 409549, 0.05),  # Dammam + Khobar metro
 "Makkah":   (21.3891, 39.8579, 2385509, 0.30), "NEOM": (27.55, 35.55, 39543, 0.60),  # proxy: Duba
 "Madinah":  (24.5247, 39.5692, 1411599, 0.30), "Buraidah": (26.3260, 43.9750, 571169, 0.05),
 "Tabuk":    (28.3835, 36.5662, 594350, 0.60), "Taif": (21.2703, 40.4158, 563282, 0.60),
 "Abha":     (18.2164, 42.5053, 334290 + 535065, 0.60),  # Abha + Khamis Mushait
 "Hofuf":    (25.3833, 49.5858, 729606, 0.05),
 "Hail":     (27.5114, 41.7208, 448623, 0.30), "Jazan": (16.8892, 42.5511, 173919, 0.30),
 "Najran":   (17.5656, 44.2289, 381431, 0.30), "Sakaka": (29.9697, 40.2064, 204174, 0.05),
 "Arar":     (30.9753, 41.0381, 199247, 0.05), "Kharj": (24.1556, 47.3120, 295462, 0.05),
 "Jubail":   (27.0046, 49.6460, 474679, 0.05), "Yanbu": (24.0895, 38.0618, 331916, 0.30),
}
BASE11 = ["Riyadh", "Jeddah", "Dammam", "Makkah", "NEOM", "Madinah", "Buraidah", "Tabuk", "Taif", "Abha", "Hofuf"]
NEW8 = ["Hail", "Jazan", "Najran", "Sakaka", "Arar", "Kharj", "Jubail", "Yanbu"]
DC_CITIES = ["Riyadh", "Jeddah", "Dammam", "Makkah", "NEOM"]
MULTI = ["Riyadh", "Jeddah", "Dammam"]

# ---------------- OSRM road distances (km), OpenStreetMap, fetched 3-4 Nov 2026 ----------------
_B = [  # base 11 x 11, metres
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
# new city -> base 11 (same order as BASE11)
_NB = {
 "Hail":   [624615.8, 834392.3, 1022059.1, 867283.7, 893563.8, 420068.4, 277896.5, 676739.3, 947676.3, 1506016.5, 937306.3],
 "Jazan":  [1142334.5, 717960.8, 1548660.3, 708375, 1537955.3, 1123861.3, 1484985.3, 1702164.5, 718193.3, 199666.3, 1463907.4],
 "Najran": [943690.1, 926456.1, 1343942.5, 879077.4, 1746450.5, 1332356.5, 1290232.3, 1910659.8, 794379.1, 250746.6, 1259189.6],
 "Sakaka": [982943.4, 1221378.5, 1196651.5, 1254269.9, 691209.9, 807054.6, 636224.1, 474385.3, 1334662.5, 1893002.6, 1295633.9],
 "Arar":   [1056088.5, 1374620.5, 1040699.1, 1407511.9, 840157.4, 960296.6, 789466.1, 623332.9, 1487904.5, 1993991.6, 1127445.3],
 "Kharj":  [94091, 1028597.5, 460259.4, 949418.3, 1644355.1, 931354.5, 440633.2, 1443879.3, 869624.3, 974843.3, 359024.6],
 "Jubail": [456234.9, 1399505, 85066.6, 1320325.8, 1812918.3, 1280115.4, 789394, 1596093.8, 1240531.8, 1394968.5, 220903.7],
 "Yanbu":  [1056285.9, 337772.1, 1453729.3, 393329.4, 493787.6, 240807.9, 729452.1, 657996.8, 473722, 1009396.3, 1368976.4]}
# new city -> new cities (order NEW8 without itself)
_NN = {
 "Hail":   dict(zip(["Jazan", "Najran", "Sakaka", "Arar", "Kharj", "Jubail", "Yanbu"], [1528303, 1567440.9, 394383.4, 545145.1, 720477.9, 1068481.8, 663135.4])),
 "Jazan":  dict(zip(["Najran", "Sakaka", "Arar", "Kharj", "Jubail", "Yanbu"], [330859.1, 1933028.9, 2083790.6, 1186485, 1595083, 1045938.4])),
 "Najran": dict(zip(["Jazan", "Sakaka", "Arar", "Kharj", "Jubail", "Yanbu"], [330383.7, 1928477.6, 1997928.5, 911165.9, 1390365.3, 1254433.6])),
 "Sakaka": dict(zip(["Jazan", "Najran", "Arar", "Kharj", "Jubail", "Yanbu"], [1915289.3, 1925768.5, 164601, 1078805.5, 1137608.1, 1050121.6])),
 "Arar":   dict(zip(["Jazan", "Najran", "Sakaka", "Kharj", "Jubail", "Yanbu"], [2068531.3, 1998913.6, 163917.8, 1151950.6, 981655.8, 1203363.6])),
 "Kharj":  dict(zip(["Jazan", "Najran", "Sakaka", "Arar", "Jubail", "Yanbu"], [1171836, 900067.2, 1078878.5, 1148329.3, 506682.1, 1152338.3])),
 "Jubail": dict(zip(["Jazan", "Najran", "Sakaka", "Arar", "Kharj", "Yanbu"], [1591961.1, 1396156.9, 1136678.5, 978052.8, 509286.8, 1501099.1]))}
def road_km(a, b):
    if a == b: return 0.0
    if a in BASE11 and b in BASE11:
        i, j = BASE11.index(a), BASE11.index(b); return (_B[i][j] + _B[j][i]) / 2000
    if a in NEW8 and b in BASE11: return _NB[a][BASE11.index(b)] / 1000
    if b in NEW8 and a in BASE11: return _NB[b][BASE11.index(a)] / 1000
    vals = [d[k] for d, k in ((_NN.get(a, {}), b), (_NN.get(b, {}), a)) if k in d]
    return statistics.mean(vals) / 1000

EXISTING_BASE = [("Riyadh", "Dammam"), ("Riyadh", "Jeddah"), ("Jeddah", "Makkah"), ("Jeddah", "Madinah"), ("Madinah", "Tabuk"),
                 ("Tabuk", "NEOM"), ("Riyadh", "Buraidah"), ("Buraidah", "Madinah"), ("Makkah", "Taif"), ("Taif", "Abha"),
                 ("Dammam", "Hofuf"), ("Hofuf", "Riyadh")]
EXISTING_NEW = [("Buraidah", "Hail"), ("Hail", "Sakaka"), ("Sakaka", "Arar"), ("Abha", "Jazan"), ("Abha", "Najran"),
                ("Riyadh", "Kharj"), ("Dammam", "Jubail"), ("Madinah", "Yanbu"), ("Jeddah", "Yanbu")]

KAPPA, F, URBAN = 1.4, 50.0, 1.30

def hav(p, q):
    (a1, o1), (a2, o2) = p, q; R = 6371
    a1, a2, dl, da = map(math.radians, (a1, a2, o2 - o1, a2 - a1))
    return 2 * R * math.asin(math.sqrt(math.sin(da / 2) ** 2 + math.cos(a1) * math.cos(a2) * math.sin(dl / 2) ** 2))

class Net:
    """A network instance: cities, whether big cities are split, and the graph with attributes."""
    def __init__(self, cities, multi=True, kappa=KAPPA, F_=F):
        self.cities, self.multi, self.kappa, self.F = list(cities), multi, kappa, F_
        self.G = nx.Graph(); self.city_of = {}; self.pop = {}; self.pos = {}
        for c in self.cities:
            la, lo, P, _ = CITY[c]
            if multi and c in MULTI:
                offs = {"DC": (0, 0), "A": (0.10, 0.12), "B": (-0.10, -0.12)}
                for s, (dla, dlo) in offs.items():
                    n = f"{c}-{s}"; self._add(n, c, P / 3, (la + dla, lo + dlo))
                for u, v in (("DC", "A"), ("A", "B"), ("B", "DC")):
                    a, b = f"{c}-{u}", f"{c}-{v}"; L = 1.3 * hav(self.pos[a], self.pos[b])
                    self.G.add_edge(a, b, L=L, cost=self.F + L * URBAN, intra=True)
            else:
                self._add(c, c, P, (la, lo))
        self.dc = [self.node(c) if not (multi and c in MULTI) else f"{c}-DC" for c in DC_CITIES if c in self.cities]
        for a, b in EXISTING_BASE + EXISTING_NEW:
            if a in self.cities and b in self.cities: self.add_corridor(self.G, a, b)
    def _add(self, n, c, P, p):
        self.G.add_node(n); self.city_of[n] = c; self.pop[n] = P; self.pos[n] = p
    def node(self, c, toward=None):
        """Landing node of city c for a corridor toward city `toward` (A = north/east side, B = south/west side)."""
        if not (self.multi and c in MULTI): return c
        la, lo = CITY[c][:2]; tla, tlo = CITY[toward][:2]
        if c == "Riyadh": side = "A" if tlo > lo else "B"
        else: side = "A" if tla > la else "B"
        return f"{c}-{side}"
    def ccost(self, a, b):
        L = road_km(a, b); rho = (CITY[a][3] + CITY[b][3]) / 2
        return L, self.F + L * (1 + rho * (self.kappa - 1))
    def add_corridor(self, G, a, b):
        L, c = self.ccost(a, b); G.add_edge(self.node(a, b), self.node(b, a), L=L, cost=c, intra=False, city_pair=(a, b))
    def candidates(self):
        cmax = max(d["cost"] for _, _, d in self.G.edges(data=True) if not d["intra"])
        have = {frozenset(d["city_pair"]) for _, _, d in self.G.edges(data=True) if not d["intra"]}
        out = []
        for a, b in itertools.combinations(self.cities, 2):
            if frozenset((a, b)) in have: continue
            L, c = self.ccost(a, b)
            if c <= cmax: out.append((a, b, c))
        return out
    def total_cost(self):
        return sum(d["cost"] for _, _, d in self.G.edges(data=True) if not d["intra"])
    def demand_pairs(self, G=None):
        G = G or self.G
        ns = list(G.nodes())
        return [(u, v, self.pop[u] * self.pop[v]) for u, v in itertools.combinations(ns, 2) if self.city_of[u] != self.city_of[v]]

# ---------------- metrics ----------------
def R(G):
    H = G.copy(); N = G.number_of_nodes(); t = 0
    for _ in range(N - 1):
        v = max(sorted(H.degree), key=lambda x: x[1])[0]; H.remove_node(v)
        t += len(max(nx.connected_components(H), key=len)) / N
    return t / N
def _comp(G):
    m = {}
    for i, cc in enumerate(nx.connected_components(G)):
        for n in cc: m[n] = i
    return m
def S_DC(net, G):
    pairs = list(itertools.combinations(net.dc, 2)); vals = []
    for e in list(G.edges(data=True)):
        u, v, d = e; G.remove_edge(u, v); m = _comp(G)
        vals.append(sum(m[a] == m[b] for a, b in pairs) / len(pairs)); G.add_edge(u, v, **d)
    return statistics.mean(vals)
def S_U(net, G, pairs=None):
    pairs = pairs or net.demand_pairs(G); tot = sum(w for _, _, w in pairs); vals = []
    for e in list(G.edges(data=True)):
        u, v, d = e; G.remove_edge(u, v); m = _comp(G)
        vals.append(sum(w for a, b, w in pairs if m[a] == m[b]) / tot); G.add_edge(u, v, **d)
    return statistics.mean(vals)
def delays(net, G, removed_nodes=()):
    """Population-weighted mean delay (ms) for the Kingdom and for the three main DC cities; share of demand served."""
    H = G.copy(); H.remove_nodes_from(removed_nodes)
    dist = dict(nx.all_pairs_dijkstra_path_length(H, weight="L"))
    def agg(pairs):
        tot = sum(w for _, _, w in pairs); ok = [(dist[a][b], w) for a, b, w in pairs if a in dist and b in dist[a]]
        served = sum(w for _, w in ok) / tot if tot else 0
        return (sum(d * w for d, w in ok) / sum(w for _, w in ok) / 200.0 if ok else float("nan")), served
    allp = [(u, v, w) for u, v, w in net.demand_pairs(G) if u in H and v in H]
    big = [f"{c}-DC" if net.multi else c for c in MULTI]
    tri = [(a, b, net.pop[a] * net.pop[b]) for a, b in itertools.combinations(big, 2) if a in H and b in H]
    dk, sk = agg(allp); d3, s3 = agg(tri)
    return {"D_K": dk, "served_K": sk, "D_3": d3, "served_3": s3}
def single_cut_delay(net, G):
    """Delay over every single-link cut: mean and worst Kingdom delay, worst 3-city delay, mean demand lost."""
    out = []
    for u, v, d in list(G.edges(data=True)):
        G.remove_edge(u, v); r = delays(net, G); G.add_edge(u, v, **d); out.append(r)
    return {"D_K_mean": statistics.mean(r["D_K"] for r in out), "D_K_worst": max(r["D_K"] for r in out),
            "D_3_worst": max(r["D_3"] for r in out if r["D_3"] == r["D_3"]),
            "lost_mean": 1 - statistics.mean(r["served_K"] for r in out), "lost_worst": 1 - min(r["served_K"] for r in out),
            "tri_cut": sum(r["served_3"] < 1 for r in out)}
def attack_delay(net, G, k):
    H = G.copy(); removed = []
    for _ in range(k):
        v = max(sorted(H.degree), key=lambda x: x[1])[0]; H.remove_node(v); removed.append(v)
    r = delays(net, G, removed); r["removed"] = removed; return r

# ---------------- design algorithms ----------------
def objective(name, net, w=0.25):
    if name == "DC":  return lambda G: S_DC(net, G) + w * R(G)
    if name == "U":   return lambda G: S_U(net, G) + w * R(G)
    if name == "DCU": return lambda G: 0.5 * S_DC(net, G) + 0.5 * S_U(net, G) + w * R(G)
    if name == "R":   return R
def greedy(net, B, J):
    G = net.G.copy(); left = B; added = []; cand = net.candidates()
    while True:
        pool = [(a, b, c) for a, b, c in cand if c <= left and (a, b) not in added]
        if not pool: break
        base = J(G); best, bg = None, 0
        for a, b, c in pool:
            H = G.copy(); net.add_corridor(H, a, b); g = (J(H) - base) / c
            if g > bg + 1e-12: bg, best = g, (a, b, c)
        if not best: break
        net.add_corridor(G, best[0], best[1]); left -= best[2]; added.append(best[:2])
    return G, added
def random_aug(net, B, seed):
    rng = random.Random(seed); G = net.G.copy(); left = B; cand = net.candidates(); added = set()
    while True:
        pool = [(a, b, c) for a, b, c in cand if c <= left and (a, b) not in added]
        if not pool: break
        a, b, c = rng.choice(pool); net.add_corridor(G, a, b); left -= c; added.add((a, b))
    return G
def exact_min_cost(net, test, kmax=3, cap=None):
    """Cheapest set of candidate links (size <= kmax) for which test(G) holds."""
    cand = sorted(net.candidates(), key=lambda x: x[2]); best = None
    for k in range(1, kmax + 1):
        for S in itertools.combinations(cand, k):
            c = sum(x[2] for x in S)
            if (best and c >= best[0]) or (cap and c > cap): continue
            G = net.G.copy()
            for a, b, _ in S: net.add_corridor(G, a, b)
            if test(G): best = (c, [(a, b) for a, b, _ in S])
    return best
