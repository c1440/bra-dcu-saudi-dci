import costmodel as cm, networkx as nx, itertools
HAIL = {"Riyadh":624.6,"Jeddah":834.4,"Dammam":1022.1,"Makkah":867.3,"NEOM":893.6,"Madinah":420.1,
        "Buraidah":277.9,"Tabuk":676.7,"Taif":947.7,"Abha":1506.0,"Hofuf":937.3}
orig_road = cm.road_km
def road_km(u, v):
    if u == "Hail": return HAIL[v]
    if v == "Hail": return HAIL[u]
    return orig_road(u, v)
cm.road_km = road_km
cm.ROCK["Hail"] = 0.3; cm.COORD["Hail"] = (27.5114, 41.7208)
BASE_EDGES = list(cm.EDGES); BASE_CITIES = list(cm.CITIES)
def setup(extra, with_hail=True):
    cm.CITIES = BASE_CITIES + (["Hail"] if with_hail else [])
    cm.EDGES = BASE_EDGES + extra
    G = nx.Graph(); G.add_nodes_from(cm.CITIES); G.add_edges_from(cm.EDGES); cm.G0 = G
    return G
def min_budget(k=1.4, F=50):
    for B in range(0, 3001, 10):
        H, a = cm.greedy(B, cm.J, k, F)
        if cm.SDC(H) >= 0.9999: return B, a, H
    return None, None, None
scen = {"Base (no Hail)": ([], False),
        "A: Hail on Buraidah-Hail, Hail-Madinah, Hail-Tabuk": ([("Buraidah","Hail"),("Hail","Madinah"),("Hail","Tabuk")], True),
        "B: Hail on Buraidah-Hail, Hail-Tabuk": ([("Buraidah","Hail"),("Hail","Tabuk")], True),
        "C: Hail spur from Buraidah": ([("Buraidah","Hail")], True)}
for name, (extra, wh) in scen.items():
    G = setup(extra, wh)
    br = [tuple(b) for b in nx.bridges(G)]
    added_cost = sum(cm.cost(u, v) for u, v in extra)
    B, a, H = min_budget()
    print(f"\n{name}\n  nodes {G.number_of_nodes()} links {G.number_of_edges()}  new corridor cost {added_cost:.0f}  road km {sum(road_km(u,v) for u,v in extra):.0f}")
    print(f"  bridges {len(br)}: {br}\n  R {cm.R(G):.3f}  S_DC {cm.SDC(G):.3f}")
    print(f"  min extra budget for S_DC=1: {B}  links {[f'{u}-{v} {cm.cost(u,v):.0f}' for u,v in a]}  total incl. corridors {B+added_cost:.0f}")
    for u,v in extra: print(f"   corridor {u}-{v}: road {road_km(u,v):.0f} km, cost {cm.cost(u,v):.0f}")
