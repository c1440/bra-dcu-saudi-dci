import statistics, json
import saudi_model as sm

net = sm.Net(sm.CITY.keys())
B = 0.20 * net.total_cost()
print("C0 =", net.total_cost(), " B20 =", B)

def row(G, added=None):
    return dict(S_DC=round(sm.S_DC(net, G), 4), S_U=round(sm.S_U(net, G), 4),
                bridges=len(list(__import__("networkx").bridges(G))),
                added=added)

G0 = net.G
rows = {"T0": row(G0)}
for name in ("DC", "U", "DCU", "R"):
    J = sm.objective(name, net)
    G, added = sm.greedy(net, B, J)
    rows[name] = row(G, added)

rand = []
import networkx as nx
for s in range(30):
    Gr = sm.random_aug(net, B, s)
    rand.append((sm.S_DC(net, Gr), sm.S_U(net, Gr), len(list(nx.bridges(Gr)))))
rows["T2_random_mean"] = dict(S_DC=round(statistics.mean(r[0] for r in rand), 4),
                                S_U=round(statistics.mean(r[1] for r in rand), 4),
                                bridges=round(statistics.mean(r[2] for r in rand), 2))

print(json.dumps(rows, indent=2))
json.dump(rows, open("verify_table6.json", "w"), indent=2)
