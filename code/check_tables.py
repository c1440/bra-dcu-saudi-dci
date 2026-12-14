import time, statistics, json
import numpy as np
import saudi_model as sm, fixed_metrics as fm, eval_core as ec
net = sm.Net(sm.CITY.keys())
t0=time.time()
D, B, C0 = ec.all_designs(net)
print("C0",C0,"B",B,"alltime",time.time()-t0)
for k,v in D.items():
    if k=="T2": continue
    G=v["G"]; cost=sum(c for a,b,c in net.candidates() if (a,b) in set(v["added"]))
    print(k, v["added"], "cost %.1f -> SAR %.0fM"%(cost, cost*ec.SAR_PER_UNIT))
    print("  SDC %.3f SU %.3f cuts %d worst %.3f"%(sm.S_DC(net,G),sm.S_U(net,G),fm.cuts_sep(net,G.copy()),fm.worst_cut_demand_lost(net,G.copy())))
    print("  R deg %.3f betw %.3f | sep deg %d betw %d | pdr<50 deg %d"%(ec.R_index(G,"degree"),ec.R_index(G,"betweenness"),ec.attacks_until(net,G,"degree","sep"),ec.attacks_until(net,G,"betweenness","sep"),ec.attacks_until(net,G,"degree","pdr")))
    od=ec.order_attack(G,"degree")
    print("  served after 1/2 deg attack %.3f %.3f"%(ec.served(net,G,od[:1]),ec.served(net,G,od[:2])), "removed",od[:2])
    d=sm.delays(net,G); sc=sm.single_cut_delay(net,G)
    print("  D_K %.2f worst %.2f D_3 %.2f worst %.2f"%(d["D_K"],sc["D_K_worst"],d["D_3"],sc["D_3_worst"]))
    print("  resp",ec.response_times(net,G),"iso",ec.isolation_union(net,G),"pairs",ec.city_pairs_disconnectable(net,G))
