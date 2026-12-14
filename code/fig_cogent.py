"""Figure 3: Cogent backbone with bridges and articulation points. Run: python3 fig_cogent.py"""
import networkx as nx, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, collections
D="data/"; F="../figures/"
plt.rcParams.update({"font.family":"serif","font.size":9})
def load(n):
    G=nx.Graph(nx.read_graphml(D+n+".graphml")); G.remove_edges_from(nx.selfloop_edges(G)); return G
C=load("Cogentco"); E=load("Geant2012")
# Fig 1: Cogentco layout, bridges + articulation points highlighted
pos={n:(float(a["x"]),-float(a["y"])) for n,a in C.nodes(data=True)}
br=set(map(frozenset,nx.bridges(C))); ap=set(nx.articulation_points(C))
fig,ax=plt.subplots(figsize=(7,3.6))
nx.draw_networkx_edges(C,pos,edgelist=[e for e in C.edges() if frozenset(e) not in br],edge_color="#9aa4ad",width=0.7,ax=ax)
nx.draw_networkx_edges(C,pos,edgelist=[tuple(e) for e in br],edge_color="#c0392b",width=1.6,ax=ax)
nx.draw_networkx_nodes(C,pos,nodelist=[n for n in C if n not in ap],node_size=9,node_color="#2c3e50",ax=ax)
nx.draw_networkx_nodes(C,pos,nodelist=list(ap),node_size=22,node_color="#e67e22",ax=ax)
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([],[],color="#c0392b",lw=1.6,label=f"Bridge link ({len(br)})"),
  Line2D([],[],marker="o",ls="",color="#e67e22",label=f"Articulation PoP ({len(ap)})"),
  Line2D([],[],marker="o",ls="",color="#2c3e50",ms=4,label="Other PoP")],loc="upper center",bbox_to_anchor=(0.5,0.02),ncol=3,frameon=False,fontsize=8)
ax.axis("off"); fig.tight_layout(); fig.savefig(F+"cogent_bridges.pdf"); pass
print("ok")
