"""Builds the LaTeX table bodies of the paper from the JSON outputs of the code (no hand-typed numbers)."""
import json, sys, itertools
sys.path.insert(0, "/home/claude/proj/code")
import saudi_model as sm, fixed_metrics as fm, eval_core as ec
U = ec.SAR_PER_UNIT
T = json.load(open("/home/claude/proj/code/tables_data.json"))
RV = json.load(open("/home/claude/proj/code/results_revision.json"))
pc = lambda x, d=1: f"{100*x:.{d}f}\\%"
nm = lambda s: s.replace("-", "--")
rows = [("T0", "T0 Original"), ("J_DC", "Ablation: data centers only"), ("J_U", "Ablation: users only"),
        ("J_R", "Ablation: $R$ only"), ("T2", "T2 Random (mean of 30)"), ("T3", "T3 $\\lambda_2$ greedy"),
        ("T1", "\\textbf{T1 BRA-DCU}"), ("Tstar", "T$^\\ast$ exhaustive")]
def links(k):
    d = T[k]
    if k == "T0": return "none"
    if k == "T2": return "random, same budget"
    return ", ".join(nm(a) for a in d["added"])
def bold(k, s): return f"\\textbf{{{s}}}" if k == "T1" else s
def line(k, cells): return " & ".join([rows_dict[k]] + [bold(k, c) for c in cells]) + " \\\\\n"
rows_dict = dict(rows)

# ---- Table: survivability -------------------------------------------------
out = ""
for k, _ in rows:
    d = T[k]
    cs = f"{d['cuts_sep']:.1f}" if k == "T2" else f"{d['cuts_sep']}"
    br = f"{d['bridges']:.1f}" if k == "T2" else f"{d['bridges']}"
    out += line(k, [links(k), f"{d['cost_SAR_M']:.1f}", f"{d['S_DC']:.3f}", f"{d['S_U']:.3f}", cs, pc(d["worst"]), br])
open("tables/tab_main.tex", "w").write(out)

# ---- Table: failures and attacks -----------------------------------------
out = ""
for k, _ in rows:
    d = T[k]; f1 = lambda x: f"{x:.1f}" if k == "T2" else f"{int(x)}"
    out += line(k, [f"{d['R_deg']:.3f}", f"{d['R_betw']:.3f}", f"{f1(d['sep_deg'])} / {f1(d['sep_betw'])}",
                    f"{f1(d['pdr50_deg'])} / {f1(d['pdr50_betw'])}", f"{pc(d['served1'])} / {pc(d['served2'])}"])
open("tables/tab_attacks.tex", "w").write(out)

# ---- Table: delay and reachability ----------------------------------------
out = ""
for k, _ in rows:
    d = T[k]
    ic = f"{d['iso_cities']:.1f}" if k == "T2" else f"{d['iso_cities']}"
    pr = f"{d['pairs']:.0f}"
    out += line(k, [f"{d['DK']:.2f} / {d['DK_worst']:.2f}", f"{d['D3']:.2f} / {d['D3_worst']:.2f}",
                    f"{d['resp']:.2f} / {d['resp_fail']:.2f}", f"{ic} ({d['iso_pop_M']:.2f} M)", pr])
open("tables/tab_delay.tex", "w").write(out)

# ---- Table: sensitivity ---------------------------------------------------
net = sm.Net(sm.CITY.keys()); C0 = net.total_cost()
sens = {}
for b in (0.10, 0.20, 0.30):
    G, added = sm.greedy(net, b * C0, sm.objective("DCU", net))
    sens[f"beta={int(b*100)}%"] = dict(B=b * C0, added=[f"{a}-{c}" for a, c in added], cs=fm.cuts_sep(net, G),
                                       worst=fm.worst_cut_demand_lost(net, G))
json.dump(sens, open("tables/budget_sweep.json", "w"), indent=1)
def row(label, B, added, cs, t2, worst, base=False):
    s = " & ".join([label, f"{B*U:.0f}", ", ".join(nm(a) for a in added), f"{cs}", t2, pc(worst)]) + " \\\\\n"
    return s
out = "\\multicolumn{6}{l}{\\emph{Budget share $\\beta$ (other settings at base values)}} \\\\\n"
t2_base = [s for s in RV["sensitivity"] if s["label"] == "w=0.25"][0]["T2_cuts"]
for b in ("beta=10%", "beta=20%", "beta=30%"):
    d = sens[b]
    lab = b.replace("beta=", "$\\beta=").replace("%", "\\%$")
    if b == "beta=20%": lab += " (base)"
    out += row(lab, d["B"], d["added"], d["cs"], "" if b != "beta=20%" else f"{t2_base:.1f}", d["worst"])
groups = [("Weight $w$ of $R$ in $J$", "w="), ("Fixed cost $F$ per link", "F="), ("Rocky/soft ratio $\\kappa$", "kappa="), ("Rocky shares $\\rho$", "rho")]
for title, pre in groups:
    out += f"\\multicolumn{{6}}{{l}}{{\\emph{{{title}}}}} \\\\\n"
    for s in RV["sensitivity"]:
        if s["label"].startswith(pre):
            L = s["label"]
            if L == "rho all 0.30": lab = "$\\rho=0.30$ for all cities"
            else:
                lab = L.replace("w=", "$w=").replace("F=", "$F=").replace("kappa=", "$\\kappa=").replace("rho x", "$\\rho\\times") + "$"
            if s["label"] in ("w=0.25", "F=50", "kappa=1.4"): lab += " (base)"
            out += row(lab, s["B"] * 1.0 if False else s["B"], s["added"], s["cuts_sep"], f"{s['T2_cuts']:.1f}", s["worst"])
open("tables/tab_sens.tex", "w").write(out)
print("ok")
