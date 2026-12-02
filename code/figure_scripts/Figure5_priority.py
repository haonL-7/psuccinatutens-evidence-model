import csv, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
M = r"C:\Users\Administrator\Desktop\项目一\BM\Supplementary_Data_2\model\results"
B = r"C:\Users\Administrator\Desktop\项目一\BM\Supplementary_Data_2\model\baseline_v1\results"
C = r"C:\Users\Administrator\Desktop\项目一\BM\Supplementary_Data_2\conditional_eig\results"
OUT = r"D:\DSH\desktop-temp\figs3"
import os; os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.linewidth":0.7})
NAMES = {"D1":"D1 piglet mono-colonization","D2":"D2 propionate-mediation test","D3":"D3 segment perfusion","D4":"D4 longitudinal tracking","D5":"D5 in vitro competition"}
def load(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))
share = {}
for r in load(M + r"\eig_by_claim_share.tsv"):
    share.setdefault(r["design_id"], {})[r["claim"]] = float(r["weighted_bits"])
rank = load(M + r"\eig_ranking.tsv")
base = {r["design_id"]: float(r["EIG_total_weighted"]) for r in load(B + r"\eig_ranking.tsv")}
order = [r["design_id"] for r in sorted(rank, key=lambda r: float(r["EIG_total_weighted"]))]
tot = {r["design_id"]: float(r["EIG_total_weighted"]) for r in rank}
cond = {}
for r in load(C + r"\conditional_eig.tsv"):
    if r["pair"] == "P12" and r["role"] == "weighted":
        cond[r["metric"]] = float(r["value"])
freq = load(M + r"\ordering_frequency.tsv")
fig = plt.figure(figsize=(6.27, 5.6))
gs = fig.add_gridspec(3, 1, height_ratios=[1.15, 0.95, 1.0], hspace=0.62, left=0.30, right=0.97, top=0.95, bottom=0.09)
COLS = {"C1":"#c0621f","C2a":"#1f6fb4","C2b":"#2e8b57","C3":"#7b3fa0"}
CL = {"C1":"C1 succinate / pathogen","C2a":"C2a administration","C2b":"C2b mediation","C3":"C3 lipid"}
axA = fig.add_subplot(gs[0])
y = np.arange(len(order)); left = np.zeros(len(order))
for cl in ["C1","C2a","C2b","C3"]:
    vals = np.array([share[d].get(cl, 0.0) for d in order])
    axA.barh(y, vals, left=left, height=0.62, color=COLS[cl], edgecolor="none", label=CL[cl])
    left += vals
axA.scatter([base[d] for d in order], y, marker="|", s=70, color="black", zorder=5, label="before the E05 update")
axA.set_yticks(y); axA.set_yticklabels([NAMES[d] for d in order], fontsize=7.5)
axA.set_xlabel("expected information gain (bits, weighted over four propositions)", fontsize=7.5)
axA.legend(ncol=2, fontsize=6.6, frameon=False, loc="lower right", handlelength=1.2, columnspacing=0.9, bbox_to_anchor=(1.0, 0.02))
axA.tick_params(labelsize=7)
axA.set_title("A   nominal information gain after the E05 update", fontsize=8.2, loc="left", pad=4)
for i, d in enumerate(order):
    axA.text(max(tot[d], base[d]) * 1.03, i, ("{:.4f}" if tot[d] < 0.01 else "{:.3f}").format(tot[d]), va="center", fontsize=6.8)
axA.set_xlim(0, max(tot.values()) * 1.18)
axB = fig.add_subplot(gs[1])
bars = [("D1 alone", cond["weighted_total:I(C;Y_first)"]),
        ("D1 given D2", cond["weighted_total:I(C;Y_first|Y_second)"]),
        ("D2 alone", cond["weighted_total:I(C;Y_second)"]),
        ("D2 given D1", cond["weighted_total:I(C;Y_second|Y_first)"])]
x = np.arange(len(bars))
cols = ["#1f6fb4", "#9dc3e6", "#2e8b57", "#a9d3b8"]
axB.bar(x, [v for _, v in bars], width=0.55, color=cols, edgecolor="none")
for i, (lbl, v) in enumerate(bars):
    axB.text(i, v * 1.03, "{:.4f}".format(v), ha="center", fontsize=7.0)
axB.set_xticks(x); axB.set_xticklabels([b[0] for b in bars], fontsize=7.5)
axB.set_ylabel("bits", fontsize=7.5); axB.tick_params(labelsize=7)
axB.set_title("B   D1 and D2 overlap: what the second adds after the first", fontsize=8.2, loc="left", pad=4)
axB.text(0.99, 0.86, "D2 keeps 42% of its marginal gain after D1;\nD1 keeps 84% after D2", transform=axB.transAxes, ha="right", fontsize=6.8, va="top")
axB.set_ylim(0, max(v for _, v in bars) * 1.28)
axC = fig.add_subplot(gs[2])
top = list(reversed(freq[:6]))
ys = np.arange(len(top))
axC.barh(ys, [float(r['share_pct']) for r in top], height=0.62, color='#4a4a4a', edgecolor='none')
axC.set_yticks(ys)
axC.set_yticklabels([r['ordering'].replace('>', ' > ') for r in top], fontsize=6.4)
axC.set_xlabel('share of 1,500 parameter draws (%)', fontsize=7.5)
axC.tick_params(labelsize=7)
axC.set_title('C   how often each ordering occurs under the registered ranges', fontsize=8.2, loc='left', pad=4)
for i, r in enumerate(top):
    axC.text(float(r['share_pct']) + 1.0, i, '{:.1f}'.format(float(r['share_pct'])), va='center', fontsize=6.6)
axC.set_xlim(0, max(float(r['share_pct']) for r in top) * 1.45)
axC.text(0.99, 0.10, 'nominal ordering recurs in 23.6%\nD1 loses first place at \u03bb \u2264 0.579\nD3 and D4 invert in 70.3% of draws', transform=axC.transAxes, ha='right', va='bottom', fontsize=6.8)
fig.savefig(OUT + r'\Figure5_priority.png', dpi=300, facecolor='white')
print("ok")