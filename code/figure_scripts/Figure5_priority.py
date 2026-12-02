import csv, matplotlib
from pathlib import Path
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
HERE = Path(__file__).resolve().parent
M = str(HERE.parent / "model")
C = str(HERE.parent / "conditional_eig")
OUT = str(HERE / "output")
(HERE / "output").mkdir(exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.linewidth":0.7,
                     "xtick.major.width":0.7,"ytick.major.width":0.7})
LABELS = {"D1":"D1 piglet mono-","D2":"D2 mediation","D6":"D6 scp alignment","D3":"D3 perfusion","D4":"D4 longitudinal","D5":"D5 in vitro"}
NAMES = {"D1":"D1 piglet mono-colonization","D2":"D2 propionate-mediation test","D6":"D6 scp alignment",
         "D3":"D3 segment perfusion","D4":"D4 longitudinal tracking","D5":"D5 in vitro competition"}
share = {}
for r in csv.DictReader(open(M + r"\results\eig_by_claim_share.tsv", encoding="utf-8"), delimiter="\t"):
    share.setdefault(r["design_id"], {})[r["claim"]] = float(r["weighted_bits"])
rank_rows = list(csv.DictReader(open(M + r"\results\eig_ranking.tsv", encoding="utf-8"), delimiter="\t"))
order = [r["design_id"] for r in sorted(rank_rows, key=lambda r: float(r["EIG_total_weighted"]))]
tot = {r["design_id"]: float(r["EIG_total_weighted"]) for r in rank_rows}
cond = {}
for r in csv.DictReader(open(C + r"\results\conditional_eig.tsv", encoding="utf-8"), delimiter="\t"):
    if r["pair"] == "P12" and r["role"] == "weighted":
        cond[r["metric"]] = float(r["value"])
freq = list(csv.DictReader(open(M + r"\results\ordering_frequency.tsv", encoding="utf-8"), delimiter="\t"))

fig = plt.figure(figsize=(6.27, 5.6))
gs = fig.add_gridspec(3, 1, height_ratios=[1.15, 0.95, 1.0], hspace=0.62, left=0.30, right=0.97, top=0.95, bottom=0.08)
COLS = {"C1":"#c0621f","C2a":"#1f6fb4","C2b":"#2e8b57","C3":"#7b3fa0"}
CL = {"C1":"C1 succinate / pathogen","C2a":"C2a administration","C2b":"C2b mediation","C3":"C3 lipid"}

# --- A: 名义 EIG 按主张分解 ---
axA = fig.add_subplot(gs[0])
y = np.arange(len(order))
left = np.zeros(len(order))
for cl in ["C1","C2a","C2b","C3"]:
    vals = np.array([share[d].get(cl, 0.0) for d in order])
    axA.barh(y, vals, left=left, height=0.62, color=COLS[cl], edgecolor="none", label=CL[cl])
    left += vals
axA.set_yticks(y); axA.set_yticklabels([NAMES[d] for d in order], fontsize=7.5)
axA.set_xlabel("expected information gain (bits, weighted over four propositions)", fontsize=7.5)
axA.legend(ncol=2, fontsize=6.8, frameon=False, loc="lower right", handlelength=1.2, columnspacing=0.9, bbox_to_anchor=(1.0, 0.02))
axA.tick_params(labelsize=7)
axA.set_title("A   nominal information gain of each candidate design", fontsize=8.2, loc="left", pad=4)
for i, d in enumerate(order):
    axA.text(tot[d] * 1.02, i, ("{:.4f}" if tot[d] < 0.01 else "{:.3f}").format(tot[d]), va="center", fontsize=6.8)
axA.set_xlim(0, max(tot.values()) * 1.16)

# --- B: 边际 vs 条件 ---
axB = fig.add_subplot(gs[1])
bars = [("D1 alone", cond["weighted_total:I(C;Y_first)"]),
         ("D1 given D2", cond["weighted_total:I(C;Y_first|Y_second)"]),
         ("D2 alone", cond["weighted_total:I(C;Y_second)"]),
         ("D2 given D1", cond["weighted_total:I(C;Y_second|Y_first)"])]
x = np.arange(len(bars))
cols = ["#1f6fb4", "#9dc3e6", "#2e8b57", "#a9d3b8"]
axB.bar(x, [v for _, v in bars], width=0.55, color=cols, edgecolor="none")
for i, (lbl, v) in enumerate(bars):
    axB.text(i, v * 1.03, f"{v:.4f}", ha="center", fontsize=7.0)
axB.set_xticks(x); axB.set_xticklabels([b[0] for b in bars], fontsize=7.5)
axB.set_ylabel("bits", fontsize=7.5); axB.tick_params(labelsize=7)
axB.set_title("B   D1 and D2 overlap: what the second adds after the first", fontsize=8.2, loc="left", pad=4)
axB.text(0.99, 0.86, "D2 keeps 39% of its marginal gain after D1;\nD1 keeps 83% after D2",
         transform=axB.transAxes, ha="right", fontsize=6.8, va="top")
axB.set_ylim(0, max(v for _, v in bars) * 1.28)

# --- C: 排序分布（水平条形）---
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
    axC.text(float(r['share_pct']) + 0.8, i, '{:.1f}'.format(float(r['share_pct'])), va='center', fontsize=6.6)
axC.set_xlim(0, max(float(r['share_pct']) for r in top) * 1.45)
axC.text(0.99, 0.10, 'nominal ordering recurs in 9.1%\nD1 loses first place at \u03bb \u2264 0.586\nD2 falls behind D6 at \u03bb \u2264 0.519', transform=axC.transAxes, ha='right', va='bottom', fontsize=6.8)
fig.subplots_adjust(left=0.30, right=0.97, top=0.95, bottom=0.09)
fig.savefig(OUT + r"\Figure5_priority.png", dpi=300, facecolor="white")
print("ok")