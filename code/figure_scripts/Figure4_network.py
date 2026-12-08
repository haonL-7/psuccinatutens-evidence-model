import csv, matplotlib
from pathlib import Path
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

HERE = Path(__file__).resolve().parent
M = str(HERE.parent / "model")
OUT = str(HERE / "output")
(HERE / "output").mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7})
edges = {r["edge_id"]: r for r in csv.DictReader(open(M + r"\edges.tsv", encoding="utf-8"), delimiter="\t")}

POS = {
 "FIBER": (1.0, 3.4), "FERM": (3.0, 3.4), "SUC": (5.0, 3.4), "PS": (7.0, 3.4),
 "SCP": (9.0, 3.4), "SCPP": (11.0, 3.4), "PRO": (13.0, 3.4),
 "PATHG": (5.0, 5.6), "INFL": (4.4, 1.45), "BARPIG": (7.6, 1.45),
 "PH": (14.6, 5.65), "PATHS": (17.3, 5.65),
 "GPR": (14.8, 4.3), "NFKB": (16.6, 4.7),
 "HDAC": (14.6, 3.15),
 "TJ": (16.6, 3.5), "BAR": (16.6, 1.6),
 "MYCax": (14.8, 1.05), "LIP": (17.0, 0.15),
}
ALIAS = {"MYC": "MYCax", "ARG": "MYCax", "FOXO": "MYCax", "ADIPO": "MYCax"}
LAB = {"BARPIG": "barrier\n(porcine host)", "SCPP": "scp genes\n(porcine)",
       "PATHS": "pathogen\nload", "PATHG": "pathogen\ngrowth", "INFL": "host\ninflammation",
       "PH": "luminal pH", "TJ": "tight\njunction", "LIP": "lipid",
       "MYCax": "MYC-Arg-FOXO3a axis\n(E20-E22)"}
COL = {"admin": "#0072B2", "media": "#009E73", "acid": "#E69F00", "lipid": "#CC79A7", "shared": "#999999"}
def group(e):
    if e == "E18": return "admin"
    if e in {"E11","E12","E13","E14","E15","E16","E17"}: return "media"
    if e in {"E07","E08","E09","E10"}: return "acid"
    if e in {"E19","E20","E21","E22","E23"}: return "lipid"
    return "shared"

fig = plt.figure(figsize=(6.27, 4.45))
ax = fig.add_axes([0.01, 0.16, 0.98, 0.78])
ax.set_xlim(-0.2, 18.9); ax.set_ylim(-0.35, 6.2); ax.axis("off")
for eid, r in edges.items():
    n1 = ALIAS.get(r["from_node"], r["from_node"]); n2 = ALIAS.get(r["to_node"], r["to_node"])
    a, b = POS[n1], POS[n2]; g = group(eid)
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=7,
        lw=1.3 if g != "shared" else 0.9, color=COL[g],
        alpha=0.95 if g != "shared" else 0.6, shrinkA=16, shrinkB=16, zorder=1))
    dx, dy = b[0] - a[0], b[1] - a[1]
    L = max((dx*dx + dy*dy) ** 0.5, 1e-9)
    ox, oy = -dy / L, dx / L
    OVR = {'E23': (15.6, 0.66), 'E07': (13.28, 4.92), 'E08': (15.35, 5.12), 'E11': (14.28, 3.92)}
    if eid in OVR:
        mx, my = OVR[eid]
    else:
        mx = (a[0] + b[0]) / 2 + 0.30 * ox
        my = (a[1] + b[1]) / 2 + 0.30 * oy
    if eid in {'E01','E02','E03','E04','E05','E06'}:
        mx, my = (a[0] + b[0]) / 2, (a[1] + b[1]) / 2 - 0.34
    ax.text(mx, my, eid, fontsize=6.6, ha="center", va="center", color=COL[g], zorder=3,
        bbox=dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.92))
for n, (x, y) in POS.items():
    ax.text(x, y, LAB.get(n, n), fontsize=7.5, ha="center", va="center", zorder=4, linespacing=1.1,
        bbox=dict(boxstyle="round,pad=0.30", fc="white", ec="#7a7a7a", lw=0.7))
h = [plt.Line2D([], [], color=COL["admin"], lw=1.8, label="strain administration effect (E18)"),
     plt.Line2D([], [], color=COL["media"], lw=1.8, label="propionate mediation branch"),
     plt.Line2D([], [], color=COL["acid"],  lw=1.8, label="acid / pathogen arm"),
     plt.Line2D([], [], color=COL["lipid"], lw=1.8, label="lipid chain"),
     plt.Line2D([], [], color=COL["shared"], lw=1.0, label="shared upstream steps")]
ax.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, -0.155), ncol=3, fontsize=7.0,
          frameon=False, handlelength=1.6, columnspacing=1.0)
fig.savefig(OUT + r"\Figure4_network.png", dpi=300, facecolor="white")
print("ok")