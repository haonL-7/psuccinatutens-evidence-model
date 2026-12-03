import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle
from PIL import Image

INK, GREY, LINE = '#2b2b2b', '#6f6f6f', '#7a7a7a'
ACC, TINT = '#0072B2', '#e8f1f8'
fig = plt.figure(figsize=(6.27, 4.55))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis('off')

def box(cx, cy, w, h, lines, accent=False, fs=8.0, header=None):
    ax.add_patch(Rectangle((cx - w/2, cy - h/2), w, h,
                 facecolor=(TINT if accent else 'white'),
                 edgecolor=(ACC if accent else LINE),
                 linewidth=(1.0 if accent else 0.7), joinstyle='miter', zorder=2))
    if header:
        ax.text(cx, cy + h/2 - 2.2, header, ha='center', va='center',
                fontsize=6.9, color=GREY, style='italic', zorder=3)
    if lines:
        dy = -2.4 if header else 0.0
        ax.text(cx, cy + dy, chr(10).join(lines), ha='center', va='center',
                fontsize=fs, color=INK, linespacing=1.35, zorder=3)

def arrow(x1, y1, x2, y2, lw=0.9, dashed=False):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>',
                 mutation_scale=9, linewidth=lw, color=LINE,
                 linestyle=((0, (3, 2)) if dashed else 'solid'),
                 shrinkA=0, shrinkB=0, zorder=1))

box(50, 92, 24, 6.5, ['Dietary fiber'])
box(50, 74, 24, 6.5, ['Succinate'])

box(50, 55, 34, 9.5, [], accent=True)
ax.text(50, 57.5, 'P. succinatutens', ha='center', va='center',
        fontsize=8.4, color=INK, style='italic', zorder=3)
ax.text(50, 55.0, 'methylmalonyl-CoA', ha='center', va='center', fontsize=8.2, color=INK, zorder=3)
ax.text(50, 52.5, 'decarboxylase pathway', ha='center', va='center', fontsize=8.2, color=INK, zorder=3)

box(50, 34, 24, 6.5, ['Propionate'])
arrow(50, 88.75, 50, 77.25)
arrow(50, 70.75, 50, 59.75)
arrow(50, 50.25, 50, 37.25)
ax.text(51.5, 82.6, 'Bacteroidota fermentation', fontsize=7.2, color=GREY, va='center')
arrow(38.0, 71.0, 33.0, 55.0, lw=0.8, dashed=True)
ax.text(30.5, 65.0, 'substrate' + chr(10) + 'dependence', fontsize=7.2, color=GREY,
        ha='right', va='center', linespacing=1.3)

box(16.5, 13.0, 30, 21, ['↓ luminal pH', '→ pathogen inhibition'], fs=7.8, header='acid arm')
box(50.0, 13.0, 30, 21, ['GPR43/GPR41 → NF-κB ↓', 'HDAC inhibition',
                         'TNF-α ↓, IL-6 ↓', 'ZO-1 ↑, occludin ↑'],
    fs=7.6, header='receptor / epigenetic arm')
box(83.5, 13.0, 30, 21, ['HDAC → MYC ↓', 'SLC1A5/SLC38A5 ↑', 'arginine ↑',
                         'PI3K/Akt/FOXO3a ↓', 'fat deposition ↓'],
    fs=7.6, header='lipid arm')

for x in (16.5, 50.0, 83.5):
    arrow(50, 30.75, x, 23.5, lw=0.9)

fig.savefig('Figure2_pathway.png', dpi=400, facecolor='white')
print('ok', Image.open('Figure2_pathway.png').size)