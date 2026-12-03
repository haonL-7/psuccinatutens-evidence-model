import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle
from PIL import Image

INK, GREY, LINE = '#2b2b2b', '#6f6f6f', '#7a7a7a'
ACC, TINT = '#0072B2', '#e8f1f8'
fig = plt.figure(figsize=(6.27, 3.35))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis('off')

def box(cx, cy, w, h, lines, accent=False):
    ax.add_patch(Rectangle((cx - w/2, cy - h/2), w, h,
                 facecolor=(TINT if accent else 'white'),
                 edgecolor=(ACC if accent else LINE),
                 linewidth=(1.0 if accent else 0.7), joinstyle='miter', zorder=2))
    ax.text(cx, cy + 1.9, lines[0], ha='center', va='center', fontsize=8.0, color=INK, zorder=3)
    ax.text(cx, cy - 1.9, lines[1], ha='center', va='center', fontsize=7.8, color=(ACC if accent else GREY), zorder=3)

def arrow(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>',
                 mutation_scale=9, linewidth=0.9, color=LINE, shrinkA=0, shrinkB=0, zorder=1))

box(26, 84, 42, 12, ['Previously mapped studies', 'n = 12'])
box(74, 84, 42, 12, ['Haller 2026 added during revision', 'n = 1'])
box(50, 52, 48, 12, ['Targeted case-study set', 'n = 13 distinct studies'], accent=True)
box(27, 18, 42, 12, ['Tiered for at least one function', 'n = 9'])
box(73, 18, 42, 12, ['Background only', 'n = 4'])

arrow(38, 78, 42, 58)
arrow(62, 78, 58, 58)
arrow(44, 46, 34, 24)
arrow(56, 46, 66, 24)

ax.text(50, 3.5, 'Selected map; exploratory search eligibility review remains incomplete.',
        ha='center', va='center', fontsize=7.0, color=GREY, style='italic')

fig.savefig('FigureS1_composition.png', dpi=400, facecolor='white')
print('ok', Image.open('FigureS1_composition.png').size)