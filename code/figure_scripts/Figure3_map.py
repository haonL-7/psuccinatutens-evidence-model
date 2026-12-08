import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image

INK, GREY, LINE, LIGHT = '#2b2b2b', '#6f6f6f', '#7a7a7a', '#e6e6e6'
ACC = '#0072B2'
fig = plt.figure(figsize=(6.6, 4.5))
ax = fig.add_axes([0.30, 0.22, 0.67, 0.74])
ax.set_xlim(0, 3); ax.set_ylim(0, 4)
ax.set_xticks([]); ax.set_yticks([])
for s in ('top', 'right'): ax.spines[s].set_visible(False)
for s in ('left', 'bottom'): ax.spines[s].set_linewidth(0.7); ax.spines[s].set_color(LINE)

Y = {'L4': 3.5, 'L3': 2.5, 'L2': 1.5, 'L1': 0.5}
levels = [('L4', 'Level 4 \u00b7 established', ['pig mono-colonization']),
          ('L3', 'Level 3 \u00b7 strong inference', ['mouse causal validation']),
          ('L2', 'Level 2 \u00b7 moderate inference', ['metabolite-level evidence', '(including supporting studies)']),
          ('L1', 'Level 1 \u00b7 weak inference', ['association, in vitro, or', 'heterologous species'])]
for key, head, sub in levels:
    y = Y[key]
    ax.text(-0.11, y + 0.10, head, ha='right', va='center', fontsize=7.6, color=INK)
    for k, line in enumerate(sub):
        ax.text(-0.11, y - 0.13 - k * 0.17, line, ha='right', va='center', fontsize=7.0, color=GREY)
for y in (1.0, 2.0, 3.0):
    ax.axhline(y, color=LIGHT, lw=0.6, zorder=0)

ax.axhspan(3.0, 4.0, color='#fafafa', zorder=0)
ax.text(1.5, 3.5, 'no Level 4 study in the selected map', ha='center', va='center',
        fontsize=7.6, color=GREY, style='italic', zorder=3)

cols = [(0.5, 'Succinate scavenging\n/ pathogen inhibition'),
        (1.5, 'Intestinal barrier\nmaintenance'),
        (2.5, 'Lipid deposition')]
for x, lab in cols:
    ax.text(x, -0.13, lab, ha='center', va='top', fontsize=7.6, color=INK, linespacing=1.35)

cells = {(0.5, 0.5): 2, (0.5, 2.5): 1,
         (1.5, 0.5): 1, (1.5, 1.5): 3, (1.5, 2.5): 2,
         (2.5, 0.5): 1, (2.5, 2.5): 2}
porcine = {(1.5, 1.5), (2.5, 0.5)}
for (x, y), n in cells.items():
    ax.scatter([x], [y], s=700, zorder=3, facecolors='white',
               edgecolors=LINE, linewidths=0.8)
    ax.text(x, y, 'n = %d' % n, ha='center', va='center', fontsize=7.0,
            color=INK, zorder=4)
    if (x, y) in porcine:
        ax.scatter([x + 0.27], [y + 0.27], s=110, marker='D', zorder=5,
                   facecolors=ACC, edgecolors=ACC)

handles = [Line2D([], [], marker='D', linestyle='none', markersize=7,
                  markerfacecolor=ACC, markeredgecolor=ACC, markeredgewidth=0.8,
                  label='porcine-specific highest tier'),
           Line2D([], [], marker='o', linestyle='none', markersize=8,
                  markerfacecolor='white', markeredgecolor=LINE, markeredgewidth=0.8,
                  label='studies whose highest tier is that row')]
fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.55, 0.012),
           ncol=2, frameon=False, fontsize=7.0, handletextpad=0.45, columnspacing=1.4)

fig.savefig('Figure3_map.png', dpi=400, facecolor='white')
print('ok', Image.open('Figure3_map.png').size)