import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from PIL import Image

PAD = 0.04
TARGET_W = 6.27
WFIG = TARGET_W - 2 * PAD
INK, MUTED, RULE = '#1a1a1a', '#6b6b6b', '#d8d8d8'
RED, BLUE, BAND = '#b03a2e', '#1f5f8b', '#f4f4f2'

rows = [
    ('Succinate use',
     ['Succinate-specific growth', 'Asaccharolytic (no sugar fermentation)'],
     ['Succinate growth', 'Pyruvate used as a supplement']),
    ('Products',
     ['Propionate via methylmalonyl-CoA'],
     ['Propionate and acetate']),
    ('Host effects, mouse',
     ['No significant anti-obesity effect',
      'Barrier protection: propionate proposed,',
      '    not established as the mediator',
      'MYC\u2013arginine\u2013FOXO3a axis'],
     ['Significant anti-obesity effect',
      'TLR2 \u2192 M2 macrophages \u2191',
      'Treg and IL-10 \u2191']),
    ('Evidence',
     ['Associative in pig; causal in mouse'],
     ['Causal in mouse; activity retained', '    after pasteurization']),
]

fig = plt.figure(figsize=(WFIG, 3.55))
fig.patch.set_facecolor('white')
L, R = 0.045, 0.975
CL, CR = 0.270, 0.630
fig.text(L, 0.965, 'Functional divergence within the genus ' + r'$\it{Phascolarctobacterium}$',
         fontsize=10.2, color=INK, fontweight='bold', va='top')
fig.text(L, 0.905, 'two species compared on the same axes', fontsize=7.4, color=MUTED, va='top')
fig.add_artist(Line2D([L, R], [0.872, 0.872], color=RULE, lw=0.8))
fig.text(CL, 0.838, r'$\it{P.\ succinatutens}$', fontsize=9.0, color=RED, fontweight='bold', va='top')
fig.text(CL, 0.798, 'YIT 12067 \u00b7 human-derived', fontsize=6.9, color=MUTED, va='top')
fig.text(CR, 0.838, r'$\it{P.\ faecium}$', fontsize=9.0, color=BLUE, fontweight='bold', va='top')
fig.text(CR, 0.798, 'DSM 32890 \u00b7 human-derived', fontsize=6.9, color=MUTED, va='top')

y = 0.752
for k, (label, left, right) in enumerate(rows):
    fig.text(L, y, label.upper(), fontsize=6.4, color=MUTED, va='top')
    ty = y - 0.032
    for line in left:
        fig.text(CL, ty, line, fontsize=7.2, color=INK, va='top'); ty -= 0.040
    ty = y - 0.032
    for line in right:
        fig.text(CR, ty, line, fontsize=7.2, color=INK, va='top'); ty -= 0.040
    n = max(len(left), len(right))
    y = y - 0.032 - n * 0.040 - 0.020
    if k < len(rows) - 1:
        fig.add_artist(Line2D([L, R], [y + 0.012, y + 0.012], color=RULE, lw=0.6))

band_top = y - 0.010
band_h = 0.058
fig.add_artist(FancyBboxPatch((L, band_top - band_h), R - L, band_h,
                              boxstyle='round,pad=0,rounding_size=0.006',
                              facecolor=BAND, edgecolor='none', zorder=0))
fig.text((L + R) / 2, band_top - band_h / 2,
         'One genus, one shared substrate \u2014 but distinct host-interaction mechanisms.',
         fontsize=7.4, color=INK, ha='center', va='center', style='italic')

# pin the horizontal extent so the tight crop keeps the intended width
fig.add_artist(Line2D([0, 1], [0.5, 0.5], color='none', lw=0))
fig.savefig('Figure1_genus.png', dpi=400, facecolor='white',
            bbox_inches='tight', pad_inches=PAD)
plt.close(fig)
w, h = Image.open('Figure1_genus.png').size
print('final %.2f x %.2f in' % (w / 400, h / 400))