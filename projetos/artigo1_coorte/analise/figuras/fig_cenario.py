import os
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, sys
EN = sys.argv[1] == 'en'
R = os.environ.get('RES', 'resultados_P')
NOME = dict(mama=('Mama', 'Breast'), prost=('Próstata', 'Prostate'))
T = dict(y=('Diferença acumulada de óbitos\n(cenário menos observado)', 'Cumulative difference in deaths\n(scenario minus observed)'),
         piora=('EC1–EC2 → EC3', 'EC1–EC2 → EC3'), melhora=('EC3 → EC1–EC2', 'EC3 → EC1–EC2'),
         band=('piso de ruído (±2 DP)', 'noise floor (±2 SD)'))
k = lambda s: s[1] if EN else s[0]
fig, ax = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
anos = 2000 + np.arange(264) / 12
for a, c in zip(ax, ('mama', 'prost')):
    d = json.load(open(f'{R}/p58_{c}.json')); s = d['series']; base = np.array(s['base'])
    sl = slice(180, 264); x = anos[sl]
    sd = np.sqrt(np.cumsum(np.array(s['piso_sd'])[sl] ** 2))
    a.fill_between(x, -2 * sd, 2 * sd, color='0.85', lw=0, label=k(T['band']))
    a.axhline(0, color='0.4', lw=0.8)
    for t, col in (('piora', '#f47230'), ('melhora', '#257de0')):
        for f, ls in ((10, '--'), (20, '-')):
            y = np.cumsum((np.array(s[f'{t}_{f}']) - base)[sl])
            a.plot(x, y, color=col, ls=ls, lw=2)
            if c == 'mama': a.annotate(f'{k(T[t])}, {f}%', (x[-1], y[-1]), xytext=(4, 0), textcoords='offset points', va='center', fontsize=8, color='0.15')
    if c == 'prost': a.text(2022.15, -60, ('as quatro curvas ficam\ndentro do piso de ruído' if not EN else 'all four curves stay\nwithin the noise floor'), fontsize=8, color='0.15', va='top')
    a.set_title(k(NOME[c]), fontsize=11, loc='left')
    a.set_xlim(2015, 2025.6); a.set_xticks([2015, 2017, 2019, 2021])
    for sp in ('top', 'right'): a.spines[sp].set_visible(False)
    a.grid(axis='y', color='0.92'); a.tick_params(labelsize=9)
ax[0].set_ylabel(k(T['y']), fontsize=9)
ax[0].legend(loc='lower left', fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig(f'{os.environ.get("FIG", "figuras")}/fig_cenario_estadiamento{"_EN" if EN else ""}.png', dpi=300)
