import os
import json, numpy as np, matplotlib, sys; matplotlib.use('Agg'); import matplotlib.pyplot as plt
EN = sys.argv[1] == 'en'; k = lambda pt, en: en if EN else pt
C = ['colo', 'colo_utero', 'mama', 'prost', 'pulm']
NOME = dict(colo=('Colorretal', 'Colorectal'), colo_utero=('Colo do útero', 'Cervix'), mama=('Mama', 'Breast'), prost=('Próstata', 'Prostate'), pulm=('Pulmão', 'Lung'))
fig, ax = plt.subplots(5, 1, figsize=(8, 11), sharex=True)
t = 2000 + np.arange(281) / 12
for a, c in zip(ax, C):
    d = json.load(open(f'{os.environ.get("RES", "resultados_P")}/p65_deficit_{c}.json')); O = np.array(d['obs']); P = np.array(d['prev'])
    a.axvspan(2020, 2022, color='0.93', lw=0); a.axvspan(2022, t[-1] + 1 / 12, color='0.82', lw=0)
    a.plot(t[156:], O[156:], color='0.55', lw=1, label=k('Registro', 'Registry'))
    a.plot(t[156:240], P[156:240], color='k', lw=1.6, label=k('Modelo (ajuste até 2019)', 'Model (fit to 2019)'))
    a.plot(t[239:], P[239:], color='k', lw=1.6, ls='--', label=k('Previsão', 'Forecast'))
    df = d['periodos']['2022_mai2023']['deficit']
    a.set_title(f"{k(*NOME[c])}: {k('déficit jan/2022–mai/2023', 'deficit Jan 2022–May 2023')} {(f'{df:.1f}' if EN else f'{df:.1f}'.replace('.', ','))}%", fontsize=10, loc='left')
    a.set_ylabel(k('óbitos no mês', 'deaths per month'), fontsize=9); a.grid(axis='y', color='0.92')
    for sp in ('top', 'right'): a.spines[sp].set_visible(False)
ax[0].legend(frameon=False, fontsize=8, ncol=3, loc='upper left'); ax[-1].set_xlabel(k('Ano', 'Year'))
fig.tight_layout(); fig.savefig(f'{os.environ.get("FIG", "figuras")}/fig_fim_relacionamento{"_EN" if EN else ""}.png', dpi=200)
