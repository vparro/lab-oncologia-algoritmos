import os
import json, numpy as np, matplotlib, sys; matplotlib.use('Agg'); import matplotlib.pyplot as plt
EN = sys.argv[1] == 'en'; k = lambda pt, en: en if EN else pt
R = os.environ.get('RES', 'resultados_P'); C = ['colo', 'colo_utero', 'mama', 'prost', 'pulm']
NOME = dict(colo=('Colorretal', 'Colorectal'), colo_utero=('Colo do útero', 'Cervix'), mama=('Mama', 'Breast'), prost=('Próstata', 'Prostate'), pulm=('Pulmão', 'Lung'))
F = {c: json.load(open(f'{R}/p65_figuras_{c}.json')) for c in C}
dec = lambda x: (f'{x:.1f}' if EN else f'{x:.1f}'.replace('.', ','))
# Figura 3
YL = dict(O=('Óbitos no mês', 'Deaths per month'), A=('Sobreviventes recentes', 'Recent survivors'), R=('Sobreviventes de longo prazo', 'Long-term survivors'))
fig, ax = plt.subplots(3, 2, figsize=(11, 10), sharex=True)
t = 2000 + np.arange(264) / 12
for r, s in enumerate('OAR'):
    w = {c: F[c]['series'][s]['wape'] for c in C}; best, worst = min(w, key=w.get), max(w, key=w.get)
    for j, (c, lab) in enumerate(((best, k('Melhor ajuste', 'Best fit')), (worst, k('Pior ajuste', 'Worst fit')))):
        a = ax[r, j]; S = F[c]['series'][s]
        a.plot(t, S['obs'], color='0.6', lw=1, label=k('Registro', 'Registry')); a.plot(t, S['modelo'], color='k', lw=1.6, label=k('Modelo', 'Model'))
        a.set_title(f"{lab}: {k(*NOME[c])} (WAPE {dec(w[c])}%)", fontsize=10); a.set_ylabel(k(*YL[s]), fontsize=9); a.grid(color='0.92')
        if r == 2: a.set_xlabel(k('Ano', 'Year'))
ax[0, 0].legend(frameon=False, loc='upper left')
fig.tight_layout(); fig.savefig(f'{os.environ.get("FIG", "figuras")}/fig_melhor_pior{"_EN" if EN else ""}.png', dpi=200)
# Figura 4 (colo do utero e pulmao, como na Tabela de S60)
cor = ['#2b74b8', '#3a9a52', '#e08a1e', '#c93a3a']
fig, ax = plt.subplots(1, 2, figsize=(9, 4.3))
tau = np.arange(61)
for a, c in zip(ax, ('colo_utero', 'pulm')):
    for i, x in enumerate(F[c]['sobrevida']):
        S = np.array(x['km'][:61]); sd = np.array(x['km_sd'][:61])
        a.fill_between(tau, 100 * (S - 1.96 * sd), 100 * (S + 1.96 * sd), color=cor[i], alpha=0.25, lw=0)
        a.plot(tau, 100 * np.array(x['modelo'][:61]), color=cor[i], lw=2, label=k('coorte', 'cohort') + f' EC{i+1}')
    a.set_title(k(*NOME[c])); a.set_xticks(range(0, 61, 12)); a.set_ylim(-2, 102)
    a.set_xlabel(k('meses desde a entrada', 'months since entry')); a.set_ylabel(k('vivos (%)', 'alive (%)'))
    for sp in ('top', 'right'): a.spines[sp].set_visible(False)
h, l = ax[0].get_legend_handles_labels()
fig.legend(h, l, loc='lower center', ncol=4, frameon=False, bbox_to_anchor=(0.5, 0.06))
fig.text(0.5, 0.01, k('linha: modelo de coorte;  faixa: Kaplan-Meier com IC de 95% de Greenwood', 'line: cohort model;  band: Kaplan-Meier with 95% Greenwood CI'), ha='center', fontsize=9)
fig.tight_layout(rect=(0, 0.13, 1, 1)); fig.savefig(f'{os.environ.get("FIG", "figuras")}/fig_sobrevida_melhor_pior{"_EN" if EN else ""}.png', dpi=200)
