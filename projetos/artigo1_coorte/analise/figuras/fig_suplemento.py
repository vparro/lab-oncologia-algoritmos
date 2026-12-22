import os
import json, numpy as np, matplotlib, sys; matplotlib.use('Agg'); import matplotlib.pyplot as plt
EN = sys.argv[1] == 'en'; k = lambda pt, en: en if EN else pt; sfx = '_EN' if EN else ''
R = os.environ.get('RES', 'resultados_P'); C = ['colo', 'colo_utero', 'mama', 'prost', 'pulm']
NOME = dict(colo=('Colorretal', 'Colorectal'), colo_utero=('Colo do útero', 'Cervix'), mama=('Mama', 'Breast'), prost=('Próstata', 'Prostate'), pulm=('Pulmão', 'Lung'))
cor = ['#2b74b8', '#3a9a52', '#e08a1e', '#c93a3a']
# perfis
fig, ax = plt.subplots(1, 5, figsize=(15, 3.9), sharey=True)
for a, c in zip(ax, C):
    for p, col in zip(('p1', 'p2', 'p3'), cor[:3] + []):
        d = json.load(open(f'{R}/perfil/perfil_{c}_{p}.json')); P = d['perfil']
        v = np.array([x['valor'] for x in P]); cc = np.array([x['custo'] for x in P]); m = min(cc.min(), d['otimo']['custo'])
        dc = np.maximum(2 * (cc - m), 0.1); x = np.maximum(100 * v, 0.05)
        j = {'p1': '$p_1$ ($G_1\\to G_2$)', 'p2': '$p_2$ ($G_2\\to G_3$)', 'p3': '$p_3$ ($G_3\\to G_4$)'}[p]
        a.plot(x, dc, '-o', ms=2.5, color={'p1': cor[0], 'p2': cor[1], 'p3': cor[3]}[p], lw=1.6, label=j)
    a.set_xscale('log'); a.set_yscale('log'); a.axhline(3.84, ls='--', color='0.3', lw=0.8)
    a.set_title(k(*NOME[c])); a.set_xlabel(k('taxa fixada (% ao mês)', 'fixed rate (% per month)'))
    for sp in ('top', 'right'): a.spines[sp].set_visible(False)
ax[0].set_ylabel(k('aumento do custo ($\\Delta\\chi^2$)', 'cost increase ($\\Delta\\chi^2$)')); ax[0].legend(frameon=False, fontsize=8, loc='upper left')
fig.tight_layout(); fig.savefig(f'{os.environ.get("FIG", "figuras")}/fig_perfis_progressao{sfx}.png', dpi=200)
# sobrevida, cinco canceres
F = {c: json.load(open(f'{R}/p65_figuras_{c}.json')) for c in C}
fig, ax = plt.subplots(1, 5, figsize=(15, 3.8), sharey=True); tau = np.arange(61)
for a, c in zip(ax, C):
    for i, x in enumerate(F[c]['sobrevida']):
        S = np.array(x['km'][:61]); sd = np.array(x['km_sd'][:61])
        a.fill_between(tau, 100 * (S - 1.96 * sd), 100 * (S + 1.96 * sd), color=cor[i], alpha=0.25, lw=0)
        a.plot(tau, 100 * np.array(x['modelo'][:61]), color=cor[i], lw=1.8, label=k('coorte', 'cohort') + f' EC{i+1}')
    a.set_title(k(*NOME[c])); a.set_xticks(range(0, 61, 12)); a.set_xlabel(k('meses desde a entrada', 'months since entry'))
    for sp in ('top', 'right'): a.spines[sp].set_visible(False)
ax[0].set_ylabel(k('vivos (%)', 'alive (%)')); h, l = ax[0].get_legend_handles_labels()
fig.legend(h, l, loc='lower center', ncol=4, frameon=False); fig.tight_layout(rect=(0, 0.08, 1, 1))
fig.savefig(f'{os.environ.get("FIG", "figuras")}/fig_sobrevida_km{sfx}.png', dpi=200)
# ajuste colorretal por coorte
t = 2000 + np.arange(264) / 12; T = dict(O=('Óbitos no mês', 'Deaths per month'), A=('Sobreviventes recentes (fim do mês)', 'Recent survivors (end of month)'), R=('Sobreviventes de longo prazo (fim do mês)', 'Long-term survivors (end of month)'))
fig, ax = plt.subplots(4, 3, figsize=(10, 9.5), sharex=True)
for i in range(4):
    for j, s in enumerate('OAR'):
        a = ax[i, j]; d = F['colo']['coortes'][str(i + 1)][s]
        a.plot(t, d['obs'], '.', ms=2, color='0.5', label=k('registro', 'registry')); a.plot(t, d['modelo'], color=cor[i], lw=1.6, label=k('modelo', 'model'))
        if i == 0: a.set_title(k(*T[s]), fontsize=10)
        if j == 0: a.set_ylabel(k('Coorte', 'Cohort') + f' EC{i+1}\n' + k('pacientes', 'patients'))
        if i == 3: a.set_xlabel(k('ano', 'year'))
        for sp in ('top', 'right'): a.spines[sp].set_visible(False)
ax[0, 0].legend(frameon=False, fontsize=8); fig.tight_layout(); fig.savefig(f'{os.environ.get("FIG", "figuras")}/fig_ajuste_colorretal{sfx}.png', dpi=200)
