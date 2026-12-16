"""b19: figura dos estoques por estado sob a entrada observada e sob a antecipacao de 20%, e tabela de dez/2021.
Uso: python codigo/figura_b19.py resultados/b19_estoques"""
import os, sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = sys.argv[1] if len(sys.argv) > 1 else 'resultados/b19_estoques'
CAN = ['colorretal', 'colo_utero', 'mama', 'prostata', 'pulmao']
NOME = {'colorretal': 'Colorretal', 'colo_utero': 'Colo do útero', 'mama': 'Mama', 'prostata': 'Próstata', 'pulmao': 'Pulmão'}
GR = [('Espera (E)', ['E'], '#9e9e9e'), ('Doença ativa (G1–G4)', ['G1', 'G2', 'G3', 'G4'], '#c0392b'),
      ('Sem tratamento registrado (V)', ['V'], '#e6a23c'), ('Controlada (Q)', ['Q'], '#2e86c1'), ('Longa permanência (R)', ['R'], '#27ae60')]
CEN = [('real', 'entrada observada'), ('antecipa10', '10% antes'), ('antecipa20', '20% antes'), ('antecipa50', '50% antes'), ('cacon', 'todos em CACON'), ('trat2x', 'tratamento 2x mais rápido')]
ok = [c for c in CAN if os.path.exists(os.path.join(D, c, 'estoques.npz'))]
if not ok: sys.exit('nenhum estoques.npz em ' + D)
fig, ax = plt.subplots(2, len(ok), figsize=(3.4 * len(ok), 6.2), squeeze=False, sharex=True)
lin = []
for j, c in enumerate(ok):
    z = np.load(os.path.join(D, c, 'estoques.npz')); est = list(z['estados']); TA = int(z['TA'])
    meses = np.arange(TA); ano = 2000 + meses / 12; m = meses >= 180
    soma = lambda k, nms: z[k][[est.index(n) for n in nms if n in est]].sum((0, 1))
    base = 0
    for nm, sts, cor in GR:
        y = soma('real', sts); ax[0, j].fill_between(ano[m], base if np.isscalar(base) else base[m], (base + y)[m], color=cor, alpha=.8, lw=0, label=nm); base = base + y
    for nm, sts, cor in GR:
        ax[1, j].plot(ano[m], (soma('antecipa20', sts) - soma('real', sts))[m], color=cor, lw=1.6, label=nm)
    dob = np.cumsum((z['antecipa20'][est.index('obitos_mes')].sum(0) - z['real'][est.index('obitos_mes')].sum(0))[m])
    ax[1, j].plot(ano[m], dob, color='k', ls='--', lw=1.4, label='Óbitos acumulados desde 2015')
    ax[1, j].axhline(0, color='k', lw=.5)
    ax[0, j].set_title(NOME[c], fontsize=10); ax[1, j].set_xlabel('ano', fontsize=8)
    for a_ in ax[:, j]: a_.tick_params(labelsize=7)
    for k, rot in CEN:
        if k not in z.files: continue
        r = dict(cancer=c, cenario=rot)
        for nm, sts, _ in GR: r[nm] = float(soma(k, sts)[TA - 1])
        r['vivos no registro'] = float(sum(soma(k, s)[TA - 1] for _, s, _ in GR))
        r['óbitos 2015 ao fim'] = float(z[k][est.index('obitos_mes')].sum(0)[180:].sum()); lin.append(r)
ax[0, 0].set_ylabel('pacientes no registro\n(entrada observada)', fontsize=8); ax[1, 0].set_ylabel('cenário de 20% menos\nentrada observada', fontsize=8)
h_, l_ = ax[1, 0].get_legend_handles_labels()
fig.legend(h_, l_, loc='lower center', ncol=6, fontsize=7.5, frameon=False); fig.tight_layout(rect=(0, .06, 1, 1))
for ext in ('png', 'pdf'): fig.savefig(os.path.join(D, f'fig_estoques_b19.{ext}'), dpi=200)
T = pd.DataFrame(lin); T.to_csv(os.path.join(D, 'b19_estoques_dez21.csv'), index=False)
R = ['# b19: pacientes por estado em dez/2021 e óbitos de 2015 ao fim', '', T.round(0).to_markdown(index=False)]
open(os.path.join(D, 'b19_resumo.md'), 'w').write('\n'.join(R) + '\n'); print('figura e tabela em', D)
