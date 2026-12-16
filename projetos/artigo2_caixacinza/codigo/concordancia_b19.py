"""b19b: concordancia entre o modelo e o Kaplan-Meier, como dois estimadores do mesmo S(t).
Le resultados/b19_estoques/<c>/resultado.json (bloco 'concordancia': bootstrap pareado dos pacientes de teste).
Se existirem resultados/final_a15_sr/<c>__bootKK/resultado.json, soma a variancia do treino do modelo (S60 por EC entre os bootstraps).
Equivalencia (TOST, 90%): a diferenca e equivalente a zero se o intervalo de 90% cabe em +-margem (padrao 3 pp; MARGEM=2 muda).
Uso: python codigo/concordancia_b19.py resultados"""
import os, sys, json, glob, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
RES = sys.argv[1] if len(sys.argv) > 1 else 'resultados'; OUT = os.path.join(RES, 'b19_estoques'); MG = float(os.environ.get('MARGEM', '3'))
CAN = ['colorretal', 'colo_utero', 'mama', 'prostata', 'pulmao']
NOME = {'colorretal': 'Colorretal', 'colo_utero': 'Colo do útero', 'mama': 'Mama', 'prostata': 'Próstata', 'pulmao': 'Pulmão'}
lin = []
for c in CAN:
    f = os.path.join(OUT, c, 'resultado.json')
    if not os.path.exists(f): continue
    r = json.load(open(f)); cc = r.get('concordancia', [])
    vb = {}
    for g in glob.glob(os.path.join(RES, 'final_a15_sr', f'{c}__boot*', 'resultado.json')):
        try:
            for x in json.load(open(g))['S60']: vb.setdefault(x['EC'], []).append(x['modelo'])
        except Exception: pass
    for x in cc:
        x = dict(x, cancer=c); var_tr = np.var(vb[x['EC']], ddof=1) if (x['mes'] == 60 and len(vb.get(x['EC'], [])) >= 5) else 0.
        se = np.sqrt(x['dif_se_boot'] ** 2 + var_tr); x['var_treino_incluida'] = var_tr > 0
        if var_tr > 0:   # intervalo normal com a variancia do treino somada
            x['lo95'], x['hi95'], x['lo90'], x['hi90'] = x['dif'] - 1.96 * se, x['dif'] + 1.96 * se, x['dif'] - 1.645 * se, x['dif'] + 1.645 * se
        else:
            x['lo95'], x['hi95'], x['lo90'], x['hi90'] = x['dif_q025'], x['dif_q975'], x['dif_q05'], x['dif_q95']
        x['se_total'] = se; x['z'] = x['dif'] / se if se > 0 else np.nan
        x['inclui_zero'] = x['lo95'] <= 0 <= x['hi95']; x['equivalente'] = (x['lo90'] > -MG / 100) and (x['hi90'] < MG / 100)
        x['leitura'] = 'concordam' if x['inclui_zero'] and x['equivalente'] else ('equivalentes, com diferença pequena' if x['equivalente'] else ('sem evidência de diferença, intervalo largo' if x['inclui_zero'] else 'discordam'))
        lin.append(x)
T = pd.DataFrame(lin)
if T.empty: sys.exit('sem bloco concordancia')
T.to_csv(os.path.join(OUT, 'b19_concordancia.csv'), index=False)
t60 = T[T.mes == 60].copy()
fig, ax = plt.subplots(figsize=(6.4, 0.32 * len(t60) + 1.2)); y = np.arange(len(t60))[::-1]
ax.axvspan(-MG, MG, color='#e8f4e8', zorder=0, label=f'margem de equivalência (±{MG:g} pp)'); ax.axvline(0, color='k', lw=.6)
cor = {'concordam': '#27ae60', 'equivalentes, com diferença pequena': '#2e86c1', 'sem evidência de diferença, intervalo largo': '#e6a23c', 'discordam': '#c0392b'}
for yi, (_, x) in zip(y, t60.iterrows()):
    ax.plot([100 * x.lo95, 100 * x.hi95], [yi, yi], color=cor[x.leitura], lw=2); ax.plot(100 * x.dif, yi, 'o', color=cor[x.leitura], ms=4)
ax.set_yticks(y); ax.set_yticklabels([f"{NOME[x.cancer]} EC{x.EC} (n={x.n})" for _, x in t60.iterrows()], fontsize=7)
ax.set_xlabel('modelo − Kaplan-Meier em S(60), pp (IC 95% do bootstrap pareado)', fontsize=8); ax.tick_params(labelsize=7)
for k, v in cor.items(): ax.plot([], [], color=v, lw=2, label=k)
ax.legend(fontsize=6.5, loc='lower right', frameon=False); fig.tight_layout()
for ext in ('png', 'pdf'): fig.savefig(os.path.join(OUT, f'fig_concordancia_b19.{ext}'), dpi=200)
R = [f'# b19b: concordância modelo × KM em S(60) (margem ±{MG:g} pp)', '', '| câncer | EC | n | KM | modelo | dif (pp) | IC95 | equivalente | leitura |', '|---|---|---|---|---|---|---|---|---|']
for _, x in t60.iterrows():
    R.append(f"| {x.cancer} | {x.EC} | {x.n} | {100*x.KM:.1f} | {100*x.modelo:.1f} | {100*x.dif:+.1f} | [{100*x.lo95:+.1f}; {100*x.hi95:+.1f}] | {'sim' if x.equivalente else 'não'} | {x.leitura} |")
R += ['', 'Contagem: ' + ', '.join(f'{k}: {v}' for k, v in t60.leitura.value_counts().items())]
open(os.path.join(OUT, 'b19_concordancia.md'), 'w').write('\n'.join(R) + '\n'); print('\n'.join(R[-1:]))
