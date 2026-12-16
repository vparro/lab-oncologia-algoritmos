"""Resume o bloco b12 (23/11/2026). Uso: python codigo/agrega_b12.py [pasta=resultados/b12_sementes]
b12a (divisao fixa, 10 sementes da rede): mede o acaso do otimizador; o CONJUNTO e a media das 10 redes.
  Como os pacientes de teste sao os mesmos, as grandezas medias sao lineares nas previsoes: S(60) do conjunto
  = media dos S(60) das redes; series do conjunto = media das series; cenarios = media dos totais de obitos.
  (O indice C nao e linear: para o conjunto, reportamos so a media e a faixa das 10 redes.)
b12b (rede fixa, 10 divisoes): mede o acaso de quais pacientes ficam no teste.
Saidas: b12_resumo.md, b12_por_rodada.csv, b12_conjunto.csv, fig_b12.png. So agregados."""
import glob, json, os, sys
import numpy as np, pandas as pd, warnings
warnings.simplefilter("ignore", RuntimeWarning)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

R = sys.argv[1] if len(sys.argv) > 1 else os.path.join('resultados', 'b12_sementes')
rod, conj, cen, por = [], [], [], {}
for f in sorted(glob.glob(os.path.join(R, '*', 'resultado.json'))):
    pasta = os.path.dirname(f); c, tag = os.path.basename(pasta).split('__'); r = json.load(open(f))
    grupo = 'a' if tag.startswith('a_') else 'b'
    x = dict(cancer=c, grupo=grupo, tag=tag, C=r['cindex']['caixa_cinza'], ECE=r['ECE_S60'],
             **{f'vies_S60_EC{s["EC"]}': 100 * (s['modelo'] - s['KM_teste']) for s in r['S60']},
             **{f'WAPE_{k}': 100 * r['wape'][k]['total'] for k in ('O', 'V', 'Rad')},
             CACON_modelo=100 * r.get('ipw_cacon', {}).get('S60_diferenca_modelo', np.nan),
             CACON_IPW=100 * r.get('ipw_cacon', {}).get('S60_diferenca_IPW', np.nan))
    rod.append(x)
    yh, yo = os.path.join(pasta, 'series_modelo.npy'), os.path.join(pasta, 'series_obs.npy')
    por.setdefault((c, grupo), []).append(dict(r=r, yh=np.load(yh) if os.path.exists(yh) else None,
                                               yo=np.load(yo) if os.path.exists(yo) else None))
T = pd.DataFrame(rod)
if T.empty: sys.exit('nenhum resultado em ' + R)
T.to_csv('b12_por_rodada.csv', index=False)

for (c, g), L in sorted(por.items()):
    if g != 'a': continue
    x = dict(cancer=c, n_redes=len(L))
    for s in L[0]['r']['S60']:
        ec = s['EC']; m = np.mean([[t for t in l['r']['S60'] if t['EC'] == ec][0]['modelo'] for l in L])
        x[f'vies_S60_EC{ec}'] = 100 * (m - s['KM_teste'])
    if all(l['yh'] is not None for l in L):
        yh = np.mean([l['yh'] for l in L], 0); Y = L[0]['yo']
        for j, k in enumerate(('O', 'V', 'Rad')):
            x[f'WAPE_{k}'] = 100 * np.abs(yh[j].sum(0) - Y[j].sum(0)).sum() / max(Y[j].sum(), 1)
    x['CACON_modelo'] = 100 * np.nanmean([l['r'].get('ipw_cacon', {}).get('S60_diferenca_modelo', np.nan) for l in L])
    conj.append(x)
    if all('cenarios' in l['r'] for l in L):
        nomes = [cc['cenario'] for cc in L[0]['r']['cenarios']]
        tot = np.array([[cc['obitos_2015_22'] for cc in l['r']['cenarios']] for l in L]).mean(0)
        for k in range(1, len(nomes)):
            cen.append(dict(cancer=c, cenario=nomes[k], d_obitos_pct_conjunto=100 * (tot[k] / tot[0] - 1)))
Cj = pd.DataFrame(conj); Cj.to_csv('b12_conjunto.csv', index=False)

V = [f'vies_S60_EC{i}' for i in range(1, 5)]
dp = T.groupby(['cancer', 'grupo'])[V].std().unstack('grupo')
L = ['# Bloco b12: semente da rede contra divisão treino/teste (W = 0, espera por EC, vigilância)', '',
     'Viés de S(60) = modelo − Kaplan-Meier do teste, em pontos percentuais.', '',
     '## Desvio-padrão do viés de S(60) entre rodadas', '',
     'a = só a semente da rede muda (acaso do otimizador); b = só a divisão muda (acaso da amostra de teste).', '',
     dp.round(2).to_markdown(), '',
     '## Faixa (mín. e máx.) por grupo', '',
     T.groupby(['cancer', 'grupo'])[V + ['C', 'WAPE_O', 'CACON_modelo']].agg(['min', 'max']).round(2).to_markdown(), '']
if len(Cj): L += ['## Conjunto (média das redes do grupo a)', '', Cj.round(2).to_markdown(index=False), '']
if cen:
    L += ['## Cenários do conjunto (variação dos óbitos de 2015 a 2022, %)', '',
          pd.DataFrame(cen).pivot(index='cenario', columns='cancer', values='d_obitos_pct_conjunto').round(2).to_markdown(), '']
open('b12_resumo.md', 'w').write('\n'.join(L))

cs = sorted(T.cancer.unique())
fig, ax = plt.subplots(1, len(cs), figsize=(2.8 * len(cs), 3.4), sharey=True, squeeze=False); ax = ax[0]
for a_, c in zip(ax, cs):
    a_.axhspan(-5, 5, color='#eef3fb'); a_.axhline(0, color='#ccc', lw=1)
    for k, (g, cor, dx) in enumerate((('a', '#2a78d6', -.15), ('b', '#eb6834', .15))):
        t = T[(T.cancer == c) & (T.grupo == g)]
        for i, v in enumerate(V):
            a_.scatter(np.full(len(t), i + 1 + dx), t[v], s=14, color=cor, alpha=.7, lw=0,
                       label=(['só a rede muda', 'só a divisão muda'][k] if i == 0 else None))
    q = Cj[Cj.cancer == c] if len(Cj) else Cj
    if len(q):
        a_.scatter(np.arange(1, 5) - .15, q[V].values[0], marker='D', s=50, facecolor='white', edgecolor='k', zorder=3,
                   label='conjunto (média das redes)')
    a_.set_xticks(range(1, 5), ['EC1', 'EC2', 'EC3', 'EC4']); a_.set_title(c, fontsize=9)
ax[0].set_ylabel('S(60) modelo − KM teste (pontos)'); ax[0].legend(fontsize=7, frameon=False, loc='lower left')
plt.tight_layout(); plt.savefig('fig_b12.png', dpi=140); print('b12_resumo.md gravado')
