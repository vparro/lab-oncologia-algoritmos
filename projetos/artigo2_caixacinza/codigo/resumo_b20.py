"""b20: tabelas legiveis do significado dos estados. Uso: python codigo/resumo_b20.py resultados/b20_estados"""
import os, sys, json, pandas as pd
D = sys.argv[1] if len(sys.argv) > 1 else 'resultados/b20_estados'
CAN = ['colorretal', 'colo_utero', 'mama', 'prostata', 'pulmao']; out = ['# b20: o que significam os estados Q, R e V', '']
tabs = {}
for c in CAN:
    f = os.path.join(D, c, 'resultado.json')
    if not os.path.exists(f): continue
    e = json.load(open(f)).get('estados')
    if not e: continue
    for k in ('vivos_por_ultinfo', 'vivos_calibracao_QR', 'tempo_ultinfo', 'obitos_por_causa', 'nunca_tratados', 'tratados', 'nunca_tratados_por_motivo'):
        if e.get(k): tabs.setdefault(k, []).append(pd.DataFrame(e[k]).assign(cancer=c))
    tabs.setdefault('datas', []).append(pd.DataFrame([dict(cancer=c, D_meses=e.get('D_meses'), frac_dia_mais_comum=e.get('ultinfo_frac_top1_dia_vivos'),
        dias_mais_comuns=', '.join(f'{k} ({v})' for k, v in list(e['ultinfo_dias_mais_frequentes_vivos'].items())[:4]),
        mes_vivos=' '.join(f'{k}:{v}' for k, v in e['ultinfo_mes_calendario']['vivos'].items()), colunas_motivo=', '.join(e['colunas_candidatas']) or 'nenhuma')]))
TIT = {'vivos_por_ultinfo': '1. Vivos: estado no mês da última informação, por ULTINFO (1 vivo com câncer, 2 vivo sem câncer)',
       'vivos_calibracao_QR': '2. Vivos: fração de ULTINFO por faixa da probabilidade de Q ou R',
       'tempo_ultinfo': '3. Tempo da entrada até a última informação: ULTINFO e P(R), P(Q) (regra D)',
       'obitos_por_causa': '4. Óbitos: estado no óbito por causa (3 câncer, 4 outras causas; só o 3 entra no ajuste)',
       'nunca_tratados': '5a. Nunca tratados: estado no fim do seguimento', 'tratados': '5b. Tratados: estado no fim do seguimento',
       'nunca_tratados_por_motivo': '5c. Nunca tratados por motivo do não tratamento', 'datas': '6. Datas da última informação e campos encontrados'}
for k, t in TIT.items():
    if k not in tabs: continue
    T = pd.concat(tabs[k]); cols = ['cancer'] + [c for c in T.columns if c != 'cancer']
    T = T[cols]; T.to_csv(os.path.join(D, f'b20_{k}.csv'), index=False)
    out += [f'## {t}', '', T.round(3).to_markdown(index=False), '']
open(os.path.join(D, 'b20_resumo.md'), 'w').write('\n'.join(out) + '\n'); print('resumo em', D)
