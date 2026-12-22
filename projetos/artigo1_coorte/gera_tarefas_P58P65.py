"""Tarefas do P58, P63 e P65 do Artigo 1 (21/12/2026), sobre o B10 (resultados_B/b10_gw/ ja rodado).
Mesmas variaveis de ambiente do B10 (variante gw). Saidas em resultados_P/. Blocos:
  P58       cenario de estadiamento + convolucao pelo KM (P63)                     5 tarefas, ~5 min
  P65_rapido figuras 3 e 4, p_j = 0 (AIC/BIC), tendencia/degrau/hospitais, piso    20 tarefas, 2 a 20 min
  P65_perfil perfis de p1, p2 e p3 (etapa_a.py perfil)                              15 tarefas, 30 a 120 min
  P65_sint   recuperacao sintetica sem progressao, 50 series por cancer            25 tarefas, 10 a 40 min
  P65_mg     MC contra MG, sem e com o termo do KM, 10 partidas                    10 tarefas, 10 a 30 min
  P65_remS   regra de remissao S (rodar.py ajuste --remissao S)                    5 tarefas, 2 a 5 min
  P65_deficit discrepancia 2022-23 (so se DADOS_2023=<pasta com as series ate mai/2023>)"""
import os
CAN = ['colo', 'colo_utero', 'mama', 'prost', 'pulm']
ENV = ('CUSTO=P1b REMISSAO=Q N_MESES=264 KEST=264 BLOCO_L=12 KMTERMO=incremento LAMBDA_KM=1 '
       'KMBASE=modelo KMREF=greenwood RESIDUO=centrado')
S = 'resultados_P'
B = {}
add = lambda b, l: B.setdefault(b, []).append(f'mkdir -p {S} && {l}')
p = lambda etapa, c, extra='', env=ENV: f'{env} python p58p65.py {etapa} --cancer {c} {extra}'.strip()
for c in CAN:
    add('P58', p('cenario', c))
    for e in ('figuras', 'zero', 'efeitos', 'piso'): add('P65_rapido', p(e, c))
    for q in ('p1', 'p2', 'p3'):
        add('P65_perfil', f'{ENV} python etapa_a.py perfil --cancer {c} --remissao Q --param {q} --partidas_otimo 20 '
                          f'--dados dados_2021_sem --saida {S}/perfil/perfil_{c}_{q}.json')
    for i in range(0, 50, 10): add('P65_sint', p('sint', c, f'--inicio {i} --n 10'))
    for lam in (0, 1): add('P65_mg', p('mg', c, f'--lam {lam} --partidas 10'))
    add('P65_remS', f'{ENV.replace("REMISSAO=Q", "REMISSAO=S")} python rodar.py ajuste --cancer {c} --dados dados_2021_sem '
                    f'--saida {S}/remS --remissao S --partidas 20')
    d23 = os.environ.get('DADOS_2023')
    if d23:
        add('P65_deficit', p('deficit', c, f'--dados {d23} --partidas 6',
                             env=ENV.replace('N_MESES=264 KEST=264', 'N_MESES=281 KEST=264')))
os.makedirs('tarefas', exist_ok=True); tot = 0
for k, v in B.items():
    open(f'tarefas/{k}.txt', 'w').write('\n'.join(v) + '\n'); tot += len(v); print(f'{k:12s} {len(v):4d} tarefas')
print('total', tot)
