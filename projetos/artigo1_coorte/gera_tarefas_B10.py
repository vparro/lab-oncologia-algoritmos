"""Pacote B10 (12/12/2026) do Artigo 1. Refaz o B8 com duas mudancas:
  1. termo de KM em incrementos de -log S por intervalo, pesados pela variancia de Greenwood do intervalo, com o peso
     natural lambda_KM = 1 (KMTERMO=incremento LAMBDA_KM=1), no lugar do termo em niveis com lambda_KM = 0,1;
  2. KM das replicas do bootstrap centrado na sobrevida do modelo (KMBASE=modelo), no lugar do KM observado.
Mesmas tabelas (ate dez/2021, sem censura), 264 meses, blocos de 12. Saidas em resultados_B/b10_<variante>/.
Variantes (as mesmas do B8):
  gw      PRINCIPAL, gerador centrado
  gw_z    gerador z-score                                    [sensibilidade]
  gw_par  Monte Carlo parametrico                            [sensibilidade]
  dir     progressao direta z_k -> z4                        [estrutura alternativa]
  ult     KM com censura na DTULTINFO                        [censura alternativa]
  niv     termo antigo em niveis (lambda 0,1) com KMBASE=modelo: isola o efeito da correcao do KMbase   [ponte com o B8]"""
import os
CAN = ['colo', 'colo_utero', 'mama', 'prost', 'pulm']
NOVO = 'KMTERMO=incremento LAMBDA_KM=1 KMBASE=modelo KMREF=greenwood'
VAR = {'gw': f'{NOVO} RESIDUO=centrado',
       'gw_z': f'{NOVO} RESIDUO=zscore',
       'gw_par': f'{NOVO} RESIDUO=parametrico',
       'dir': f'{NOVO} RESIDUO=centrado PROG=direto',
       'ult': f'{NOVO} RESIDUO=centrado KM_DIR=dados_km_ultinfo',
       'niv': 'KMTERMO=nivel LAMBDA_KM=0.1 KMBASE=modelo KMREF=greenwood RESIDUO=centrado'}
B = {}
add = lambda b, l: B.setdefault(b, []).append(l)
def cmd(v, etapa, c, extra=''):
    s = f'resultados_B/b10_{v}'
    return (f'mkdir -p {s} && CUSTO=P1b REMISSAO=Q N_MESES=264 KEST=264 BLOCO_L=12 {VAR[v]} '
            f'python rodar.py {etapa} --cancer {c} --dados dados_2021_sem --saida {s} --remissao Q {extra}').strip()
for c in CAN:
    for v in VAR: add('B10_ajuste', cmd(v, 'ajuste', c, '--partidas 20'))
for c in CAN:
    for i in range(0, 500, 50): add('B10_boot', cmd('gw', 'bootstrap', c, f'--inicio {i} --n 50'))
    for v in ('gw_z', 'dir', 'ult', 'niv'):
        for i in range(0, 200, 50): add('B10_boot', cmd(v, 'bootstrap', c, f'--inicio {i} --n 50'))
    for v in ('gw', 'gw_z', 'gw_par'):
        for i in (0, 25): add('B10_vies', cmd(v, 'vies', c, f"--cenario 'realista' --inicio {i} --n 25"))
    for v in ('gw', 'dir', 'ult'):
        for j in (24, 36, 60, 96, 120): add('B10_validacao', cmd(v, 'validacao', c, f'--janela {j}'))
    for r in range(100): add('B10_cobertura', cmd('gw', 'cobertura', c, f'--serie {r} --B 200'))
    for v in ('gw_z', 'gw_par'):
        for r in range(30): add('B10_cobertura', cmd(v, 'cobertura', c, f'--serie {r} --B 200'))
os.makedirs('tarefas', exist_ok=True); tot = 0
for k, v in B.items():
    open(f'tarefas/{k}.txt', 'w').write('\n'.join(v) + '\n'); tot += len(v); print(f'{k:14s} {len(v):5d} tarefas')
print('total', tot)
