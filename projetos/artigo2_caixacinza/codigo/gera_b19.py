"""b19: uma tarefa por cancer, sem treino: carrega a rede da rodada principal (final_a15_sr) e calcula os estoques.
Uso: python codigo/gera_b19.py [resultados]"""
import os, sys, json, shlex
RAIZ = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
RES = sys.argv[1] if len(sys.argv) > 1 else os.path.join(RAIZ, 'resultados')
NAO = {'saida', 'carrega_rede', 'raiz', 'ini'}
cli = lambda a: ' '.join(shlex.quote(x) for k, v in a.items() if k not in NAO and v not in (None, '') for x in (f'--{k}', str(v)))
lin = []
for c in ['colorretal', 'colo_utero', 'mama', 'prostata', 'pulmao']:
    pa = os.path.join(RES, 'final_a15_sr', f'{c}__principal'); f = os.path.join(pa, 'resultado.json'); w = os.path.join(pa, 'redeB.pt')
    if not (os.path.exists(f) and os.path.exists(w)): print('AVISO: falta', f, 'ou', w); continue
    a = json.load(open(f))['args']
    if a.get('fim') is None: a['fim'] = 263
    if a.get('vigil') is None: a['vigil'] = 1
    a.update(cenarios=1, verifica=0, figuras=0)
    lin.append(f'--saida resultados/b19_estoques/{c} --carrega_rede {os.path.relpath(w, os.path.join(RES, ".."))} ' + cli(a))
os.makedirs(os.path.join(RAIZ, 'tarefas'), exist_ok=True)
open(os.path.join(RAIZ, 'tarefas', 'b19_estoques.txt'), 'w').write('\n'.join(lin) + '\n'); print(len(lin), 'tarefas')
