"""Etapa A do plano de validacao do Artigo 1 (23/11/2026): identificabilidade e formulacao.
Propostas de E. Cabral: varredura de W, distribuicao entre inicializacoes, identificabilidade, estimacao conjunta (W = 0).

  A1 (varredura de W + Fisher no otimo):
     python etapa_a.py w      --cancer colo --censura entrada --remissao Q --W 100 --partidas 20 --saida resultados_A/A1/...json
  A2 (perfil de verossimilhanca de um parametro):
     python etapa_a.py perfil --cancer colo --censura entrada --remissao Q --W 100 --param p1 --saida resultados_A/A2/...json

Entradas: so as series mensais agregadas de dados/. Saidas: so agregados (theta, custos, S(60), g)."""
import argparse, json, os, sys, time
import numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import coorte as K

def custo_series(th, dd):
    """Custo so das series (sem o termo de sobrevida): comparavel entre valores de W."""
    W0 = K.W; K.W = 0.0
    try: return 0.5 * float(np.sum(K.residuos(th, dd) ** 2))
    finally: K.W = W0

def saidas(th, dd):
    S = [K.impulso(th, i, 121)[0] for i in range(4)]
    g = [float(K.impulso(th, i, dd.D + 1)[1][dd.D]) for i in range(4)]
    m = K.simula(th, dd)
    wape = {s: float(np.abs(sum(m[i][s][:K.KEST] - dd.Yobs[i][s][:K.KEST] for i in range(1, 5))).sum()
                     / max(sum(dd.Yobs[i][s][:K.KEST] for i in range(1, 5)).sum(), 1)) for s in 'OAR'}
    dS = [float(np.max(np.abs(S[i][:K.H] - dd.SK[i]))) for i in range(4)]
    return dict(S12=[float(x[12]) for x in S], S60=[float(x[60]) for x in S], S120=[float(x[120]) for x in S],
                g=g, wape=wape, dif_S_ident=dS)

def uma_partida(dd, x0, lb, ub):
    return least_squares(lambda x: K.residuos(x, dd), np.clip(x0, lb + 1e-6, ub - 1e-3), bounds=(lb, ub),
                         x_scale='jac', max_nfev=400)

def x_aleatorio(rng, dd):
    x = rng.uniform(0.001, 0.05, 13)
    return np.r_[x, rng.uniform(0.0005, 0.01, 4)] if dd.censura == 'ar' else x

def fisher(r, dd):
    """Aproximacao de Gauss-Newton no otimo: F = J'J / s2, s2 = 2 custo / (n - p).
    Devolve autovalores e autovetores (na escala log dos parametros, para comparar taxas de tamanhos diferentes),
    erros-padrao das taxas e de S(60) e g pelo metodo delta."""
    J = r.jac; n, p = J.shape; s2 = 2 * r.cost / max(n - p, 1); th = r.x
    F = J.T @ J / s2
    Fl = F * np.outer(th, th)                     # d/dlog(theta) = theta * d/dtheta
    ev, V = np.linalg.eigh(Fl)
    cov = np.linalg.pinv(F)
    def grad(fun, h=1e-6):
        f0 = np.array(fun(th)); G = np.zeros((len(f0), p))
        for j in range(p):
            t = th.copy(); t[j] += h; G[:, j] = (np.array(fun(t)) - f0) / h
        return G
    GS = grad(lambda t: [K.impulso(t, i, 61)[0][60] for i in range(4)])
    Gg = grad(lambda t: [K.impulso(t, i, dd.D + 1)[1][dd.D] for i in range(4)])
    return dict(s2=float(s2), n=int(n), p=int(p), autovalores_log=ev.tolist(), autovetores_log=V.T.tolist(),
                ep_theta=np.sqrt(np.clip(np.diag(cov), 0, None)).tolist(),
                ep_S60=np.sqrt(np.clip(np.diag(GS @ cov @ GS.T), 0, None)).tolist(),
                ep_g=np.sqrt(np.clip(np.diag(Gg @ cov @ Gg.T), 0, None)).tolist(),
                no_limite=[bool(x <= 1e-6 or x >= u - 1e-6) for x, u in zip(th, K.limites(dd.censura)[1])])

def etapa_w(a, dd):
    lb, ub = K.limites(dd.censura); rng = np.random.default_rng(1000 + int(a.W)); P = []; best = None
    for s in range(a.partidas):
        t = time.time(); r = uma_partida(dd, x_aleatorio(rng, dd), lb, ub)
        P.append(dict(s=s, custo=float(r.cost), custo_series=custo_series(r.x, dd), theta=r.x.tolist(),
                      nfev=int(r.nfev), seg=time.time() - t, **saidas(r.x, dd)))
        if best is None or r.cost < best.cost: best = r
    return dict(partidas=P, melhor=dict(theta=best.x.tolist(), custo=float(best.cost), fisher=fisher(best, dd)))

def etapa_perfil(a, dd):
    """Fixa o parametro numa grade em torno do otimo e reotimiza os demais (5 partidas: a solucao do ponto vizinho
    da grade, o otimo e 3 aleatorias). A grade vai do otimo para fora, nos dois sentidos (continuacao)."""
    NMv = K.nomes(dd.censura); j = NMv.index(a.param); lb, ub = K.limites(dd.censura)
    rng = np.random.default_rng(7)
    th0, c0 = K.estima(dd, partidas=a.partidas_otimo)                # otimo neste W (6 partidas, como no artigo)
    v0 = th0[j]; top = ub[j]
    if v0 > 1e-5: g = np.geomspace(max(v0 / 30, 1e-5), min(v0 * 30, top), a.n_grade)
    else: g = np.geomspace(1e-5, top, a.n_grade)
    d = np.array([0.0025, 0.005, 0.01, 0.02, 0.04, 0.07, 0.1, 0.15, 0.2])   # passos relativos, finos perto do otimo
    fino = v0 * (1 + np.r_[-d, d]) if v0 > 1e-5 else np.array([])
    grade = np.unique(np.clip(np.r_[0.0, g, v0, fino], 0, top))
    livre = np.arange(len(NMv)) != j
    def fixo(v, ini):
        best = None
        cands = [ini, th0] + [x_aleatorio(rng, dd) for _ in range(a.n_aleat)]
        for x0 in cands:
            r = least_squares(lambda x: K.residuos(np.insert(x, j, v), dd), np.clip(x0[livre], lb[livre] + 1e-6, ub[livre] - 1e-3),
                              bounds=(lb[livre], ub[livre]), x_scale='jac', max_nfev=400)
            if best is None or r.cost < best.cost: best = r
        return np.insert(best.x, j, v), float(best.cost)
    pts = {}
    k0 = int(np.argmin(np.abs(grade - v0)))
    for sentido in (range(k0, len(grade)), range(k0 - 1, -1, -1)):
        ini = th0.copy()
        for k in sentido:
            t = time.time(); th, c = fixo(grade[k], ini); ini = th
            pts[k] = dict(valor=float(grade[k]), custo=c, custo_series=custo_series(th, dd), theta=th.tolist(),
                          seg=time.time() - t, **saidas(th, dd))
    return dict(otimo=dict(theta=th0.tolist(), custo=float(c0), valor=float(v0)), perfil=[pts[k] for k in sorted(pts)])

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('etapa', choices=['w', 'perfil'])
    ap.add_argument('--cancer', required=True, choices=list(K.CANCERES))
    ap.add_argument('--censura', default='entrada', choices=['entrada', 'ar'])
    ap.add_argument('--remissao', default='Q', choices=['Q', 'S'])
    ap.add_argument('--W', type=float, default=100.0)
    ap.add_argument('--partidas', type=int, default=20)
    ap.add_argument('--param', default='p1')
    ap.add_argument('--n_grade', type=int, default=30)
    ap.add_argument('--n_aleat', type=int, default=3)
    ap.add_argument('--partidas_otimo', type=int, default=6)
    ap.add_argument('--dados', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), 'dados'))
    ap.add_argument('--saida', required=True)
    a = ap.parse_args(); T0 = time.time()
    if os.path.exists(a.saida): print('ja feito:', a.saida); sys.exit(0)
    K.W = a.W
    dd = K.Dados(a.cancer, a.dados, a.censura, a.remissao); K.recupera_sobrevida(dd)
    res = etapa_w(a, dd) if a.etapa == 'w' else etapa_perfil(a, dd)
    res.update(args=vars(a), tempo_s=time.time() - T0)
    os.makedirs(os.path.dirname(a.saida) or '.', exist_ok=True)
    tmp = a.saida + '.tmp'; json.dump(res, open(tmp, 'w')); os.replace(tmp, a.saida)
    print(a.etapa, a.cancer, a.censura, a.remissao, 'W', a.W, a.param if a.etapa == 'perfil' else '', 'concluido em %.0f s' % res['tempo_s'])
