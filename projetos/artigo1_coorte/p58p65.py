"""P58, P63 e P65 do Artigo 1 (21/12/2026), sobre o lote B10 (theta e bootstrap ja rodados em resultados_B/b10_gw/).
Le so agregados e grava so agregados (JSON) em resultados_P/. Rode com as variaveis de ambiente do B10
(gera_tarefas_P58P65.py ja monta as linhas). Etapas, todas por cancer:

  cenario   P58 + P63: cenario hipotetico de estadiamento a partir de jan/2015 (piora, melhora e antecipa; 10% e 20%),
            com os 500 theta do bootstrap, o piso de ruido e a convolucao pelo KM
  figuras   dados das Figuras 3 e 4 (series totais observadas e do modelo; sobrevida do modelo e KM)
  zero      p1, p2 e p3 fixados em zero com V e phi fixos: Delta chi2, AIC e BIC
  sint      recuperacao sintetica sem progressao (--inicio, --n series)
  mg        modelo por estado latente (so os 3 totais), sem e com o termo do KM (--lam 0 ou 1), 10 partidas
  efeitos   tendencia linear, degrau em 2008 e hospitais ativos nas taxas de obito; validacao da tendencia (ate abr/2018, 44 meses)
  piso      piso de ruido da validacao temporal (le resultados_B/b10_gw/val_*.jsonl)
  deficit   discrepancia de 2022-2023: ajuste ate dez/2019 e previsao ate mai/2023 (precisa de dados ate mai/2023; N_MESES=281)
"""
import argparse, glob, json, os, sys, time
import numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import coorte as K

K0 = 180                      # jan/2015 (mes 0 = jan/2000)
FR = (0.10, 0.20)             # fracao deslocada
NB = 2000                     # sorteios do piso de ruido

# ---------------------------------------------------------------- utilitarios
def carrega(a, dados=None):
    dd = K.Dados(a.cancer, dados or a.dados, 'entrada', a.remissao)
    K._carrega_km(dd)
    return dd

def ajuste_b10(a):
    aj = json.load(open(os.path.join(a.b10, f'ajuste_{a.cancer}_entrada.json')))
    return np.array(aj['theta'])

def fixa_V(th, dd, a=0, b=None):
    """V e phi no theta dado (estado final da reponderacao do P1b)."""
    b = K.KEST if b is None else b
    dd._V = K._variancias(th, dd); dd._phi = K._pearson_phi(th, dd, a, b)

def custo(th, dd, a=0, b=None):
    b = K.KEST if b is None else b
    return 0.5 * float(np.sum(K.residuos(th, dd, a, b) ** 2))

def ls_fixo(dd, inicio, fixos=None, a=0, b=None, aleat=0, seed=0, max_nfev=600):
    """Minimos quadrados com V e phi fixos (como nos perfis); fixos = {nome: valor}. Devolve theta e custo."""
    b = K.KEST if b is None else b; fixos = fixos or {}
    livre = np.array([n not in fixos for n in K.NM]); lb, ub = K.LB[livre], K.UB[livre]
    def cheio(x):
        t = np.array(inicio, float).copy(); t[livre] = x
        for k, v in fixos.items(): t[K.NM.index(k)] = v
        return t
    rng = np.random.default_rng(seed); best = None
    for s in range(1 + aleat):
        x0 = np.array(inicio)[livre] if s == 0 else rng.uniform(0.001, 0.05, 13)[livre]
        r = least_squares(lambda x: K.residuos(cheio(x), dd, a, b), np.clip(x0, lb + 1e-6, ub - 1e-3),
                          bounds=(lb, ub), x_scale='jac', max_nfev=max_nfev)
        if best is None or r.cost < best.cost: best = r
    return cheio(best.x), float(best.cost)

def irls(dd, x0, a=0, b=None, passos=4, max_nfev=400):
    """Reponderacao do P1b a partir de um ponto: V e phi recalculados a cada passo; devolve theta, custo com V e phi finais."""
    b = K.KEST if b is None else b; th = np.array(x0, float)
    dd._phi = dict(O=1., A=1., R=1.)
    for _ in range(passos):
        dd._V = K._variancias(th, dd)
        r = least_squares(lambda x: K.residuos(x, dd, a, b), np.clip(th, K.LB + 1e-6, K.UB - 1e-3),
                          bounds=(K.LB, K.UB), x_scale='jac', max_nfev=max_nfev)
        th = r.x; fixa_V(th, dd, a, b)
    return th, custo(th, dd, a, b)

S_mod = lambda th, T=121: [K.impulso(np.array(th), i, T)[0] for i in range(4)]
S60 = lambda th: [100 * float(s[60]) for s in S_mod(th, 61)]
tot = lambda m, s, sl=slice(None): sum(m[i][s][sl] for i in range(1, 5))
wape = K.wape

def km(dd, i, T):
    """KM 'fim' da coorte i (0..3) e desvio, estendidos ate T meses com o risco medio dos ultimos 12 meses."""
    S = np.array(dd._KMJ['fim'][str(i + 1)]['S'], float); sd = np.array(dd._KMJ['fim'][str(i + 1)]['sd'], float)
    if len(S) < T:
        h = 1 - (S[-1] / max(S[-13], 1e-12)) ** (1 / 12)
        ext = S[-1] * (1 - h) ** np.arange(1, T - len(S) + 1)
        S = np.r_[S, ext]; sd = np.r_[sd, np.full(T - len(sd), sd[-1])]
    return S[:T], sd[:T]

def grava(a, nome, obj):
    os.makedirs(a.saida, exist_ok=True); f = os.path.join(a.saida, nome)
    json.dump(obj, open(f + '.tmp', 'w'), default=float); os.replace(f + '.tmp', f); print('gravado', f)

# ---------------------------------------------------------------- P58 + P63: cenario de estadiamento
def entradas_cenario(U, tipo, f):
    """U: 4 x N (EC1..EC4). Mesmo total de entradas em todo mes; so a partir de K0."""
    V = U.copy(); k = slice(K0, None)
    if tipo == 'piora':        # fracao f de EC1 e EC2 passa a chegar em EC3
        m = f * (U[0, k] + U[1, k]); V[0, k] *= 1 - f; V[1, k] *= 1 - f; V[2, k] += m
    elif tipo == 'melhora':    # fracao f de EC3 passa a chegar em EC1/EC2, na proporcao observada entre eles no mes
        m = f * U[2, k]; s = U[0, k] + U[1, k]; w = np.where(s > 0, U[0, k] / np.maximum(s, 1e-12), 0.5)
        V[2, k] -= m; V[0, k] += m * w; V[1, k] += m * (1 - w)
    elif tipo == 'antecipa':   # fracao f de EC2, EC3 e EC4 chega um estadiamento antes (como no Artigo 2)
        for j in (1, 2, 3):
            m = f * U[j, k]; V[j, k] -= m; V[j - 1, k] += m
    return V

def saidas_sim(th, dd, U):
    U0 = dd.U; dd.U = U
    try: m = K.simula(th, dd)
    finally: dd.U = U0
    return m

def conv_km(U, S):
    """Obitos e vivos esperados pela convolucao das entradas com o KM (sem modelo de estados).
    Mesma convencao do modelo: quem entra no mes k pode morrer a partir do mes k+1."""
    N = U.shape[1]; O = np.zeros(N); A = np.zeros(N)
    for i in range(4):
        q = np.r_[0., S[i][:-1] - S[i][1:]][:N]                     # q[a] = S(a-1) - S(a), a >= 1
        O += np.convolve(U[i], q)[:N]; A += np.convolve(U[i], S[i][:N])[:N]
    return O, A

def etapa_cenario(a):
    dd = carrega(a); th0 = ajuste_b10(a); N = K.N; ult = N - 1
    B = []
    for f in sorted(glob.glob(os.path.join(a.b10, f'boot_{a.cancer}_entrada_[0-9]*.jsonl'))):
        B += [np.array(json.loads(l)['theta']) for l in open(f) if l.strip()]
    print('bootstrap:', len(B), 'replicas')
    CEN = [(t, f) for t in ('piora', 'melhora', 'antecipa') for f in FR]
    UC = {(t, f): entradas_cenario(dd.U, t, f) for t, f in CEN}
    def resumo(th):
        mb = saidas_sim(th, dd, dd.U); r = {}
        base = dict(O=float(tot(mb, 'O', slice(K0, N)).sum()), A=float(tot(mb, 'A')[ult]), R=float(tot(mb, 'R')[ult]))
        for c in CEN:
            m = saidas_sim(th, dd, UC[c])
            r[c] = dict(O=float(tot(m, 'O', slice(K0, N)).sum()) - base['O'], A=float(tot(m, 'A')[ult]) - base['A'],
                        R=float(tot(m, 'R')[ult]) - base['R'])
        return base, r, mb
    t = time.time(); base0, d0, mb0 = resumo(th0)
    DB = [resumo(th)[1] for th in B]; print('simulacoes em %.0f s' % (time.time() - t))
    # piso de ruido do cenario base (mesma variancia do custo): obitos acumulados 2015-2021 e estoque em dez/2021
    fixa_V(th0, dd); V = dd._V; phi = dd._phi
    vO = phi['O'] * sum(V[i]['O'] for i in range(1, 5))
    P = K._impulsos(th0, dd)
    vA = phi['A'] * sum(np.convolve(dd.U[i - 1], P[i]['A'] * (1 - P[i]['A']))[:N] for i in range(1, 5))
    piso = dict(O_acum_sd=float(np.sqrt(vO[K0:].sum())), A_dez2021_sd=float(np.sqrt(vA[ult])), phi=phi)
    # P63: convolucao pelo KM, com 500 curvas de KM sorteadas com o ruido de Greenwood (passeio em log S)
    S_km = [km(dd, i, N + 1) for i in range(4)]; rng = np.random.default_rng(6300)
    def km_sorteio():
        out = []
        for S, sd in S_km:
            g = (sd / np.maximum(S, 1e-6)) ** 2; dg = np.maximum(np.diff(np.r_[0, g]), 0)
            out.append(np.clip(S * np.exp(np.cumsum(rng.normal(0, 1, len(dg)) * np.sqrt(dg))), 0, 1))
        return out
    def resumo_km(S):
        Ob, Ab = conv_km(dd.U, S); r = {}
        for c in CEN:
            O, A = conv_km(UC[c], S); r[c] = dict(O=float(O[K0:].sum() - Ob[K0:].sum()), A=float(A[ult] - Ab[ult]))   # A aqui = todos os vivos
        return r, Ob, Ab
    dk0, Okm, Akm = resumo_km([s for s, _ in S_km]); DK = [resumo_km(km_sorteio())[0] for _ in range(len(B) or 500)]
    out = dict(cancer=a.cancer, n_boot=len(B), base=base0, piso=piso, cenarios=[],
               base_km=dict(O=float(Okm[K0:].sum()), vivos=float(Akm[ult])),
               O_obs_2015_2021=float(tot(dd.Yobs, 'O', slice(K0, N)).sum()), A_obs_dez2021=float(tot(dd.Yobs, 'A')[ult]))
    for c in CEN:
        rec = dict(tipo=c[0], fracao=c[1], deslocados=float((dd.U - UC[c])[:, K0:].clip(0).sum()))
        for s in ('O', 'A', 'R'):
            v = d0[c][s]; bb = np.array([x[c][s] for x in DB]) if DB else np.array([v])
            lo, hi = np.percentile(bb, [2.5, 97.5])
            rec[s] = dict(dif=v, ic_basico=[2 * v - hi, 2 * v - lo], ic_perc=[lo, hi], sd_boot=float(bb.std()))
        for s in ('O', 'A'):
            v = dk0[c][s]; bb = np.array([x[c][s] for x in DK]); lo, hi = np.percentile(bb, [2.5, 97.5])
            rec[{'O': 'O_km', 'A': 'vivos_km'}[s]] = dict(dif=v, ic_basico=[2 * v - hi, 2 * v - lo])
        rec['vivos_modelo'] = rec['A']['dif'] + rec['R']['dif']   # comparavel com vivos_km (o KM nao separa A de R)
        rec['O']['razao_piso'] = abs(rec['O']['dif']) / piso['O_acum_sd']
        rec['A']['razao_piso'] = abs(rec['A']['dif']) / piso['A_dez2021_sd']
        rec['O_modelo_menos_km'] = rec['O']['dif'] - rec['O_km']['dif']
        out['cenarios'].append(rec)
    # series mensais para a figura (theta pontual): observado, base, cenarios; faixa do piso mensal
    ser = dict(meses=list(range(N)), obs=tot(dd.Yobs, 'O').tolist(), base=tot(mb0, 'O').tolist(),
               piso_sd=np.sqrt(vO).tolist(), base_km=Okm.tolist())
    for c in CEN:
        ser[f'{c[0]}_{int(100 * c[1])}'] = tot(saidas_sim(th0, dd, UC[c]), 'O').tolist()
        ser[f'{c[0]}_{int(100 * c[1])}_km'] = conv_km(UC[c], [s for s, _ in S_km])[0].tolist()
    out['series'] = ser
    grava(a, f'p58_{a.cancer}.json', out)

# ---------------------------------------------------------------- P65: Figuras 3 e 4
def etapa_figuras(a):
    dd = carrega(a); th = ajuste_b10(a); m = K.simula(th, dd); N = K.N
    out = dict(cancer=a.cancer, theta=th.tolist(), series={}, coortes={}, sobrevida=[])
    for s in 'OAR':
        y, yh = tot(dd.Yobs, s), tot(m, s)
        out['series'][s] = dict(obs=y.tolist(), modelo=yh.tolist(), wape=100 * wape(y, yh))
    for i in range(1, 5):
        out['coortes'][i] = {s: dict(obs=dd.Yobs[i][s].tolist(), modelo=m[i][s].tolist(), wape=100 * wape(dd.Yobs[i][s], m[i][s])) for s in 'OAR'}
    Sm = S_mod(th, 121)
    for i in range(4):
        S, sd = km(dd, i, 121)
        out['sobrevida'].append(dict(modelo=Sm[i].tolist(), km=S.tolist(), km_sd=sd.tolist(),
                                     dif_max_0_60=100 * float(np.max(np.abs(Sm[i][:61] - S[:61]))),
                                     S60=100 * float(Sm[i][60]), KM60=100 * float(S[60])))
    grava(a, f'p65_figuras_{a.cancer}.json', out)

# ---------------------------------------------------------------- P65: p_j = 0 (perfis no zero, AIC e BIC)
def etapa_zero(a):
    dd = carrega(a); th0 = ajuste_b10(a); fixa_V(th0, dd)
    thc, c0 = ls_fixo(dd, th0)                         # polimento com V e phi fixos (mesma base para os Delta chi2)
    n = 12 * (K.KEST - 1)
    out = dict(cancer=a.cancer, custo_completo=c0, n=n, lnn=float(np.log(n)), S60_completo=S60(thc), theta=thc.tolist(), zero={})
    for p in ('p1', 'p2', 'p3'):
        th, c = ls_fixo(dd, thc, {p: 0.0}, aleat=1)
        d = 2 * (c - c0)
        out['zero'][p] = dict(estimativa=float(thc[K.NM.index(p)]), dchi2=d, dAIC=d - 2, dBIC=d - np.log(n),
                              S60=S60(th), dS60_max=float(np.max(np.abs(np.array(S60(th)) - S60(thc)))), theta=th.tolist())
    grava(a, f'p65_zero_{a.cancer}.json', out)

# ---------------------------------------------------------------- P65: recuperacao sintetica sem progressao
def km_replica(dd, rng):
    """KM da replica = sobrevida do gerador x exp(passeio com a variancia de Greenwood), como em coorte.reestima."""
    dd.KMS = []
    for i in range(4):
        g = (dd.KMsd[i] / np.maximum(dd.KMS0[i], 1e-6)) ** 2; dg = np.maximum(np.diff(np.r_[0, g]), 0)
        dd.KMS.append(np.clip(dd.KMbase[i] * np.exp(np.cumsum(rng.normal(0, 1, len(dg)) * np.sqrt(dg))), 0, 1))

def etapa_sint(a):
    dd = carrega(a); th0 = ajuste_b10(a); fixa_V(th0, dd)
    thg, _ = ls_fixo(dd, th0, {'p1': 0., 'p2': 0., 'p3': 0.}, aleat=1)   # gerador: melhor ajuste sem progressao
    mg = K.simula(thg, dd); RES = K.residuos_bootstrap(dd, mg, thg); Vg = K._variancias(thg, dd)
    dd.KMbase = [K.impulso(thg, i, K.H + 1)[0][1:K.H + 1] for i in range(4)]
    ini1 = thg.copy(); ini1[:3] = 0.001                                   # gerador com progressao pequena
    arq = os.path.join(a.saida, f'p65_sint_{a.cancer}_{a.inicio:03d}.jsonl'); os.makedirs(a.saida, exist_ok=True)
    feitos = set()
    if os.path.exists(arq): feitos = {json.loads(l)['r'] for l in open(arq) if l.strip()}
    for r in range(a.inicio, a.inicio + a.n):
        if r in feitos: continue
        t = time.time(); rng = np.random.default_rng(70000 + r)
        Y = K.serie_sintetica(mg, RES, K.blocos(rng), Vg, rng); km_replica(dd, rng); K.usa_series(dd, Y)
        best = None
        for x0 in (ini1, th0):
            th, _ = irls(dd, x0, passos=2)
            th, c = ls_fixo(dd, th)                                       # custo com V e phi do proprio ajuste
            if best is None or c < best[1]: best = (th, c, dd._V, dict(dd._phi))
        th, c, dd._V, dd._phi = best
        rec = dict(r=r, custo=c, S60=S60(th), theta=th.tolist(), gerador=thg.tolist())
        for p in ('p3', 'p2'):
            thz, cz = ls_fixo(dd, th, {p: 0.}, aleat=1); rec[f'dchi2_{p}'] = 2 * (cz - c)
        rec['sec'] = time.time() - t
        K.restaura(dd); dd.KMS = [k.copy() for k in dd.KMS0]
        with open(arq, 'a') as f: f.write(json.dumps(rec, default=float) + '\n')
        print(r, 'dchi2 p3 %.2f p2 %.2f' % (rec['dchi2_p3'], rec['dchi2_p2']), '%.0f s' % rec['sec'])

# ---------------------------------------------------------------- P65: MC contra MG
def etapa_mg(a):
    dd = carrega(a); th0 = ajuste_b10(a); lam = a.lam
    def res_mg(th, dd, a_=0, b=K.KEST):
        m = K.simula(th, dd); r = []; a1 = max(a_, 1)
        for s in 'OAR':
            y, yh = tot(dd.Y, s), tot(m, s)
            if s != 'O': y, yh = np.diff(y, prepend=0.0), np.diff(yh, prepend=0.0)
            Vt = sum(dd._V[i][s] for i in range(1, 5))
            r.append((yh[a1:b] - y[a1:b]) / np.sqrt(dd._phi[s] * Vt[a1:b]))
        if lam > 0:
            for i in range(4):
                Sm = np.maximum(K.impulso(th, i, K.H + 1)[0][:K.H + 1], 1e-12); So = np.maximum(np.r_[1., dd.KMS[i]], 1e-12)
                Lm, Lo, G = -np.log(Sm[K.BORDAS]), -np.log(So[K.BORDAS]), dd.KMG[i][K.BORDAS]
                r.append(np.sqrt(lam) * (np.diff(Lm) - np.diff(Lo)) / np.sqrt(np.maximum(np.diff(G), 1e-8)))
        return np.concatenate(r)
    def phi_mg(th, dd, a_, b):
        m = K.simula(th, dd); a1 = max(a_, 1); phi = {}
        for s in 'OAR':
            y, yh = tot(dd.Y, s), tot(m, s)
            if s != 'O': y, yh = np.diff(y, prepend=0.0), np.diff(yh, prepend=0.0)
            Vt = sum(dd._V[i][s] for i in range(1, 5))
            phi[s] = max(float(np.mean(((yh[a1:b] - y[a1:b]) / np.sqrt(Vt[a1:b])) ** 2)), 1e-3)
        return phi
    K._res_p1b, K._pearson_phi = res_mg, phi_mg
    rng = np.random.default_rng(800 + int(10 * lam)); P = []
    KM60 = [100 * float(km(dd, i, 61)[0][60]) for i in range(4)]
    def avalia(th):
        m = K.simula(th, dd); s = S60(th)
        return dict(S60=s, dKM=[x - k for x, k in zip(s, KM60)], pior_dKM=float(max(abs(x - k) for x, k in zip(s, KM60))),
                    wape_O_total=100 * wape(tot(dd.Yobs, 'O'), tot(m, 'O')),
                    wape_O_coorte=[100 * wape(dd.Yobs[i]['O'], m[i]['O']) for i in range(1, 5)])
    for s in range(a.partidas):
        t = time.time(); x0 = th0 if s == 0 else rng.uniform(0.001, 0.05, 13)
        th, c = irls(dd, x0, passos=4)
        P.append(dict(partida=s, custo=c, theta=th.tolist(), sec=time.time() - t, **avalia(th)))
        print('partida', s, 'custo %.1f' % c, 'pior dKM %.1f' % P[-1]['pior_dKM'])
    k = int(np.argmin([p['custo'] for p in P])); S = np.array([p['S60'] for p in P])
    out = dict(cancer=a.cancer, lam=lam, MC=avalia(th0), MG=P[k], partidas=P,
               variacao_partidas=float((S.max(0) - S.min(0)).max()))
    grava(a, f'p65_mg_{a.cancer}_lam{lam:g}.json', out)

# ---------------------------------------------------------------- P65: tendencia, degrau 2008 e hospitais
def simula_ef(th, dd, ef):
    """coorte.simula (censura lida) com as taxas de obito (mu, muQ, muR) multiplicadas por ef[k] no mes k.
    A sobrevida do KM e g usam as taxas-base (ef = 1)."""
    p, mu, r, mq, mR = K.par(th); out = {}; regS = getattr(dd, 'remissao', 'Q') == 'S'
    for i in range(4):
        Si, Qi = K.impulso(th, i, dd.D + 1); g = Si[dd.D] if regS else Qi[dd.D]
        z = np.zeros(4); Q = 0.; R = 0.; N = K.N
        A = np.zeros(N); Rs = np.zeros(N); O = np.zeros(N)
        for k in range(N):
            e = ef[k]; obitos = e * (mu @ z + mq * Q + mR * R); pr = p * z
            Qn = Q * (1 - e * mq) + r @ z
            zn = z * (1 - e * mu - p - r); K._progride(zn, pr)
            Rn = R * (1 - e * mR); zn[i] += dd.U[i, k]
            n = z.sum() + Q; tt = n + R; c = dd.C[i, k]
            cR = c * R / tt if tt > 0 else 0.; cD = c - cR
            if n > 0: zn -= cD * z / n; Qn -= cD * Q / n
            else: zn[i] -= cD
            Rn -= cR
            if k >= dd.D:
                tr = g * dd.U[i, k - dd.D]
                if not regS: Qn -= tr
                else:
                    nn = zn.sum() + Qn; tr = min(tr, max(nn, 0.))
                    if nn > 0: zn = zn - tr * zn / nn; Qn -= tr * Qn / nn
                Rn += tr
            z, Q, R = zn, Qn, Rn; A[k] = z.sum() + Q; Rs[k] = R; O[k] = obitos
        out[i + 1] = dict(A=A, R=Rs, O=O, C=dd.C[i].copy(), g=g)
    return out

def hospitais(a, N):
    f = os.path.join(a.hosp, f'{a.cancer}.csv')
    if os.path.exists(f):
        import pandas as pd
        d = pd.read_csv(f); h = d[[c for c in d.columns if 'hosp' in c.lower()][0]].values[:N].astype(float)
    else:
        import pandas as pd
        d = pd.read_excel(os.path.join(a.dados, f'{a.cancer}_ec1.xlsx')).iloc[:N]
        col = [c for c in d.columns if 'hosp' in str(c).lower()]
        if not col: return None
        h = d[col[0]].values.astype(float)
    h = np.convolve(np.r_[np.full(11, h[0]), h], np.ones(12) / 12, 'valid')[:N]   # media movel de 12 meses
    return (h - h.mean()) / h.std()

def ajusta_ef(dd, th0, h, a=0, b=None):
    """theta (13) + c, com V e phi fixos; taxas de obito x exp(c h(k))."""
    b = K.KEST if b is None else b; sim0 = K.simula
    K.simula = lambda th, dd_, ate=None: simula_ef(th, dd_, np.exp(th[13] * h) if len(th) > 13 else np.ones(K.N))
    try:
        lb, ub = np.r_[K.LB, -5.], np.r_[K.UB, 5.]
        r = least_squares(lambda x: K.residuos(x, dd, a, b), np.clip(np.r_[th0, 0.], lb + 1e-6, ub - 1e-3),
                          bounds=(lb, ub), x_scale='jac', max_nfev=600)
        m = K.simula(r.x, dd)
    finally: K.simula = sim0
    return r.x, float(r.cost), m

def etapa_efeitos(a):
    dd = carrega(a); th0 = ajuste_b10(a); N = K.N; kc = (N - 1) / 2
    H = {'tendencia': (np.arange(N) - kc) / 120., 'degrau2008': (np.arange(N) >= 96).astype(float) - 0.5}
    hh = hospitais(a, N)
    if hh is not None: H['hospitais'] = hh
    fixa_V(th0, dd); thc, c0 = ls_fixo(dd, th0)
    out = dict(cancer=a.cancer, custo_constante=c0, S60_constante=S60(thc), versoes={},
               nota='h(k) centrado: tendencia por decada em torno do meio do periodo; degrau = +-0,5; hospitais padronizado (media movel 12 m)')
    for nome, h in H.items():
        x, c, m = ajusta_ef(dd, thc, h)
        out['versoes'][nome] = dict(c=float(x[13]), efeito_pct=100 * (np.exp(x[13]) - 1), dchi2=2 * (c0 - c), S60=S60(x[:13]),
                                    dS60_max=float(np.max(np.abs(np.array(S60(x[:13])) - S60(thc)))),
                                    wape_O=100 * wape(tot(dd.Yobs, 'O'), tot(m, 'O')))
    if hh is None: out['versoes']['hospitais'] = 'sem serie de hospitais ativos (dados_hosp/<cancer>.csv ou coluna hospitais)'
    # validacao da tendencia: ajuste ate abr/2018 (b = 220) e previsao dos 44 meses seguintes
    b = min(220, N - 12)
    try: K._carrega_km(dd, corte=b)
    except Exception: pass
    thv, _ = irls(dd, thc, b=b, passos=2); thv, cv = ls_fixo(dd, thv, b=b)
    mc = K.simula(thv, dd); xt, ct, mt = ajusta_ef(dd, thv, H['tendencia'], b=b)
    eC = wape(tot(dd.Yobs, 'O', slice(b, N)), tot(mc, 'O', slice(b, N))); eT = wape(tot(dd.Yobs, 'O', slice(b, N)), tot(mt, 'O', slice(b, N)))
    out['validacao_tendencia'] = dict(b=b, horizonte=N - b, km_corte=getattr(dd, '_km_corte', None), wape_const=100 * eC, wape_tend=100 * eT,
                                      mudanca_pct=100 * (eT - eC) / eC, efeito_pct=100 * (np.exp(xt[13]) - 1))
    grava(a, f'p65_efeitos_{a.cancer}.json', out)

# ---------------------------------------------------------------- P65: piso de ruido da validacao temporal
def etapa_piso(a):
    dd = carrega(a); N = K.N; rng = np.random.default_rng(9000); out = []
    R = []
    for f in sorted(glob.glob(os.path.join(a.b10, f'val_{a.cancer}_entrada_W*.jsonl'))):
        R += [json.loads(l) for l in open(f) if l.strip()]
    print(len(R), 'previsoes')
    for x in R:
        b = x['b']; W = x['W']; a_ = b - W; th = np.array(x['theta'])
        dd._V = K._variancias(th, dd); dd._phi = K._pearson_phi(th, dd, a_, b); m = K.simula(th, dd)
        P = K._impulsos(th, dd); rec = dict(W=W, b=b, phi=dd._phi, h={})
        for hz in (12, 36, 60):
            if b + hz > N: continue
            sl = slice(b, b + hz); Y = np.zeros((NB, hz))
            for i in range(1, 5):
                mu = np.maximum(m[i]['O'][sl], 1e-9); var = np.maximum(dd._phi['O'] * dd._V[i]['O'][sl], mu * 1.0001)
                Y += rng.negative_binomial(mu ** 2 / (var - mu), mu / var, size=(NB, hz))
            yh = tot(m, 'O', sl); w = np.abs(Y - yh).sum(1) / np.maximum(Y.sum(1), 1)
            pA = []
            for i in range(1, 5):
                vA = dd._phi['A'] * np.convolve(dd.U[i - 1], P[i]['A'] * (1 - P[i]['A']))[:N][sl]
                pA.append(float(np.sqrt(vA).sum() * np.sqrt(2 / np.pi) / max(m[i]['A'][sl].sum(), 1)))
            rec['h'][hz] = dict(piso_O=100 * float(w.mean()), sd_O=100 * float(w.std()), piso_A=100 * float(np.mean(pA)),
                                err_O=100 * x['err'][str(hz)]['Otot'], pers=100 * x['base'][str(hz)]['pers_tot'],
                                dec=100 * x['base'][str(hz)]['dec_tot'],
                                err_A=100 * float(np.mean([x['err'][str(hz)][f'A{i}'] for i in range(1, 5)])))
        out.append(rec)
    grava(a, f'p65_piso_{a.cancer}.json', dict(cancer=a.cancer, previsoes=out))

# ---------------------------------------------------------------- P65 + P59: discrepancia de 2022-2023
def etapa_deficit(a):
    dd = carrega(a); N = K.N; b = 240                              # ajuste ate dez/2019
    assert N > 264, 'precisa de dados alem de dez/2021: N_MESES=281 e a pasta com as series ate mai/2023'
    try: K._carrega_km(dd, corte=b)
    except Exception: pass
    th, c = K.estima(dd, partidas=a.partidas, b=b); m = K.simula(th, dd)
    O, Oh = tot(dd.Yobs, 'O'), tot(m, 'O'); E = sum(dd.U)
    per = {'2015_2019': (180, 240), '2020_2021': (240, 264), '2022_mai2023': (264, N)}
    out = dict(cancer=a.cancer, N=N, km_corte=getattr(dd, '_km_corte', None), theta=th.tolist(),
               obs=O.tolist(), prev=Oh.tolist(), periodos={})
    for k, (i, j) in per.items():
        out['periodos'][k] = dict(wape=100 * wape(O[i:j], Oh[i:j]), razao_obs_prev=float(O[i:j].sum() / Oh[i:j].sum()),
                                  deficit=100 * (1 - O[i:j].sum() / Oh[i:j].sum()))
    # P59: metodo simples, sem modelo: obitos de 2022-23 contra a media de 2017-2019, ajustada pelas entradas dos 60 meses anteriores
    e60 = lambda k: E[max(0, k - 60):k].sum()
    ref = np.mean([O[k] / max(e60(k), 1) for k in range(204, 240)])
    esp = np.array([ref * e60(k) for k in range(264, N)])
    out['p59_simples'] = dict(razao_bruta=float(O[264:N].mean() / O[204:240].mean()),
                              deficit_ajustado=100 * (1 - O[264:N].sum() / esp.sum()),
                              deficit_2020_2021=100 * (1 - O[240:264].sum() / np.array([ref * e60(k) for k in range(240, 264)]).sum()))
    grava(a, f'p65_deficit_{a.cancer}.json', out)

# ----------------------------------------------------------------
if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('etapa', choices=['cenario', 'figuras', 'zero', 'sint', 'mg', 'efeitos', 'piso', 'deficit'])
    ap.add_argument('--cancer', required=True, choices=list(K.CANCERES))
    ap.add_argument('--dados', default='dados_2021_sem')
    ap.add_argument('--b10', default='resultados_B/b10_gw', help='pasta do B10 com ajuste, boot e val')
    ap.add_argument('--hosp', default='dados_hosp', help='pasta com <cancer>.csv de hospitais ativos por mes')
    ap.add_argument('--saida', default='resultados_P')
    ap.add_argument('--remissao', default=os.environ.get('REMISSAO', 'Q'), choices=['Q', 'S'])
    ap.add_argument('--inicio', type=int, default=0)
    ap.add_argument('--n', type=int, default=10)
    ap.add_argument('--lam', type=float, default=0.)
    ap.add_argument('--partidas', type=int, default=10)
    a = ap.parse_args(); t0 = time.time()
    assert K.CUSTO == 'P1b', 'rode com as variaveis do B10 (CUSTO=P1b ...); use as linhas de tarefas/P*.txt'
    globals()['etapa_' + a.etapa](a)
    print(a.etapa, a.cancer, 'concluido em %.0f s' % (time.time() - t0))
