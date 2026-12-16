"""b19 (12/12/2026): acrescenta ao avalia.py o calculo dos estoques por estado latente, mes a mes em tempo de calendario,
na entrada observada e em cenarios (antecipacao de 10/20/50%, todos em CACON, tratamento 2x mais rapido).
So roda com a variavel de ambiente ESTOQUES=1; sem ela, nada muda. Grava estoques.npz na pasta de saida.
Copia de seguranca em avalia.py.antes_b19. Idempotente. Uso, na raiz do projeto: python codigo/aplica_estoques.py"""
import os, sys, shutil
P = os.path.dirname(os.path.abspath(__file__)); MARCA = '# b19: estoques por estado'
ALVO = "res['tempo_s'] = time.time() - T0"
BLOCO = MARCA + r'''
if os.environ.get('ESTOQUES'):
    NOMES_EST = ['E', 'G1', 'G2', 'G3', 'G4', 'Q', 'R'] + (['V'] if VIGIL else []) + (['T'] if FASE else [])
    def estoques(Zx=None, emb=None, ecx=None, mult=None, lote=4000):
        """(NS + 1 [obitos no mes], 4 [EC original], TA): soma das probabilidades de cada estado, em tempo de calendario,
        enquanto o paciente estaria no registro (ate a censura potencial), como nas series do artigo."""
        out = torch.zeros(NS + 1, 4, TA)
        with torch.no_grad():
            for i in range(0, N, lote):
                b = torch.arange(i, min(i + lote, N))
                th_ = rede((Z if Zx is None else Zx)[b], h[b], rg[b], hosp_emb=None if emb is None else emb[b], mult=mult)
                ecb = (ec if ecx is None else ecx)[b]
                Hh = int((torch.minimum(cens[b], torch.tensor(TA - 1)) - td[b]).max().clamp(min=1))
                xi = simula_xi(th_, ecb, Dc[b], Hh); Ob = saidas_paciente(th_, xi)[1]
                tt = torch.arange(Hh + 1).unsqueeze(0); tc = td[b].unsqueeze(1) + tt
                ok = ((tc <= cens[b].unsqueeze(1)) & (tc < TA)).double(); tc = tc.clamp(max=TA - 1)
                g = (ec[b] - 1).long().unsqueeze(1).expand_as(tc); fl = (g * TA + tc).reshape(-1)
                for s in range(NS): out[s].view(-1).index_add_(0, fl, (xi[..., s] * ok).reshape(-1))
                out[NS].view(-1).index_add_(0, fl, (Ob * ok).reshape(-1))
        return out.numpy()
    EST = {'real': estoques()}
    for fr in (0.1, 0.2, 0.5):
        rs = np.random.default_rng(7); mv = (ECv >= 2) & (rs.random(N) < fr)      # mesmo sorteio dos cenarios
        ecn = ec.clone(); ecn[torch.as_tensor(mv)] -= 1; Zc = Z.clone()
        for e in (2, 3, 4):
            if f'EC_{e}' in cols: Zc[:, cols.index(f'EC_{e}')] = (ecn == e).double()
        EST[f'antecipa{int(round(100 * fr))}'] = estoques(Zx=Zc, ecx=ecn)
    hab_ = d.HABILIT_HOSP.to_numpy(); Wh_ = rede.B_hosp.weight.detach(); Zc = Z.clone()
    for j in (1, 2):
        if f'HABILIT_HOSP_{j}' in cols: Zc[:, cols.index(f'HABILIT_HOSP_{j}')] = float(j == 1)
    EST['cacon'] = estoques(Zx=Zc, emb=Wh_[np.unique(hosp[hab_ == 1])].mean(0).expand(N, -1))
    mlt = torch.ones(K); mlt[0] = 2.0; EST['trat2x'] = estoques(mult=mlt)
    np.savez_compressed(os.path.join(a.saida, 'estoques.npz'), estados=np.array(NOMES_EST + ['obitos_mes']), TA=TA, **EST)
    m15 = slice(180, TA)
    res['estoques'] = {k: dict(dez21={nm: float(v[s, :, TA - 1].sum()) for s, nm in enumerate(NOMES_EST)},
                               obitos_2015_fim=float(v[NS, :, m15].sum())) for k, v in EST.items()}
    log('[b19] estoques dez/2021', json.dumps({k: {nm: round(x) for nm, x in v['dez21'].items()} for k, v in res['estoques'].items()}))

if os.environ.get('ESTOQUES'):
    # b19b: concordancia modelo x KM no teste, tratando os dois como estimadores (nenhum e o valor verdadeiro).
    # Bootstrap pareado dos pacientes de teste (B = 1000): em cada reamostra, KM e media das curvas do modelo nos MESMOS
    # pacientes; o intervalo da diferenca inclui o ruido dos dois e a correlacao entre eles. Mais o erro de Greenwood do KM.
    def km_rapido(tv, dv, H):
        TT = H + 2; nt = np.bincount(np.minimum(tv, TT - 1), minlength=TT); dt = np.bincount(np.minimum(tv[dv == 1], TT - 1), minlength=TT)
        risco = nt[::-1].cumsum()[::-1]; q = np.where(risco > 0, dt / np.maximum(risco, 1), 0.)
        S = np.cumprod(1 - q[1:H + 1]); gw = np.cumsum(np.where(risco[1:H + 1] > dt[1:H + 1], dt[1:H + 1] / np.maximum(risco[1:H + 1] * (risco[1:H + 1] - dt[1:H + 1]), 1), 0.))
        return np.concatenate([[1.], S]), np.concatenate([[0.], S * np.sqrt(gw)])
    HS = [12, 24, 36, 60, 84, 120]; tte = ite.numpy(); rb = np.random.default_rng(2027); B = int(os.environ.get('B_CONC', '1000')); conc = []
    for e in range(1, 5):
        ie = tte[ECv[tte] == e]
        if len(ie) < 30: continue
        km, se = km_rapido(tau[ie].astype(int), dob[ie].astype(int), 120); mo = Sn[ie].mean(0)
        difs = np.empty((B, len(HS)))
        for k in range(B):
            j = ie[rb.integers(0, len(ie), len(ie))]
            kb, _ = km_rapido(tau[j].astype(int), dob[j].astype(int), 120); difs[k] = Sn[j].mean(0)[HS] - kb[HS]
        for i_, t_ in enumerate(HS):
            conc.append(dict(EC=e, mes=t_, n=int(len(ie)), KM=float(km[t_]), KM_se_greenwood=float(se[t_]), modelo=float(mo[t_]),
                             dif=float(mo[t_] - km[t_]), dif_se_boot=float(difs[:, i_].std()), dif_q025=float(np.quantile(difs[:, i_], .025)),
                             dif_q975=float(np.quantile(difs[:, i_], .975)), dif_q05=float(np.quantile(difs[:, i_], .05)), dif_q95=float(np.quantile(difs[:, i_], .95))))
    res['concordancia'] = conc
    log('[b19] concordancia S(60):', [(r['EC'], round(100 * r['dif'], 1), round(100 * r['dif_q025'], 1), round(100 * r['dif_q975'], 1)) for r in conc if r['mes'] == 60])
'''
f = os.path.join(P, 'avalia.py'); s = open(f, encoding='utf-8').read()
if MARCA in s: print('b19 ja aplicado'); sys.exit(0)
if s.count(ALVO) != 1: sys.exit(f'ERRO: trecho esperado nao encontrado exatamente uma vez em avalia.py ({s.count(ALVO)}); nada alterado')
shutil.copy(f, f + '.antes_b19'); open(f, 'w', encoding='utf-8').write(s.replace(ALVO, BLOCO + ALVO))
print('b19 aplicado em avalia.py')
