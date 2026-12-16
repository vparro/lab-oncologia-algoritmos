"""b20 (13/12/2026): o que significam os estados Q, R e V? Acrescenta ao avalia.py (so com ESTADOS=1) a probabilidade
de cada paciente estar em cada estado dado o que o registro mostra dele (algoritmo forward da rodada principal):
  - no mes da ultima informacao (vivos), para cruzar com ULTINFO (1 vivo com cancer, 2 vivo sem cancer), que a regra H1
    deixa sem uso para quase todos os vivos;
  - no mes do obito, para cruzar com a causa (ULTINFO 3 cancer, 4 outras causas; so o 3 entra no ajuste);
  - no fim do seguimento, para os nunca tratados, cruzando com o motivo do nao tratamento, se a base tiver o campo.
Tambem: tempo desde a entrada x ULTINFO e x P(R) (regra administrativa D), e a distribuicao das datas da ultima
informacao (atualizacao anual?). So agregados no resultado.json. Copia em avalia.py.antes_b20. Idempotente.
Uso, na raiz do projeto: python codigo/aplica_estados.py"""
import os, sys, shutil
P = os.path.dirname(os.path.abspath(__file__)); MARCA = '# b20: significado dos estados'
ALVO = "res['tempo_s'] = time.time() - T0"
BLOCO = MARCA + r'''
if os.environ.get('ESTADOS'):
    import inspect, modelo as _mod
    _src = inspect.getsource(_mod.log_vero)
    _ED = [("def log_vero(th, ec, D):", "def _post_vero(th, ec, D, t_ult):"),
           ("alpha[:,E]=1.;", "alpha[:,E]=1.; postM=th.new_zeros(N,NS); postV=th.new_zeros(N,NS); postU=th.new_zeros(N,NS);"),
           ("logL=torch.where(morre,logc+torch.log(pm),logL)\n", "logL=torch.where(morre,logc+torch.log(pm),logL)\n        postM=torch.where(morre.unsqueeze(1),m*alpha*D['grupo_obito']/pm.unsqueeze(1),postM)\n"),
           ("logL=torch.where(vf,logc+torch.log(pv),logL)\n", "logL=torch.where(vf,logc+torch.log(pv),logL)\n        postV=torch.where(vf.unsqueeze(1),alpha*D['grupo_vivo']/pv.unsqueeze(1),postV)\n        postU=torch.where((t==t_ult).unsqueeze(1),alpha,postU)\n"),
           ("return logL", "return logL,postM,postV,postU")]
    for _a, _b in _ED:
        if _src.count(_a) != 1: raise RuntimeError(f'b20: trecho do log_vero nao encontrado: {_a!r}')
        _src = _src.replace(_a, _b)
    exec(_src, _mod.__dict__); _post_vero = _mod._post_vero
    ult_raw = pd.to_numeric(d.ULTINFO, errors='coerce').fillna(-1).astype(int).to_numpy()
    t_ult_np = np.clip((dados.mes(d.DTULTINFO) - ev.t_diag).fillna(1).to_numpy().astype(int), 1, None)
    t_ult_np = np.minimum(t_ult_np, tau)
    PM, PV, PU = [], [], []
    with torch.no_grad():
        for i in range(0, N, 5000):
            b = torch.arange(i, min(i + 5000, N)); thb = rede(Z[b], h[b], rg[b])
            _, pm_, pv_, pu_ = _post_vero(thb, ec[b], sub(DD, b), torch.as_tensor(t_ult_np[i:i + 5000]).long())
            PM.append(pm_.numpy()); PV.append(pv_.numpy()); PU.append(pu_.numpy())
    PM, PV, PU = np.concatenate(PM), np.concatenate(PV), np.concatenate(PU)
    nomes = ['E', 'G1', 'G2', 'G3', 'G4', 'Q', 'R'] + (['V'] if VIGIL else []) + (['T'] if FASE else [])
    iA = [nomes.index(x) for x in ('E', 'G1', 'G2', 'G3', 'G4')] + ([nomes.index('T')] if FASE else [])
    def resume(Pm, sel):
        Pm = Pm[sel]; s = Pm.sum(1, keepdims=True); Pm = Pm / np.where(s > 0, s, 1)
        r = {nm: float(Pm[:, k].mean()) for k, nm in enumerate(nomes)}
        r['ativa'] = float(Pm[:, iA].sum(1).mean()); r['Q+R'] = float(Pm[:, [nomes.index('Q'), nomes.index('R')]].sum(1).mean()); r['n'] = int(sel.sum())
        return r
    vivo = dob == 0; morto = dob == 1; est = {}
    # (1) vivos: estado no mes da ultima informacao x ULTINFO do registro
    est['vivos_por_ultinfo'] = [dict(EC=e, ULTINFO=int(u), **resume(PU, vivo & (ECv == e) & (ult_raw == u)))
                                for e in range(1, 5) for u in np.unique(ult_raw[vivo]) if (vivo & (ECv == e) & (ult_raw == u)).sum() >= 20]
    pqr = PU[:, [nomes.index('Q'), nomes.index('R')]].sum(1) / np.maximum(PU.sum(1), 1e-12)
    faixas = [0, .2, .4, .6, .8, 1.0001]; cal = []
    for e in range(1, 5):
        for lo, hi in zip(faixas[:-1], faixas[1:]):
            s = vivo & (ECv == e) & (pqr >= lo) & (pqr < hi)
            if s.sum() >= 20: cal.append(dict(EC=e, faixa_PQR=f'{lo:.1f}-{min(hi, 1):.1f}', n=int(s.sum()), PQR_media=float(pqr[s].mean()),
                                               **{f'frac_ULTINFO_{int(u)}': float((ult_raw[s] == u).mean()) for u in np.unique(ult_raw[vivo])}))
    est['vivos_calibracao_QR'] = cal
    # (2) tempo desde a entrada (regra D): ULTINFO e P(R), P(Q) por faixa de meses ate a ultima informacao
    cortes = [0, 12, 24, 36, 48, 60, 66, 84, 108, 126, 150, 400]; tD = []
    pR = PU[:, nomes.index('R')] / np.maximum(PU.sum(1), 1e-12); pQ = PU[:, nomes.index('Q')] / np.maximum(PU.sum(1), 1e-12)
    for e in range(1, 5):
        for lo, hi in zip(cortes[:-1], cortes[1:]):
            s = vivo & (ECv == e) & (t_ult_np >= lo) & (t_ult_np < hi)
            if s.sum() >= 20: tD.append(dict(EC=e, meses=f'{lo}-{hi}', n=int(s.sum()), P_R=float(pR[s].mean()), P_Q=float(pQ[s].mean()),
                                              **{f'frac_ULTINFO_{int(u)}': float((ult_raw[s] == u).mean()) for u in np.unique(ult_raw[vivo])}))
    est['tempo_ultinfo'] = tD; est['D_meses'] = int(Dm) if Dm is not None else None
    # (3) obitos: estado no momento do obito x causa (ULTINFO 3 cancer, 4 outras; so o 3 restringe o ajuste)
    est['obitos_por_causa'] = [dict(EC=e, ULTINFO=int(u), **resume(PM, morto & (ECv == e) & (ult_raw == u)))
                               for e in range(1, 5) for u in np.unique(ult_raw[morto]) if (morto & (ECv == e) & (ult_raw == u)).sum() >= 20]
    # (4) nunca tratados: P(V) no fim do seguimento x motivo do nao tratamento (se existir)
    cand = [c for c in d.columns if any(k in c.upper() for k in ('RZN', 'RAZ', 'NAOTRAT', 'SEMTRAT', 'MOTIV', 'ESTDFIM', 'FIMT'))]
    est['colunas_candidatas'] = cand; est['colunas_base'] = [str(c) for c in d.columns]
    Pfim = np.where(morto[:, None], PM, PV); nt = d_trat_np = (ev.d_trat.to_numpy() == 0)
    est['nunca_tratados'] = [dict(EC=e, **resume(Pfim, nt & (ECv == e))) for e in range(1, 5) if (nt & (ECv == e)).sum() >= 20]
    est['tratados'] = [dict(EC=e, **resume(Pfim, ~nt & (ECv == e))) for e in range(1, 5) if (~nt & (ECv == e)).sum() >= 20]
    mot = []
    for c in cand:
        v = d[c].astype(str).fillna('NA').to_numpy()
        for e in range(1, 5):
            for u in pd.unique(v[nt & (ECv == e)]):
                s = nt & (ECv == e) & (v == u)
                if s.sum() >= 20: mot.append(dict(coluna=c, codigo=str(u), EC=e, **resume(Pfim, s)))
    est['nunca_tratados_por_motivo'] = mot
    # (5) datas da ultima informacao: atualizacao anual?
    du = pd.to_datetime(d.DTULTINFO, errors='coerce')
    est['ultinfo_mes_calendario'] = {k: {int(m): int(n) for m, n in du[sel].dt.month.value_counts().sort_index().items()} for k, sel in (('vivos', vivo), ('todos', np.ones(N, bool)))}
    est['ultinfo_ano_vivos'] = {int(a_): int(n) for a_, n in du[vivo].dt.year.value_counts().sort_index().items()}
    top = du[vivo].dt.strftime('%m-%d').value_counts().head(8)
    est['ultinfo_dias_mais_frequentes_vivos'] = {k: int(v) for k, v in top.items()}
    est['ultinfo_frac_top1_dia_vivos'] = float(top.iloc[0] / max(vivo.sum(), 1)) if len(top) else None
    res['estados'] = est
    log('[b20] vivos por ULTINFO:', [(r['EC'], r['ULTINFO'], r['n'], round(r['Q+R'], 2), round(r['ativa'], 2)) for r in est['vivos_por_ultinfo']])
    log('[b20] obitos por causa:', [(r['EC'], r['ULTINFO'], r['n'], round(r['Q+R'], 2)) for r in est['obitos_por_causa']])
    log('[b20] colunas candidatas a motivo do nao tratamento:', cand, '| mes da ultima informacao (vivos):', est['ultinfo_mes_calendario']['vivos'])
'''
f = os.path.join(P, 'avalia.py'); s = open(f, encoding='utf-8').read()
if MARCA in s: print('b20 ja aplicado'); sys.exit(0)
if s.count(ALVO) != 1: sys.exit(f'ERRO: trecho esperado nao encontrado exatamente uma vez em avalia.py; nada alterado')
shutil.copy(f, f + '.antes_b20'); open(f, 'w', encoding='utf-8').write(s.replace(ALVO, BLOCO + ALVO))
print('b20 aplicado em avalia.py')
