# Avaliacao de um cancer (executado por roda.py com exec, nas variaveis globais de roda.py).
# ---------------- avaliacao
res = dict(args=vars(a), meta=meta, colunas=cols, histA=histA, histB=histB, n=dict(treino=len(itr), val=len(iva), teste=len(ite)))
with torch.no_grad():
    th = torch.cat([rede(Z[i:i + 20000], h[i:i + 20000], rg[i:i + 20000]) for i in range(0, N, 20000)])
    Sn = torch.cat([saidas_paciente(th[i:i + 20000], simula_xi(th[i:i + 20000], ec[i:i + 20000], Dc[i:i + 20000], 120))[0] for i in range(0, N, 20000)]).numpy()
thn = th.numpy(); res['nll_val'] = nll_val(rede)
with torch.no_grad(): res['nll_teste'] = -log_vero(th[ite], ec[ite], sub(DD, ite)).mean().item()
tt_ = ite.numpy(); tcx = np.minimum(tau[tt_], 60); dcx = np.where(tau[tt_] <= 60, dob[tt_], 0)
r_g = 1 - Sn[tt_, 60]
ci = dict(caixa_cinza=c_index(tcx, dcx, r_g, max_n=8000), so_EC=c_index(tcx, dcx, ECv[tt_].astype(float), max_n=8000))
if meta['ml_disponivel']:
    r_s = 1 - Sml.iloc[tt_][60].to_numpy(); okm = ~np.isnan(r_s)
    ci['ml'] = c_index(tcx[okm], dcx[okm], r_s[okm], max_n=8000); ci['caixa_cinza_mesmos'] = c_index(tcx[okm], dcx[okm], r_g[okm], max_n=8000)
ci['porEC'] = {e: c_index(tcx[ECv[tt_] == e], dcx[ECv[tt_] == e], r_g[ECv[tt_] == e]) for e in range(1, 5) if (ECv[tt_] == e).sum() > 50}
res['cindex'] = ci; log('[aval] C-index', ci)
tab = []; ece_num = ece_den = 0
for e in range(1, 5):
    s = ECv[tt_] == e
    if s.sum() < 30: continue
    km = kaplan_meier(tau[tt_][s], dob[tt_][s], 120)
    row = dict(EC=e, n_teste=int(s.sum()), KM_teste=km[60], modelo=Sn[tt_][s, 60].mean(), KM_teste_curva=km[::6].tolist(), modelo_curva=Sn[tt_][s].mean(0)[::6].tolist())
    if meta['ml_disponivel']: row['ML'] = float(np.nanmean(Sml.iloc[tt_][s][60]))
    tab.append(row)
q = np.quantile(r_g, np.linspace(0, 1, 11)); dec = np.clip(np.searchsorted(q, r_g, side='right') - 1, 0, 9); cal = []
for k in range(10):
    s = dec == k; km = kaplan_meier(tau[tt_][s], dob[tt_][s], 60)[60]; pr = Sn[tt_][s, 60].mean()
    cal.append(dict(decil=k, previsto=pr, KM=km, n=int(s.sum()))); ece_num += s.sum() * abs(pr - km); ece_den += s.sum()
res['S60'] = tab; res['calibracao_decis'] = cal; res['ECE_S60'] = ece_num / ece_den
log('[aval] S60', [(r['EC'], round(r['KM_teste'], 3), round(r['modelo'], 3)) for r in tab], 'ECE', round(res['ECE_S60'], 4))
taxas = []
for k, nm in enumerate(NOMES_TAXAS):
    row = dict(taxa=nm)
    for e in range(1, 5):
        v = thn[ECv == e, k]
        if len(v): row[f'EC{e}'] = [float(np.quantile(v, .25)), float(np.median(v)), float(np.quantile(v, .75))]
    taxas.append(row)
res['taxas'] = taxas
yh = series_modelo(rede, Pt).numpy(); wa = {}
for j, nm in enumerate(['O', 'V', 'Rad']):
    wa[nm] = {e: float(np.abs(yh[j, e - 1] - Y[j, e - 1]).sum() / max(Y[j, e - 1].sum(), 1)) for e in range(1, 5)}
    wa[nm]['total'] = float(np.abs(yh[j].sum(0) - Y[j].sum(0)).sum() / max(Y[j].sum(), 1))
res['wape'] = wa; log('[aval] WAPE', json.dumps(wa))
if a.exclui_reg >= 0 or a.divisao == 'temporal':
    Yte = np.zeros((3, 4, TA)); itn = ite.numpy()
    for e in range(1, 5): Yte[:, e - 1] = dados.series_observadas(ev.iloc[itn][ECv[itn] == e], Dm, TA)
    yte = series_modelo(rede, ite).numpy()
    res['wape_teste'] = {nm: float(np.abs(yte[j].sum(0) - Yte[j].sum(0)).sum() / max(Yte[j].sum(), 1)) for j, nm in enumerate(['O', 'V', 'Rad'])}
    m = slice(180, TA)
    res['totais_teste'] = dict(obitos_2015_22_obs=float(Yte[0, :, m].sum()), obitos_2015_22_mod=float(yte[0, :, m].sum()),
                               vivos_dez22_obs=float(Yte[1, :, TA - 1].sum()), vivos_dez22_mod=float(yte[1, :, TA - 1].sum()))
    if a.divisao == 'temporal':                        # pandemia: obitos 2020-21 observados x previstos sem conhecer a pandemia
        mc = slice(242, 264); res['covid'] = dict(obs=float(Yte[0, :, mc].sum() + Y[0, :, mc].sum()), mod=float(yte[0, :, mc].sum() + yh[0, :, mc].sum()))
    log('[aval] fora da amostra', res['wape_teste'], res['totais_teste'])
dd = d.assign(S60=Sn[:, 60], faixa=pd.cut(d.IDADE, [0, 50, 65, 75, 200], labels=['<50', '50-64', '65-74', '75+']))
res['S60_hab'] = {str(k): v for k, v in dd.pivot_table(index='HABILIT_HOSP', columns='EC', values='S60', aggfunc='mean').round(4).to_dict().items()}
res['S60_idade'] = {str(k): v for k, v in dd.pivot_table(index='faixa', columns='EC', values='S60', aggfunc='mean', observed=True).round(4).to_dict().items()}
res['S60_dispersao'] = {e: [float(np.quantile(Sn[ECv == e, 60], q)) for q in (.1, .5, .9)] for e in range(1, 5) if (ECv == e).any()}

# ---------------- cenarios (populacao inteira)
NOMES_HAB = {0: 'UNACON sem radioterapia', 1: 'CACON', 2: 'UNACON com radioterapia'}
def resumo(nm, yhc, Sc, extra=None):
    m = slice(180, TA)                                 # jan/2015 ate o fim da serie (dez/2022 sem corte; dez/2021 com FIM=263)
    r = dict(cenario=nm, obitos_2015_22=float(yhc[0, :, m].sum()), vivos_dez22=float(yhc[1, :, TA - 1].sum()),
             remissao_adm_dez22=float(yhc[2, :, TA - 1].sum()), R_latente_dez22=float(yhc[3, :, TA - 1].sum()),
             S60_total=float(Sc.mean()), O_mensal=yhc[0].sum(0).tolist(), V_mensal=yhc[1].sum(0).tolist(), Rad_mensal=yhc[2].sum(0).tolist())
    for e in range(1, 5): r[f'S60_EC{e}'] = float(Sc[ECv == e].mean()) if (ECv == e).any() else None
    if extra: r.update(extra)
    return r
def S60_de(Zx=None, emb=None, ecx=None, mult=None):
    with torch.no_grad():
        out = []
        for i in range(0, N, 20000):
            sl = slice(i, i + 20000)
            thc = rede((Z if Zx is None else Zx)[sl], h[sl], rg[sl], hosp_emb=None if emb is None else emb[sl], mult=mult)
            out.append(saidas_paciente(thc, simula_xi(thc, (ec if ecx is None else ecx)[sl], Dc[sl], 60))[0][:, 60])
    return torch.cat(out).numpy()
if a.cenarios:
    todos = torch.arange(N); cen = []
    cen.append(resumo('real', series_modelo(rede, todos).numpy(), Sn[:, 60]))
    hab = d.HABILIT_HOSP.to_numpy(); Wh = rede.B_hosp.weight.detach()
    for k in (1, 2, 0):
        Zc = Z.clone()
        for j in (1, 2):
            c = f'HABILIT_HOSP_{j}'
            if c in cols: Zc[:, cols.index(c)] = float(k == j)
        emb = Wh[np.unique(hosp[hab == k])].mean(0).expand(N, -1)
        cen.append(resumo('todos em ' + NOMES_HAB[k], series_modelo(rede, todos, Zx=Zc, emb=emb).numpy(), S60_de(Zc, emb)))
    if 'dist' in cols:
        Zc = Z.clone(); Zc[:, cols.index('dist')] = float(np.quantile(Z[:, cols.index('dist')].numpy(), .1)); Zc[:, cols.index('dist_na')] = 0.
        cen.append(resumo('todos perto do hospital', series_modelo(rede, todos, Zx=Zc).numpy(), S60_de(Zc)))
    # antecipacao de estadio: fracao 'antecipa' de EC2-4 entra um estadio antes (estado z e dummies de EC)
    for fr in [float(x) for x in str(a.antecipa).split(',')]:
        rs = np.random.default_rng(7); mv = (ECv >= 2) & (rs.random(N) < fr)
        ecn = ec.clone(); ecn[torch.as_tensor(mv)] -= 1; Zc = Z.clone()
        for e in (2, 3, 4):
            c = f'EC_{e}'
            if c in cols: Zc[:, cols.index(c)] = (ecn == e).double()
            for cc in CAN[1:]:                         # modelo global: interacoes EC x cancer
                cx = f'EC_{e}_x_{cc}'
                if cx in cols: Zc[:, cols.index(cx)] = (ecn == e).double() * Z[:, cols.index(f'CA_{cc}')]
        cen.append(resumo(f'{int(round(100*fr))}% de EC2-4 um estadio antes', series_modelo(rede, todos, Zx=Zc, ecx=ecn).numpy(), S60_de(Zc, ecx=ecn), dict(n_antecipados=int(mv.sum()), fracao=fr)))
    mult = torch.ones(K); mult[0] = 2.0
    cen.append(resumo('inicio do tratamento 2x mais rapido', series_modelo(rede, todos, mult=mult).numpy(), S60_de(mult=mult)))
    res['cenarios'] = cen
    for r in cen: log(f"[cenario] {r['cenario']:42s} obitos15-22 {r['obitos_2015_22']:9.0f} vivos {r['vivos_dez22']:8.0f} Rad {r['remissao_adm_dez22']:8.0f} S60 {r['S60_total']:.3f}")
# ---------------- verificacoes de confiabilidade (sem novo treino)
if a.verifica:
    hab = d.HABILIT_HOSP.to_numpy()
    # (1) calibracao por hospital: obitos observados ate 60 meses x esperados = risco acumulado -log S(min(tau,60)) de cada paciente
    tc60 = np.minimum(tau, 60); En = -np.log(np.clip(Sn[np.arange(N), tc60], 1e-12, 1)); On = ((dob == 1) & (tau <= 60)).astype(float)
    def oe(idx, grupo):
        g = pd.DataFrame(dict(g=grupo[idx], O=On[idx], E=En[idx])).groupby('g').sum(); g = g[g.E >= 5]
        z = (g.O - g.E) / np.sqrt(g.E)
        return dict(n_grupos=len(g), OE_mediana=float((g.O / g.E).median()), OE_p10=float((g.O / g.E).quantile(.1)), OE_p90=float((g.O / g.E).quantile(.9)),
                    fora_IC95=float((z.abs() > 1.96).mean()), OE_total=float(g.O.sum() / g.E.sum()), por_grupo={str(k): [float(v.O), float(v.E)] for k, v in g.iterrows()})
    itn = ite.numpy()
    res['calib_hospital'] = dict(teste=oe(itn, hosp), todos=oe(np.arange(N), hosp), regiao_todos=oe(np.arange(N), reg))
    log('[verifica] O/E por hospital (teste):', {k: v for k, v in res['calib_hospital']['teste'].items() if k != 'por_grupo'})
    # (2) IPW: efeito de CACON sobre S(60) estimado direto dos dados, comparado com o cenario do modelo
    if 'cenarios' in res and len(np.unique(hab)) == 3:
        Tt = (hab == 1).astype(float); Xc = Z[:, [i for i, c in enumerate(cols) if not c.startswith('HABILIT')]].clone()
        Xc = torch.cat([Xc, torch.ones(N, 1, dtype=Xc.dtype)], 1); wlr = torch.zeros(Xc.shape[1], dtype=Xc.dtype, requires_grad=True)
        opt2 = torch.optim.LBFGS([wlr], max_iter=200); Ttt = torch.as_tensor(Tt)
        def fecho():
            opt2.zero_grad(); l = torch.nn.functional.binary_cross_entropy_with_logits(Xc @ wlr, Ttt) + 1e-4 * (wlr ** 2).sum(); l.backward(); return l
        opt2.step(fecho); ps = torch.sigmoid(Xc @ wlr).detach().numpy().clip(.02, .98)
        wi = np.where(Tt == 1, 1 / ps, 1 / (1 - ps)); wi = np.minimum(wi, np.quantile(wi, .99))
        def km_w(m):
            S = 1.0
            for t in range(1, 61):
                r = (tau[m] >= t); n = (wi[m] * r).sum(); k = (wi[m] * ((tau[m] == t) & (dob[m] == 1))).sum()
                if n > 0: S *= 1 - k / n
            return S
        ipw = km_w(Tt == 1) - km_w(Tt == 0); bruto = kaplan_meier(tau[Tt == 1], dob[Tt == 1], 60)[60] - kaplan_meier(tau[Tt == 0], dob[Tt == 0], 60)[60]
        cc = {x['cenario']: x for x in res['cenarios']}; w0 = (hab == 0).sum() / max((hab != 1).sum(), 1)
        mod = cc['todos em CACON']['S60_total'] - (w0 * cc['todos em UNACON sem radioterapia']['S60_total'] + (1 - w0) * cc['todos em UNACON com radioterapia']['S60_total'])
        res['ipw_cacon'] = dict(S60_diferenca_bruta=float(bruto), S60_diferenca_IPW=float(ipw), S60_diferenca_modelo=float(mod), auc_aprox=None)
        log('[verifica] CACON x demais, diferenca de S(60): bruta %.3f, IPW %.3f, modelo %.3f' % (bruto, ipw, mod))
    # (3) troca de hospital dentro do mesmo tipo: quanto o cenario depende de qual hospital, e nao do tipo
    if a.ablacao not in ('sem_hosp', 'so_EC'):
        Wh = rede.B_hosp.weight.detach(); out = []; todos = torch.arange(N)
        base = series_modelo(rede, todos).numpy()[0, :, 180:TA].sum()
        for r_ in range(5):
            rs2 = np.random.default_rng(900 + r_); novo = hosp.copy()
            for k in np.unique(hab):
                hs = np.unique(hosp[hab == k]); m = hab == k; novo[m] = rs2.choice(hs, m.sum())
            emb = Wh[torch.as_tensor(novo).long()]
            out.append(float(series_modelo(rede, todos, emb=emb).numpy()[0, :, 180:TA].sum() / base - 1) * 100)
        res['placebo_troca_hospital_mesmo_tipo'] = dict(d_obitos_pct=out)
        log('[verifica] trocar o hospital por outro do mesmo tipo: variacao dos obitos 2015-22 (%)', [round(x, 2) for x in out])
# b19: estoques por estado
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
# b20: significado dos estados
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
res['tempo_s'] = time.time() - T0
import platform
try: cpu = [l.split(':')[1].strip() for l in open('/proc/cpuinfo') if l.startswith('model name')][0]
except Exception: cpu = platform.processor()
res['maquina'] = dict(no=platform.node(), cpu=cpu, threads=torch.get_num_threads(), torch=torch.__version__)
json.dump(res, open(os.path.join(a.saida, 'resultado.json'), 'w'), default=float)
np.save(os.path.join(a.saida, 'series_modelo.npy'), yh.astype(np.float32)); np.save(os.path.join(a.saida, 'series_obs.npy'), Y.astype(np.float32))
log(f'[fim] {res["tempo_s"]:.0f}s')

# ---------------- figuras (opcional)
if a.figuras:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    F = os.path.join(a.saida, 'figuras'); os.makedirs(F, exist_ok=True)
    fig, ax = plt.subplots(1, 4, figsize=(15, 3.4), sharey=True)
    for r in tab:
        x = ax[r['EC'] - 1]; m6 = np.arange(0, 121, 6)
        x.step(m6, r['KM_teste_curva'], where='post', color='k', lw=1.5, label='KM (teste)')
        x.plot(m6, r['modelo_curva'], color='tab:blue', lw=2, label='caixa-cinza')
        if 'ML' in r: x.plot([60], [r['ML']], 'D', color='tab:orange', label='ML do grupo (S60)')
        x.set_title(f"EC{r['EC']} (n teste = {r['n_teste']})"); x.set_xlabel('meses desde a consulta'); x.grid(alpha=.3)
    ax[0].set_ylabel('sobrevida'); ax[0].legend(fontsize=8); plt.tight_layout(); plt.savefig(F + '/calibracao.png', dpi=150); plt.close()
    anos = 2000 + np.arange(TA) / 12; fig, ax = plt.subplots(3, 4, figsize=(16, 9))
    for j, tit in enumerate(['óbitos no mês', 'vivos acompanhados', 'remissão (vivo ≥ D meses)']):
        for e in range(1, 5):
            x = ax[j, e - 1]; x.plot(anos, Y[j, e - 1], '.', ms=2.5, color='k', label='registro'); x.plot(anos, yh[j, e - 1], color='tab:blue', lw=1.5, label='modelo')
            x.set_title(f'EC{e}: {tit}', fontsize=10); x.grid(alpha=.3); x.axvspan(2020 + 2 / 12, 2022, color='0.9')
    ax[0, 0].legend(fontsize=7); plt.tight_layout(); plt.savefig(F + '/series.png', dpi=150); plt.close()
    if a.cenarios:
        fig, ax = plt.subplots(1, 3, figsize=(15, 3.6))
        for r in cen:
            st = dict(lw=2.2, color='k') if r['cenario'] == 'real' else dict(lw=1.2)
            ax[0].plot(anos, pd.Series(r['O_mensal']).rolling(12, min_periods=1).mean(), label=r['cenario'], **st)
            ax[1].plot(anos, r['V_mensal'], **st); ax[2].plot(anos, r['Rad_mensal'], **st)
        for x, t in zip(ax, ['óbitos no mês (média 12 meses)', 'vivos acompanhados', 'remissão administrativa']): x.set_title(t); x.grid(alpha=.3)
        ax[0].legend(fontsize=6.5); plt.tight_layout(); plt.savefig(F + '/cenarios.png', dpi=150); plt.close()
