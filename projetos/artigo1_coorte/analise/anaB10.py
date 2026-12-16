"""Resumo do lote B10 do Artigo 1. Uso, na pasta artigo1_coorte: python analise/anaB10.py <variante> (gw, gw_z, gw_par, dir, ult, niv).
Le resultados_B/b10_<variante>/ (RESULTS muda a raiz) e grava anaB10_<variante>.json: S(60), distancia ao KM, IC percentil e basico,
vies, cobertura (percentil e basica) e validacao temporal, por cancer e estadiamento. So agregados."""
import json, glob, sys, os, numpy as np
P=os.environ.get('SRC', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # folder with coorte.py and dados_km/
sys.path.insert(0,P); import coorte as K
V=sys.argv[1]; R=os.path.join(os.environ.get('RESULTS', 'resultados_B'), f'b10_{V}'); C=['colo','colo_utero','mama','prost','pulm']
kd='dados_km_ultinfo' if V=='ult' else 'dados_km'
KM={c:[json.load(open(f'{P}/{kd}/{c}.json'))['fim'][str(i)]['S'][60] for i in range(1,5)] for c in C}
def ler(p):
    u={}
    for f in sorted(glob.glob(p)):
        for l in open(f):
            if l.strip(): x=json.loads(l); u[(f.split('_')[-1] if 'cob' in f else '', x.get('b'),x.get('r'),x.get('cen'),x.get('W'))]=x
    return list(u.values())
S60=lambda th: [float(K.impulso(np.array(th),i,61)[0][60]) for i in range(4)]
out={}
for c in C:
    o={}; a=json.load(open(f'{R}/ajuste_{c}_entrada.json')); s=S60(a['theta'])
    o['S60']=[100*x for x in s]; o['dKM']=[100*(x-k) for x,k in zip(s,KM[c])]; o['theta']=a['theta']
    B=ler(f'{R}/boot_{c}_entrada_[0-9]*.jsonl')
    if B:
        M=100*np.array([S60(b['theta']) for b in B]); o['boot']=dict(n=len(B), sd=M.std(0).tolist(), ic=[np.percentile(M[:,i],[2.5,97.5]).tolist() for i in range(4)],
            centro=[float(np.median(M[:,i])-o['S60'][i]) for i in range(4)])
        o['boot']['ic_basico']=[[2*o['S60'][i]-o['boot']['ic'][i][1], 2*o['S60'][i]-o['boot']['ic'][i][0]] for i in range(4)]   # IC basico (recomendado, B10)
    Vs=ler(f'{R}/vies_{c}_entrada_realista_*.jsonl')
    if Vs:
        b=[[100*(x['est_s']['S'][i][1]-x['true_s']['S'][i][1]) for x in Vs] for i in range(4)]
        o['vies']=dict(n=len(Vs), vies=[float(np.mean(z)) for z in b], sd=[float(np.std(z)) for z in b])
    Cb=ler(f'{R}/cob_{c}_entrada_*.jsonl')
    if Cb:
        cm=[[] for _ in range(4)]; cb=[[] for _ in range(4)]; w=[[] for _ in range(4)]
        for x in Cb:
            for i in range(4):
                t=x['true_s']['S'][i][1]; m=np.array([q['est_s']['S'][i][1] for q in x['boot']]); lo,hi=np.percentile(m,[2.5,97.5]); e=x['est_s']['S'][i][1]
                cm[i].append(lo<=t<=hi); cb[i].append(2*e-hi<=t<=2*e-lo); w[i].append(100*(hi-lo))
        o['cob']=dict(n=len(Cb), perc=[float(np.mean(z)) for z in cm], basico=[float(np.mean(z)) for z in cb], largura=[float(np.median(z)) for z in w])
    Vl=ler(f'{R}/val_{c}_entrada_W*.jsonl')
    if Vl:
        r={}
        for h in ('12','36','60'):
            vv=[x for x in Vl if h in x['err']]
            if vv: r[h]=dict(O=100*float(np.median([x['err'][h]['Otot'] for x in vv])), pers=100*float(np.median([x['base'][h]['pers_tot'] for x in vv])),
                  dec=100*float(np.median([x['base'][h]['dec_tot'] for x in vv])), A=100*float(np.median([np.mean([x['err'][h][f'A{i}'] for i in range(1,5)]) for x in vv])), n=len(vv))
        o['val']=r
    out[c]=o
json.dump(out,open(f'anaB10_{V}.json','w'),indent=1,default=float)
print(V,'ok')
