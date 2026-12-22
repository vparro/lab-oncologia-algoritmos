# Artigo 1: de onde vem cada resultado

Cada linha diz qual rodada e qual script produz um resultado do manuscrito.

- **Rodadas:** blocos do B10. As saídas ficam em `resultados_B/b10_<variante>/`, que é ignorada pelo Git.
- **Resumos:** os `anaB10_<variante>.json` gerados por `analise/anaB10.py`.

| Resultado no manuscrito | Rodada (bloco, variante) | Campo do resumo | Script |
|---|---|---|---|
| Taxas estimadas por câncer | `B10_ajuste`, `gw` | `theta` | `rodar.py ajuste` |
| S(60) por estadiamento e distância ao KM | `B10_ajuste`, `gw` | `S60`, `dKM` | `analise/anaB10.py gw` |
| Intervalos de 95% de S(60) (básico, recomendado; percentil para comparação) | `B10_boot`, `gw` (500 réplicas) | `boot.ic_basico`, `boot.ic` | `analise/anaB10.py gw` |
| Viés de S(60) no estudo de simulação | `B10_vies`, `gw` | `vies` | `analise/anaB10.py gw` |
| Cobertura dos intervalos (básico e percentil) | `B10_cobertura`, `gw` (100 séries por câncer) | `cob.basico`, `cob.perc`, `cob.largura` | `analise/anaB10.py gw` |
| Validação temporal: erro de óbitos e comparação com a persistência sazonal | `B10_validacao`, `gw` | `val.<horizonte>` (`O`, `pers`, `dec`, `A`) | `analise/anaB10.py gw` |
| Sensibilidade ao gerador do bootstrap | `gw_z`, `gw_par` | todos | `analise/anaB10.py gw_z` (e `gw_par`) |
| Progressão direta | `dir` | todos | `PROG=direto python analise/anaB10.py dir` |
| Censura na última informação | `ult` | todos | `analise/anaB10.py ult` |
| Efeito isolado de cada mudança em relação ao B8 | `niv` contra `gw` | `S60`, `boot.centro` | `analise/anaB10.py niv` |
| Identificabilidade (varredura de W, Fisher, perfis) | etapa A (fora do B10) | — | `etapa_a.py w`, `etapa_a.py perfil` |

## Análises da v50 (P58, P63 e P65)

Rodam sobre o B10 já feito (`resultados_B/b10_gw/`) com `p58p65.py`, uma etapa por câncer. As tarefas saem de `gera_tarefas_P58P65.py` e são submetidas por `submeter_P58P65.sh` (que usa o mesmo `slurm/tarefa_B.sh`). As saídas ficam em `resultados_P/`, também ignorada pelo Git; `empacota_retorno.sh` junta as saídas e os logs com erro.

```bash
MAXSIM=20 bash submeter_P58P65.sh P58
MAXSIM=20 bash submeter_P58P65.sh P65_rapido P65_perfil P65_sint P65_mg P65_remS
DADOS_2023=<pasta com as séries até mai/2023> bash submeter_P58P65.sh P65_deficit
```

| Resultado no manuscrito | Bloco e etapa | Saída em `resultados_P/` | Figura ou tabela |
|---|---|---|---|
| Cenário de estadiamento e comparação com a convolução pelo KM | `P58`, `cenario` | `p58_<cancer>.json` | Figura 6, Tabela S8 (`analise/figuras/fig_cenario.py`) |
| Séries do melhor e do pior ajuste; sobrevida contra KM | `P65_rapido`, `figuras` | `p65_figuras_<cancer>.json` | Figuras 3 e 4, S1 e S2 (`fig_series_sobrevida.py`, `fig_suplemento.py`) |
| Taxa de progressão fixada em zero (Δχ², AIC, BIC) | `P65_rapido`, `zero` | `p65_zero_<cancer>.json` | Tabelas S3 e S4 |
| Perfis da função de custo | `P65_perfil` | `perfil/perfil_<cancer>_<p>.json` | Figura S4 (`fig_suplemento.py`) |
| Recuperação sintética (séries sem progressão) | `P65_sint` | `p65_sint_<cancer>_<início>.jsonl` | Tabela S3 |
| MC contra MG, sem e com o termo do KM (λ = 1) | `P65_mg` | `p65_mg_<cancer>_lam0.json`, `_lam1.json` | Tabela S5 |
| Tendência, degrau de 2008 e hospitais ativos | `P65_rapido` (ou `P65_hosp`), `efeitos` | `p65_efeitos_<cancer>.json` | Tabela S7 |
| Regra de remissão S | `P65_remS` | `remS/` | Seção S4.4 |
| Piso de ruído da validação | `P65_rapido`, `piso` | `p65_piso_<cancer>.json` | Seção 5.4, Figura S3 |
| Discrepância de 2022–2023 e método simples | `P65_deficit`, `deficit` | `p65_deficit_<cancer>.json` | Figura 5 (`fig_discrepancia.py`) |

As figuras são geradas com `RES=resultados_P FIG=figuras python analise/figuras/<script>.py pt` (ou `en`).

Na recuperação sintética, quando o ajuste restrito chega a um custo menor que o do modelo completo, o custo do completo é o menor dos três custos (completo, sem $p_2$, sem $p_3$), como descrito na Seção S4.2.

## Ainda sem script no repositório

- Os resumos numéricos do P65 (tabelas S3 a S7) foram tirados dos JSON acima com scripts de trabalho; os campos usados estão na tabela.
