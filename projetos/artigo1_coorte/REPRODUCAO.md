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

## Ainda sem script no repositório

Estas figuras da v42 foram feitas com scripts de trabalho ligados ao B8. Precisam ser **refeitas com o ajuste B10** e só então entram aqui:
- melhor e pior ajuste das séries;
- déficit de óbitos registrados depois de 2021 ("fim de relacionamento").
