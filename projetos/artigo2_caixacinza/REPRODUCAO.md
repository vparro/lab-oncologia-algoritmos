# Artigo 2: de onde vem cada resultado

Cada linha diz qual rodada e qual script produz um resultado do manuscrito.

- Cada tarefa grava `resultados/<rodada>/<cancer>__<rótulo>/resultado.json`.
- A pasta `resultados/` é ignorada pelo Git.
- `codigo/agrega.py resultados` junta os JSON em `todos.csv`, `cenarios.csv` e `resumo.md`.

| Resultado no manuscrito | Rodada | Campo do `resultado.json` | Script |
|---|---|---|---|
| Índice C (caixa-cinza, só EC, ML) | `final_a15_sr`, principal | `cindex` | `roda.py` → `agrega.py` |
| Calibração de S(60) por decis e ECE | `final_a15_sr`, principal | `calibracao_decis` | idem |
| Aderência às séries (WAPE) | `final_a15_sr`, principal | `wape`, `wape_teste` | idem |
| O/E por hospital | `final_a15_sr`, principal | `calib_hospital` | idem |
| CACON × demais por IPW e pelo modelo | `final_a15_sr`, principal | `ipw_cacon`, `cenarios` | idem |
| Placebo de troca de hospital do mesmo tipo | `final_a15_sr`, principal | `placebo_troca_hospital_mesmo_tipo` | idem |
| Placebos completos (controle negativo) | `final_a15_sr`, `placebo1`–`placebo5` | `cenarios` | idem |
| Cenários e seus intervalos (antecipação de 10/20/50%, todos em CACON, tratamento 2× mais rápido) | `final_a15_sr`, principal e `boot00`–`boot49` | `cenarios` | `agrega.py` → `cenarios.csv` |
| Taxas estimadas | `final_a15_sr`, principal | `taxas` | idem |
| Validação temporal | `temporal_a15_sr` | `nll_teste`, `cindex`, `wape_teste` | idem |
| Estoques por estado em dez/2021 e nos cenários | b19 | `estoques` (+ `estoques.npz`) | `figura_b19.py` → `b19_estoques_dez21.csv`, `b19_resumo.md` |
| Concordância modelo × KM (equivalente, largo, discordante) | b19 (+ bootstraps da `final_a15_sr`) | `concordancia` | `concordancia_b19.py` → `b19_concordancia.csv/.md` |
| Significado de Q, R e V (ULTINFO, causa do óbito, nunca tratados, datas) | b20 | `estados` | `resumo_b20.py` → `b20_resumo.md`, `b20_*.csv` |

Os algoritmos estão descritos no [catálogo](../../algoritmos/README.md): P1–P9, A1–A11 e S1.

## Ainda sem script no repositório

- **Comparação com KM, Cox, DeepSurv e Markov** (tabela de óbitos evitados por método). O script ainda não foi trazido para cá.
- **b17 (recidiva).** O código e os resultados estão só no cluster (`resultados/b17_recidiva`).
- **Figuras do manuscrito.** Os `resultado.json` da principal trazem as figuras por câncer (`--figuras 1`). As figuras compostas do artigo ainda não têm script aqui.
