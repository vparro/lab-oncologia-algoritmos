# Artigo 1: modelo de estados por coorte (versão B10, dezembro de 2026)

Este é o código que gerou os resultados da versão atual do Artigo 1. É o lote **B10**, rodado no cluster Drummond de 12 a 15/12/2026.

O B10 refaz o B8 com duas mudanças, ligadas por variáveis de ambiente. Sem elas, o código se comporta como no B8.

1. **Termo de KM em incrementos** (`KMTERMO=incremento LAMBDA_KM=1`).
   - O regularizador compara os incrementos de −log S em 17 intervalos de 0 a 60 meses, cada um pesado pela variância de Greenwood do intervalo.
   - O termo antigo comparava o nível de S(t) com λ = 0,1. Ver o algoritmo [C4](../../algoritmos/coorte/C4_estimacao_por_minimos_quadrados_com_regularizador_.md).
2. **KM das réplicas centrado no modelo** (`KMBASE=modelo`), no bootstrap e no bootstrap interno da cobertura.
   - Com isso, o intervalo recomendado passa a ser o **básico**. Ver [C6](../../algoritmos/coorte/C6_bootstrap_em_blocos_de_12_meses.md).

## Dados (não estão no repositório)

O código lê só **agregados**. Eles ficam com o grupo e no cluster, e entram no repositório só depois do acordo com a FOSP.

| Pasta | Conteúdo |
|---|---|
| `dados_2021_sem/` | Séries mensais por estadiamento até dez/2021, sem censura: 5 cânceres × 4 estadiamentos (`<cancer>_ec<i>.xlsx`) |
| `dados_km/` | KM por estadiamento com erro de Greenwood (`<cancer>.json`) |
| `dados_km_ultinfo/` | O mesmo KM, com censura na data da última informação (variante `ult`) |

Os cânceres são `colo` (colorretal), `colo_utero`, `mama`, `prost` e `pulm`.

## Conteúdo

| Arquivo | Função |
|---|---|
| `coorte.py` | Modelo, deconvolução, estimação (custo P1b), bootstrap em blocos, simulação de viés e cobertura, validação temporal |
| `rodar.py` | Uma etapa (`ajuste`, `bootstrap`, `vies`, `cobertura`, `validacao`) para um câncer |
| `etapa_a.py` | Identificabilidade: varredura de W, informação de Fisher e perfil de verossimilhança |
| `gera_tarefas_B10.py` | Gera as 1.065 linhas de comando do B10 em `tarefas/` |
| `submeter_B10.sh` | Submete os blocos ao SLURM; o ajuste roda primeiro e os demais esperam por ele |
| `slurm/tarefa_B.sh` | Uma tarefa do array; partição `cpu`, nó `n01`, ambiente conda `venv_coorte` (`CONDA_ENV` ou `VENV` mudam) |
| `analise/anaB10.py` | Resume uma variante em `anaB10_<variante>.json` |
| `instalar.sh`, `requirements.txt` | Ambiente Python (numpy, scipy, pandas, openpyxl) |

## Como rodar

```bash
bash instalar.sh                                   # uma vez, fora do cluster Drummond
bash submeter_B10.sh                               # todos os blocos
bash submeter_B10.sh B10_ajuste B10_boot           # só alguns
MAXSIM=20 bash submeter_B10.sh                     # no máximo 20 tarefas simultâneas por bloco
for v in gw gw_z gw_par dir ult niv; do python analise/anaB10.py $v; done
```

| Bloco | Tarefas | Duração por tarefa (1 núcleo) |
|---|---|---|
| B10_ajuste | 30 (6 variantes × 5 cânceres, 20 partidas) | 2 a 5 min |
| B10_boot | 130 (500 réplicas na principal, 200 nas outras) | 3 a 10 min |
| B10_vies | 30 | 5 a 15 min |
| B10_validacao | 75 (janelas de 24, 36, 60, 96 e 120 meses) | 2 a 5 min |
| B10_cobertura | 800 (100 séries na principal, 30 nas outras; 200 réplicas internas) | 10 a 60 min |

## Variantes

| Variante | Papel no artigo |
|---|---|
| `gw` | **Principal**: resíduos do bootstrap centrados |
| `gw_z` | Sensibilidade: resíduos padronizados (z-score) |
| `gw_par` | Sensibilidade: Monte Carlo paramétrico |
| `dir` | Estrutura alternativa: progressão direta z_k → z4 (`PROG=direto` também na análise) |
| `ult` | Censura alternativa: KM com censura na DTULTINFO |
| `niv` | Ponte com o B8: termo antigo em níveis (λ = 0,1) com a correção do KMbase |

## De onde vem cada resultado do artigo

Veja [`REPRODUCAO.md`](REPRODUCAO.md).
