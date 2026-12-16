# C4. Estimação por mínimos quadrados com regularizador de sobrevida

**Família:** Modelo por coorte (Artigo 1)  
**Origem:** Artigo 1  
**Situação:** validado

## O que faz

Ajusta as 13 taxas às séries mensais por estadiamento, com o custo P1b: incrementos das séries com variância binomial natural Σq(1−q) e dispersão de Pearson φ, mais λ_KM vezes um termo de Kaplan-Meier. Região de confiança com limites, várias partidas.

**Termo de KM (versão B10, 12/12/2026).** Com `KMTERMO=incremento LAMBDA_KM=1`, o termo compara os incrementos de −log S em 17 intervalos (bordas 0, 1, 2, 3, 4, 5, 6, 9, 12, 15, 18, 24, 30, 36, 42, 48, 54 e 60 meses), cada um dividido pela raiz do incremento da variância de Greenwood de log S. Os incrementos são quase independentes e cada óbito entra uma vez, por isso o peso natural é λ = 1. O termo antigo (`KMTERMO=nivel`, λ = 0,1) comparava o nível de S(t), com resíduos acumulados e correlacionados; continua disponível para reproduzir o B8.

## Entradas e saídas

- Entradas: séries por estadiamento; KM por estadiamento (`dados_km/`)
- Saídas: taxas estimadas e custo

## Onde está

- [`coorte.py`: residuos](../../projetos/artigo1_coorte/coorte.py#L178)
- [`coorte.py`: estima](../../projetos/artigo1_coorte/coorte.py#L187)

## Validação

B10 (variante principal `gw`): viés de S(60) de no máximo 0,5 pp em módulo; distância ao KM de no máximo 1,9 pp (pulmão EC1); erro de óbitos na validação de 60 meses de 8,0% a 13,7%.

## Histórico

| Data | Autor | Mudança |
|---|---|---|
| 2026-11 | grupo (com apoio do Claude) | primeira versão catalogada |
| 2026-12 | grupo (com apoio do Claude) | termo de KM em incrementos com peso de Greenwood e λ = 1 (B10) |
