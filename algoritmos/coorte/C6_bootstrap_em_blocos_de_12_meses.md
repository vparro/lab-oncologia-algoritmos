# C6. Bootstrap em blocos de 12 meses

**Família:** Modelo por coorte (Artigo 1)  
**Origem:** Artigo 1  
**Situação:** validado (IC básico)

## O que faz

Reamostra resíduos em blocos de 12 meses alinhados ao calendário e reestima, para intervalos de 95%.

**Versão B10 (12/12/2026).**
- Com `KMBASE=modelo`, o KM de cada réplica é a sobrevida do modelo ajustado com ruído de Greenwood, e não o KM observado. Isso corrige o deslocamento do intervalo onde o modelo se afasta do KM.
- O intervalo recomendado passa a ser o **básico**, [2θ̂ − q97,5; 2θ̂ − q2,5], no lugar do percentil. É calculado em `analise/anaB10.py`.

## Entradas e saídas

- Entradas: ajuste; número de réplicas
- Saídas: réplicas das taxas e da sobrevida

## Onde está

- [`coorte.py`: residuos_bootstrap](../../projetos/artigo1_coorte/coorte.py#L241)
- [`coorte.py`: blocos](../../projetos/artigo1_coorte/coorte.py#L259)
- [`coorte.py`: bootstrap](../../projetos/artigo1_coorte/coorte.py#L320)

## Validação

Cobertura medida no estudo de simulação (C7, 100 séries por célula, variante `gw`): IC básico com média de 93,2% e 3 de 20 células abaixo de 90% (pior: 87%); IC percentil com média de 89,4% e 7 células abaixo de 90% (pior: 65%).

## Histórico

| Data | Autor | Mudança |
|---|---|---|
| 2026-11 | grupo (com apoio do Claude) | primeira versão catalogada |
| 2026-12 | grupo (com apoio do Claude) | KM das réplicas centrado no modelo; IC básico (B10) |
