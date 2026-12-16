# P9. Estoques por estado em tempo de calendário

**Família:** Modelo por paciente (Artigo 2)  
**Origem:** Artigo 2 (b19, 12/12/2026)  
**Situação:** validado (soma de óbitos igual ao cenário real)

## O que faz

Soma, mês a mês em tempo de calendário, a probabilidade de cada paciente estar em cada estado latente (E, G1–G4, Q, R, V). Conta só enquanto o paciente estaria no registro, até a censura potencial (P7). Faz isso na entrada observada e nos cenários: antecipação de 10%, 20% e 50%, todos em CACON e tratamento duas vezes mais rápido. Usa a rede já treinada, sem novo treino.

## Entradas e saídas

- Entradas: rede treinada (`redeB.pt` da rodada principal); tabela por paciente
- Saídas: `estoques.npz` com as somas por estado, estadiamento original e mês (só agregados)

## Onde está

- [`avalia.py`: estoques](../../projetos/artigo2_caixacinza/codigo/avalia.py#L155) (só roda com `ESTOQUES=1`)
- [`gera_b19.py`](../../projetos/artigo2_caixacinza/codigo/gera_b19.py), [`figura_b19.py`](../../projetos/artigo2_caixacinza/codigo/figura_b19.py), [`submete_b19.sh`](../../projetos/artigo2_caixacinza/codigo/submete_b19.sh)

## Validação

Os óbitos somados pelos estoques coincidem com os do cenário real nos cinco cânceres e ficam a menos de 1% da rodada principal.

## Histórico

| Data | Autor | Mudança |
|---|---|---|
| 2026-12 | grupo (com apoio do Claude) | primeira versão (b19) |
