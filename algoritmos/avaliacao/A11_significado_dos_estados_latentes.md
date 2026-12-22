# A11. Significado dos estados latentes

**Família:** Avaliação e validação  
**Origem:** Artigo 2 (b20, 13/12/2026)  
**Situação:** em uso

## O que faz

Calcula, pelo algoritmo forward (P2), a probabilidade de cada paciente estar em cada estado dado o que o registro mostra dele. Depois cruza essas probabilidades com o que o registro sabe e o modelo não usa:
- **No mês da última informação (vivos):** com ULTINFO (vivo com ou sem câncer).
- **No mês do óbito:** com a causa (câncer ou outra).
- **No fim do seguimento:** para os nunca tratados, com o motivo do não tratamento.
- **Em geral:** o tempo desde a entrada e as datas da última informação.

## Entradas e saídas

- Entradas: rede treinada; tabela por paciente
- Saídas: tabelas agregadas no `resultado.json` e `b20_*.csv`

## Onde está

- [`avalia.py`: resume](../../projetos/artigo2_caixacinza/codigo/avalia.py#L239) (só roda com `ESTADOS=1`)
- [`gera_b20.py`](../../projetos/artigo2_caixacinza/codigo/gera_b20.py), [`resumo_b20.py`](../../projetos/artigo2_caixacinza/codigo/resumo_b20.py), [`submete_b20.sh`](../../projetos/artigo2_caixacinza/codigo/submete_b20.sh)

## Validação

Verificação de coerência clínica. Não há verdade conhecida.

## Histórico

| Data | Autor | Mudança |
|---|---|---|
| 2026-12 | grupo (com apoio do Claude) | primeira versão (b20) |
