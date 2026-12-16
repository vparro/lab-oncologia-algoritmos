# A10. Concordância modelo × Kaplan-Meier por equivalência

**Família:** Avaliação e validação  
**Origem:** Artigo 2 (b19b, 14/12/2026)  
**Situação:** em uso

## O que faz

Trata o modelo e o KM como dois estimadores do mesmo S(t), sem tomar nenhum dos dois como verdade.
- Faz um bootstrap pareado dos pacientes de teste (B = 1000). Em cada reamostra, calcula o KM e a média das curvas do modelo nos mesmos pacientes.
- Se houver os bootstraps do treino, soma a variância do treino do modelo.
- Classifica cada estadiamento por um teste de equivalência (TOST, IC de 90%) com margem de ±3 pp:
  - **equivalente:** o IC cabe na margem;
  - **largo:** o IC é largo demais para decidir;
  - **discordante:** o IC exclui o zero.

## Entradas e saídas

- Entradas: bloco `concordancia` do `resultado.json` do b19; bootstraps `final_a15_sr`
- Saídas: `b19_concordancia.csv/.md` e figura

## Onde está

- [`avalia.py`: km_rapido](../../projetos/artigo2_caixacinza/codigo/avalia.py#L194)
- [`concordancia_b19.py`](../../projetos/artigo2_caixacinza/codigo/concordancia_b19.py)

## Validação

Resultado no Artigo 2: 8 equivalentes, 8 largos e 4 discordantes entre as 20 células.

## Histórico

| Data | Autor | Mudança |
|---|---|---|
| 2026-12 | grupo (com apoio do Claude) | primeira versão (b19b) |
