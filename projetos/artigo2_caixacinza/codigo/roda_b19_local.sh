#!/usr/bin/env bash
# b19 sem SLURM: roda as 5 tarefas em sequencia e gera a figura. Na raiz do projeto: bash codigo/roda_b19_local.sh
set -euo pipefail
export FIM=263 RESID=0 NTHREADS=${NTHREADS:-4} CENSURA=corte ESTOQUES=1
mkdir -p logs/b19 resultados/b19_estoques
python codigo/aplica_estoques.py
python codigo/gera_b19.py resultados
i=0
while IFS= read -r L; do
  [ -z "$L" ] && continue; i=$((i+1))
  echo "[b19] tarefa $i: $L"
  python codigo/roda.py $L > logs/b19/tarefa_$i.log 2>&1 || echo "[b19] tarefa $i FALHOU (ver logs/b19/tarefa_$i.log)"
  grep -E "\[b19\]|\[fim\]" logs/b19/tarefa_$i.log | cut -c1-300 || true
done < tarefas/b19_estoques.txt
python codigo/figura_b19.py resultados/b19_estoques
python codigo/concordancia_b19.py resultados
