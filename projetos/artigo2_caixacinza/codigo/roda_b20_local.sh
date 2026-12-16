#!/usr/bin/env bash
# b20 sem SLURM: na raiz do projeto, bash codigo/roda_b20_local.sh
set -euo pipefail
export FIM=263 RESID=0 NTHREADS=${NTHREADS:-4} CENSURA=corte ESTADOS=1
mkdir -p logs/b20 resultados/b20_estados
python codigo/aplica_estados.py
python codigo/gera_b20.py resultados
i=0
while IFS= read -r L; do
  [ -z "$L" ] && continue; i=$((i+1)); echo "[b20] tarefa $i"
  python codigo/roda.py $L > logs/b20/tarefa_$i.log 2>&1 || echo "[b20] tarefa $i FALHOU (ver logs/b20/tarefa_$i.log)"
  grep -E "\[b20\]|\[fim\]" logs/b20/tarefa_$i.log | cut -c1-300 || true
done < tarefas/b20_estados.txt
python codigo/resumo_b20.py resultados/b20_estados
