#!/usr/bin/env bash
# b19 (estoques e concordancia) + b20 (significado dos estados), sem treino. Na raiz do projeto:
#   bash codigo/submete_b19_b20.sh      (SB_EXTRA="--partition=X" se precisar)
set -euo pipefail
bash codigo/submete_b19.sh
bash codigo/submete_b20.sh
