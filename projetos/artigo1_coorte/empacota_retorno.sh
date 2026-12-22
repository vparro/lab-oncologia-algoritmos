#!/bin/bash
# Junta os resultados (so agregados) e os logs de erro num zip para enviar de volta.
set -e; D=$(date +%Y%m%d_%H%M)
grep -l -i "error\|traceback" logs/a1_P*.out 2>/dev/null > /tmp/erros_P.txt || true
zip -qr retorno_P58P65_$D.zip resultados_P tarefas/P*.txt $(cat /tmp/erros_P.txt)
echo "retorno_P58P65_$D.zip  ($(du -h retorno_P58P65_$D.zip | cut -f1));  tarefas com erro: $(wc -l < /tmp/erros_P.txt)"
