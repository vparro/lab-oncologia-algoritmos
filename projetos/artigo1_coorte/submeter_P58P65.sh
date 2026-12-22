#!/bin/bash
# P58, P63 e P65 do Artigo 1 (21/12/2026). Precisa do B10 ja rodado em resultados_B/b10_gw/ (ajuste, boot e val).
# Uso: bash submeter_P58P65.sh                    (todos os blocos)
#      bash submeter_P58P65.sh P58 P65_rapido     (so os indicados)
#      MAXSIM=20 bash submeter_P58P65.sh          (no maximo 20 tarefas simultaneas por bloco)
#      DADOS_2023=dados_2023 bash submeter_P58P65.sh P65_deficit   (discrepancia 2022-23, com as series ate mai/2023)
set -e; mkdir -p logs resultados_P
for f in resultados_B/b10_gw/ajuste_colo_entrada.json; do [ -f $f ] || { echo "falta $f: rode na pasta do B10"; exit 1; }; done
python gera_tarefas_P58P65.py
BL=${*:-P58 P65_rapido P65_perfil P65_sint P65_mg P65_remS}
for b in $BL; do
  [ -s tarefas/$b.txt ] || { echo "$b: sem tarefas (pulado)"; continue; }
  n=$(grep -c . tarefas/$b.txt)
  echo "$b: $n tarefas, job $(sbatch --parsable --export=ALL,BLOCO=$b --job-name=a1_$b --array=0-$((n-1))%${MAXSIM:-50} slurm/tarefa_B.sh)"
done
