#!/bin/bash
# Lanza N copias de un directorio PeneloPET con semillas distintas, en paralelo.
# Uso: bash lanzar_paralelo.sh DIR N TIEMPO_s      p.ej.: bash lanzar_paralelo.sh fanT_Ga68 4 0.1
B=${1:-fanT_Ga68}; N=${2:-4}; T=${3:-0.1}
for i in $(seq 1 $N); do
  d=${B}_s$i; rm -rf $d; cp -r $B $d; rm -f $d/image_*.raw $d/*.dat
  sed -i "1s/^[[:space:]]*[0-9]*[[:space:]]*[0-9]*/$((12345+1013*i)) $((54321+7717*i))/" $d/main.inp
  sed -i "2s/^[[:space:]]*[0-9.eE+-]*/$T/" $d/main.inp
  echo "$d: $(sed -n 1p $d/main.inp | cut -c1-30) | $(sed -n 2p $d/main.inp | cut -c1-12)"
  nohup bash -c "time ./penelopet.x $d" > log_$d.txt 2>&1 &
done
echo "Lanzados $N procesos. Seguimiento:  grep -c 'END OF SIMULATION' log_${B}_s*.txt"
