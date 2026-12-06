#!/bin/bash
# Crea fan_F18, fan_Ga68 y fan_Rb82 a partir de psf_* (mismo scanner y objeto de agua).
# Uso: bash preparar_fantoma.sh [tiempo_s]   (por defecto 1.0 s ~ 1.4e7 desintegraciones)
T=${1:-1.0}
for par in F18:1 Ga68:6 Rb82:7; do
  iso=${par%%:*}; id=${par##*:}; d=fan_$iso
  rm -rf $d && cp -r psf_$iso $d && rm -f $d/image_*.raw $d/*.npz $d/*.dat
  sed -i "2s/^[[:space:]]*[0-9.eE+-]*/$T/" $d/main.inp
  sed -i '15s/.*/T 220 220 31 4.4 3.1          [Write Image; X Y Z voxels, Transaxial and Axial FOV (cm)]/' $d/main.inp
  {
  echo "!TYPE ACT UNITS ISOTOPE MAT X Y Z R1 R2 H PH_INC TH_INC PH TH TH1 TH2"
  echo "C 6E5   T $id 1  0.00  0.00 0 0 1.50 3.0 0 0 0 0 0 180"
  echo "C 1.8E6 T $id 1 -1.10 -0.50 0 0 0.05 3.0 0 0 0 0 0 180"
  echo "C 1.8E6 T $id 1 -0.75 -0.50 0 0 0.10 3.0 0 0 0 0 0 180"
  echo "C 1.8E6 T $id 1 -0.30 -0.50 0 0 0.15 3.0 0 0 0 0 0 180"
  echo "C 1.8E6 T $id 1  0.25 -0.50 0 0 0.20 3.0 0 0 0 0 0 180"
  echo "C 1.8E6 T $id 1  0.90 -0.50 0 0 0.25 3.0 0 0 0 0 0 180"
  echo "c 0     T $id 1 -0.60  0.45 0 0 0.27 3.0 0 0 0 0 0 180"
  echo "c 0     T $id 1  0.60  0.45 0 0 0.27 3.0 0 0 0 0 0 180"
  echo "END"
  } > $d/source.inp
  echo "== $d: main.inp líneas 2 y 15 =="; sed -n '2p;15p' $d/main.inp
done
