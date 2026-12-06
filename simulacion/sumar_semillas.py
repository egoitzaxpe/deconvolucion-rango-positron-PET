# Suma las imágenes de DIR_s1, DIR_s2, ... en DIR (para analizar después con fantoma.py DIR)
import glob, sys, numpy as np
B = sys.argv[1] if len(sys.argv) > 1 else "fanT_Ga68"
ds = sorted(d for d in glob.glob(B + "_s*") if d[len(B)+2:].isdigit())
ok = [d for d in ds if "END OF SIMULATION" in open(f"log_{d}.txt", errors="ignore").read()]
print(f"{len(ds)} semillas, {len(ok)} terminadas: {' '.join(ok)}")
if len(ok) < len(ds): print("AVISO: hay simulaciones sin terminar; solo se suman las terminadas")
for n in ("decay", "emiss", "detec"):
    acc = sum(np.fromfile(f"{d}/image_{n}.raw", dtype=np.int32).astype(np.int64) for d in ok)
    acc.astype(np.int32).tofile(f"{B}/image_{n}.raw")
    if n == "decay": print(f"Desintegraciones totales: {acc.sum():.4e}")
print(f"Imágenes sumadas en {B}/  ->  python3 fantoma.py {B}")
