# ver_psfT.py — Parte B, paso 1: PSF del rango con transporte completo (annihilation.dat) frente al modo rápido (rangefile)
# Uso: python3 ver_psfT.py psfT_Ga68 [psf_Ga68]      (el segundo directorio debe contener psf_Ga68.npz de ver_psf.py v2)
import sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

dT = sys.argv[1]; dR = sys.argv[2] if len(sys.argv) > 2 else dT.replace("psfT", "psf")
nom = dR.split("_", 1)[1]
filas = []
for l in open(f"{dT}/annihilation.dat", errors="ignore"):
    try:
        v = [float(t.replace("D", "E")) for t in l.split()]
        if len(v) >= 3: filas.append(v[:3])
    except ValueError: pass
P = np.array(filas)
src = [float(t) for t in open(f"{dT}/source.inp").read().splitlines()[1].split()[5:8]]
P = P - np.array(src)                                  # posición relativa a la fuente
esc = 10.0 if np.percentile(np.abs(P), 99) < 3 else 1.0  # cm -> mm (el manual usa cm)
P *= esc; x, y, z = P.T; r = np.sqrt((P**2).sum(1)); N = len(r)
print(f"{dT}: {N} aniquilaciones leídas (unidades {'cm->mm' if esc == 10 else 'mm'}); "
      f"centro medio = ({x.mean():+.3f}, {y.mean():+.3f}, {z.mean():+.3f}) mm")

def cruce(xx, yy, nivel):
    i0 = int(np.argmax(yy))
    for i in range(i0, len(yy)-1):
        if yy[i] >= nivel > yy[i+1]: return xx[i] + (yy[i]-nivel)*(xx[i+1]-xx[i])/(yy[i]-yy[i+1])
    return np.nan
dx = 0.2; be = np.arange(-20.1, 20.1 + 1e-9, dx); xc = 0.5*(be[1:] + be[:-1])
lsf = np.concatenate([np.histogram(c, be)[0] for c in (x, y, z)]).reshape(3, -1).mean(0)   # media de los 3 ejes (isótropo)
lsf = lsf/lsf.max()
f = np.linspace(0, 2.5, 251)
mtf = np.array([np.mean([np.cos(2*np.pi*fi*c).mean() for c in (x, y, z)]) for fi in f])  # MTF exacta (sin binning)
rb = np.arange(0, 20 + 1e-9, 0.1); rcen = 0.5*(rb[1:] + rb[:-1]); g3d = np.histogram(r, rb)[0]/N/0.1
rms = np.sqrt(np.mean([np.mean(c**2) for c in (x, y, z)]))
T = dict(rmed=r.mean(), rms1D=rms, r99=np.percentile(r, 99), rmax=r.max(),
         FWHM=cruce(xc, lsf, .5) + cruce(xc, lsf[::-1], .5), FWTM=cruce(xc, lsf, .1) + cruce(xc, lsf[::-1], .1),
         MTF50=cruce(f, mtf, .5), MTF10=cruce(f, mtf, .1))
err_r = r.std()/np.sqrt(N)

R = None
try:
    R = np.load(f"{dR}/psf_{nom}.npz"); rR, gR = R["r_mm"], R["g3d"]
    cdf = np.cumsum(gR)*np.gradient(rR); cdf /= cdf[-1]
    TR = dict(rmed=np.trapezoid(rR*gR, rR) if hasattr(np, "trapezoid") else np.trapz(rR*gR, rR),
              rms1D=np.sqrt((R["lsf"]*R["x_mm"]**2).sum()/R["lsf"].sum()), r99=float(np.interp(.99, cdf, rR)), rmax=np.nan,
              FWHM=cruce(R["x_mm"], R["lsf"], .5) + cruce(R["x_mm"], R["lsf"][::-1], .5),
              FWTM=cruce(R["x_mm"], R["lsf"], .1) + cruce(R["x_mm"], R["lsf"][::-1], .1),
              MTF50=cruce(R["f"], R["mtf"], .5), MTF10=cruce(R["f"], R["mtf"], .1))
except Exception as e:
    print(f"(sin comparación con el modo rápido: {e})"); TR = None

print(f"\n{'':10s}{'<r>3D':>8s}{'rms1D':>8s}{'r99':>8s}{'rmax':>8s}{'FWHM':>8s}{'FWTM':>8s}{'MTF50':>8s}{'MTF10':>8s}")
print(f"{'':10s}{'(mm)':>8s}{'(mm)':>8s}{'(mm)':>8s}{'(mm)':>8s}{'(mm)':>8s}{'(mm)':>8s}{'(c/mm)':>8s}{'(c/mm)':>8s}")
for lab, t in [("completo", T), ("rápido", TR)]:
    if t: print(f"{lab:10s}" + "".join(f"{t[k]:8.2f}" for k in ["rmed", "rms1D", "r99", "rmax", "FWHM", "FWTM", "MTF50", "MTF10"]))
print(f"(error estadístico de <r>3D en transporte completo: ±{err_r:.3f} mm)")

fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
ax[0].semilogy(xc, lsf, "C3-", label="transporte completo"); ax[1].plot(rcen, g3d, "C3-", label="transporte completo")
ax[2].plot(f, mtf, "C3-", label="transporte completo")
if R is not None:
    ax[0].semilogy(R["x_mm"], R["lsf"], "k--", label="modo rápido (rangefile)"); ax[1].plot(rR, gR, "k--", label="modo rápido (rangefile)")
    ax[2].plot(R["f"], R["mtf"], "k--", label="modo rápido (rangefile)")
ax[0].set(xlabel="x (mm)", ylabel="LSF normalizada (log)", title=f"(a) LSF {nom} en agua", xlim=(-10, 10), ylim=(1e-4, 1.5))
ax[1].set(xlabel="r (mm)", ylabel=r"$g_{3D}(r)$ (mm$^{-1}$)", title="(b) Distribución radial de aniquilación", xlim=(0, 12))
ax[2].set(xlabel="frecuencia (ciclos/mm)", ylabel="MTF", title="(c) MTF del rango", xlim=(0, 2.5), ylim=(0, 1.02))
for a in ax: a.grid(alpha=.3); a.legend()
plt.tight_layout(); plt.savefig(f"psfT_{nom}.png", dpi=200)
np.savez(f"{dT}/psfT_{nom}.npz", x_mm=xc, lsf=lsf, f=f, mtf=mtf, r_mm=rcen, g3d=g3d, N=N)
print(f"Figura: psfT_{nom}.png")
