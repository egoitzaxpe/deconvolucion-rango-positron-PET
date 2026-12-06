import sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
def cruce(x, y, nivel):                       # primer cruce descendente desde el máximo
    i0 = int(np.argmax(y))
    for i in range(i0, len(y)-1):
        if y[i] >= nivel > y[i+1]:
            return x[i] + (y[i]-nivel)*(x[i+1]-x[i])/(y[i]-y[i+1])
    return np.nan
def fracciones(iso_id, fichero="../mat/isotope.inp"):
    """Suma las fracciones de B+ y G (ponderadas por la probabilidad de cada cascada CC)."""
    fb = fg = 0.0; dentro = False; p = 1.0
    for l in open(fichero, errors="ignore"):
        t = l.split()
        if not t: continue
        if not dentro:
            if len(t) >= 4 and t[0] == str(iso_id) and t[3][0].isalpha(): dentro = True; nombre = t[3]
            continue
        if t[0].startswith("---"): break
        try:
            if t[0] == "CC": p = float(t[1])
            elif t[0] == "B+": fb += p*float(t[2])
            elif t[0] == "G":  fg += p*float(t[2])
        except (IndexError, ValueError): pass
    return (nombre if dentro else "?"), fb, fg
dirs = sys.argv[1:] or ["psf_F18", "psf_Ga68", "psf_Rb82"]
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8)); res = []
for d in dirs:
    nom = d.replace("psf_", "")
    p = open(f"{d}/main.inp").read().splitlines()[14].split()
    nx, ny, nz, fovt, fova = int(p[1]), int(p[2]), int(p[3]), float(p[4]), float(p[5])
    dx = 10*fovt/nx; c = (nz//2, ny//2, nx//2)
    a = np.fromfile(f"{d}/image_emiss.raw", dtype=np.int32).reshape(nz, ny, nx).astype(float)
    ndec = np.fromfile(f"{d}/image_decay.raw", dtype=np.int32).sum()
    x = (np.arange(nx) - (nx-1)/2) * dx; z = (np.arange(nz) - (nz-1)/2) * 10*fova/nz
    N = a.sum(); w0 = a.sum((0, 1))
    m0 = np.abs(np.fft.rfft(np.fft.ifftshift(w0))); m0 /= m0[0]; f = np.fft.rfftfreq(nx, d=dx)
    # Fracción delta = gammas/rayos X emitidos en el punto de desintegración (no se desplazan).
    # Cada positrón da 2 fotones desplazados; el resto de emisiones están en el vóxel central.
    iso_id = open(f"{d}/source.inp").read().splitlines()[1].split()[3]
    nombre, fb, fg = fracciones(iso_id)
    delta = max(0.0, 1 - 2*fb/(N/ndec)) if fb > 0 else 0.0
    meseta = float(m0[(f >= 2.0) & (f <= 2.5)].mean())       # comprobación: una delta da una meseta en la MTF
    print(f"{nom}: isótopo {iso_id} ({nombre}) B+={fb:.4f} G={fg:.4f} -> emis/des esperado {2*fb+fg:.3f}, medido {N/ndec:.3f}; delta={delta:.3f} (meseta MTF {meseta:.3f})")
    a[c] -= delta*N                                    # quitar el pico delta del vóxel central
    Na = a.sum(); w = a.sum((0, 1)); lsf = w/w.max()
    mtf = (m0 - delta)/(1 - delta)
    fwhm = cruce(x, lsf, 0.5) + cruce(x, lsf[::-1], 0.5)
    fwtm = cruce(x, lsf, 0.1) + cruce(x, lsf[::-1], 0.1)
    rms = np.sqrt((w*x**2).sum()/Na)
    Z, Y, X = np.meshgrid(z, x, x, indexing="ij"); R = np.sqrt(X**2 + Y**2 + Z**2)
    rb = np.arange(0, R.max()+dx, dx); h, _ = np.histogram(R, bins=rb, weights=a)
    nv, _ = np.histogram(R, bins=rb); rc = 0.5*(rb[1:]+rb[:-1])
    dens = np.where(nv > 0, h/np.maximum(nv, 1), 0)/dx**3          # densidad de aniquilación
    g3d = 4*np.pi*rc**2*dens; g3d /= np.trapezoid(g3d, rc) if hasattr(np, "trapezoid") else np.trapz(g3d, rc)
    rmed = (a*R).sum()/Na
    r99 = rc[np.searchsorted(np.cumsum(h)/h.sum(), 0.99)]
    m50 = cruce(f, mtf, 0.5); m10 = cruce(f, mtf, 0.1)
    res.append((nom, ndec, N/ndec, meseta, delta, fwhm, fwtm, rms, rmed, r99, m50, m10))
    ax[0].semilogy(x, lsf, label=nom); ax[1].plot(rc, g3d, label=nom); ax[2].plot(f, mtf, label=nom)
    psf2d = a.sum(0); psf2d /= psf2d.sum()
    np.savez(f"{d}/psf_{nom}.npz", lsf=lsf, x_mm=x, psf2d=psf2d, dx_mm=dx, f=f, mtf=mtf, r_mm=rc, g3d=g3d, delta=delta)
ax[0].set(xlabel="x (mm)", ylabel="LSF normalizada (log)", title="(a) Proyección 1D del rango (LSF)", xlim=(-8, 8), ylim=(1e-4, 1.5))
ax[1].set(xlabel="r (mm)", ylabel=r"$g_{3D}(r)$ (mm$^{-1}$)", title="(b) Distribución radial de aniquilación", xlim=(0, 12))
ax[2].set(xlabel="frecuencia espacial (ciclos/mm)", ylabel="MTF", title="(c) MTF del rango del positrón", xlim=(0, 2.5), ylim=(0, 1.02))
for a_ in ax: a_.grid(alpha=.3); a_.legend()
plt.tight_layout(); plt.savefig("psf_comparacion_v2.png", dpi=300)
print(f"{'Isótopo':8s} {'desint.':>8s} {'emis/des':>8s} {'meseta':>6s} {'delta':>6s} {'FWHM':>6s} {'FWTM':>6s} {'rms1D':>6s} {'<r>3D':>6s} {'r99%':>6s} {'MTF50':>6s} {'MTF10':>6s}")
print(f"{'':8s} {'':>8s} {'':>8s} {'':>6s} {'':>6s} {'(mm)':>6s} {'(mm)':>6s} {'(mm)':>6s} {'(mm)':>6s} {'(mm)':>6s} {'(c/mm)':>6s} {'(c/mm)':>6s}")
for r in res: print(f"{r[0]:8s} {r[1]:8d} {r[2]:8.3f} {r[3]:6.3f} {r[4]:6.3f} {r[5]:6.2f} {r[6]:6.2f} {r[7]:6.2f} {r[8]:6.2f} {r[9]:6.2f} {r[10]:6.2f} {r[11]:6.2f}")
print("Figura: psf_comparacion_v2.png")
