# fantoma.py — Parte C del póster: maniquí PeneloPET + deconvolución (Wiener y Richardson-Lucy)
# Uso (desde ~/PeneloPET/work):
#   python3 fantoma.py fan_Ga68                       # solo rango, estadística MC completa
#   python3 fantoma.py fan_Ga68 --det 1.5 --cuentas 2e6    # + resolución del sistema (Inveon NEMA NU4, ~1.5 mm) + ruido de bajas cuentas
# Necesita psf_<iso>/psf_<iso>.npz (generado por ver_psf.py v2) y ../mat/isotope.inp
import sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------- geometría del maniquí (mm) — debe coincidir con preparar_fantoma.sh ----------------
R_BG, H_BG, A_BG, A_ROD = 15.0, 30.0, 1.0, 4.0
Y_ROD = -5.0
RODS = [(1, -11.0), (2, -7.5), (3, -3.0), (4, 2.5), (5, 9.0)]          # (diámetro, x centro)
COLD = [("agua", -6.0, 4.5), ("aire", 6.0, 4.5)]; R_COLD = 2.7
BG_ROI = (0.0, 10.0, 2.0)                                                # (x, y, radio) fondo uniforme
Z_SLAB = 5.0                                                             # se suman los cortes con |z| <= 5 mm

args = sys.argv[1:]
d = args[0]; nom = d.split("_", 1)[1]
opt = lambda k, v: float(args[args.index(k)+1]) if k in args else v
FWHM_DET, CUENTAS, KMAX = opt("--det", 0.0), opt("--cuentas", 0.0), int(opt("--iter", 400))
tag = (nom if d.startswith("fan_") else d.strip("/")) + (f"_det{FWHM_DET:g}" if FWHM_DET else "") + (f"_{CUENTAS:.0e}".replace("+", "") if CUENTAS else "")
rng = np.random.default_rng(1)

def fracciones(iso_id, fichero="../mat/isotope.inp"):
    fb = fg = 0.0; dentro = False; p = 1.0
    for l in open(fichero, errors="ignore"):
        t = l.split()
        if not t: continue
        if not dentro:
            if len(t) >= 4 and t[0] == str(iso_id) and t[3][0].isalpha(): dentro = True
            continue
        if t[0].startswith("---"): break
        try:
            if t[0] == "CC": p = float(t[1])
            elif t[0] == "B+": fb += p*float(t[2])
            elif t[0] == "G":  fg += p*float(t[2])
        except (IndexError, ValueError): pass
    return fb, fg

# ---------------- lectura de imágenes PeneloPET ----------------
p = open(f"{d}/main.inp").read().splitlines()[14].split()
nx, ny, nz, fovt, fova = int(p[1]), int(p[2]), int(p[3]), float(p[4]), float(p[5])
dx, dz = 10*fovt/nx, 10*fova/nz
dec3 = np.fromfile(f"{d}/image_decay.raw", dtype=np.int32).reshape(nz, ny, nx).astype(float)
emi3 = np.fromfile(f"{d}/image_emiss.raw", dtype=np.int32).reshape(nz, ny, nx).astype(float)
z = (np.arange(nz) - (nz-1)/2)*dz; sl = np.abs(z) <= Z_SLAB + 1e-6
iso_id = open(f"{d}/source.inp").read().splitlines()[1].split()[3]
fb, fg = fracciones(iso_id)
k_tot = emi3.sum()/dec3.sum() - 2*fb                # sesgado: las aniquilaciones que caen fuera de la rejilla no se cuentan
try:                                                # mejor: delta medido con la fuente puntual (Simulación A, todo dentro de la rejilla)
    dlt = float(np.load(f"psf_{nom}/psf_{nom}.npz")["delta"]); k_prompt = 2*fb*dlt/(1 - dlt)
except Exception:
    dlt = None; k_prompt = k_tot
print(f"Fotones prompt/des: {k_prompt:.4f} (delta PSF={dlt}); con totales del maniquí saldría {k_tot:.4f} -> "
      f"aniquilaciones fuera de la rejilla: {100*(k_prompt - k_tot)/(2*fb):.2f} %")
dec = dec3[sl].sum(0); emi = emi3[sl].sum(0)
ann = (emi - k_prompt*dec)/(2*fb)                  # aniquilaciones por desintegración (lo que ve el PET, sin detector), misma escala que dec
print(f"{d}: {dec3.sum():.0f} desintegraciones, emis/des={emi3.sum()/dec3.sum():.3f}, B+={fb:.4f} -> fotones prompt/des={k_prompt:.3f}")
print(f"Losa |z|<={Z_SLAB} mm: {sl.sum()} cortes, {dec.sum():.3e} desintegraciones, {fb*ann.sum():.3e} aniquilaciones")

# ---------------- imagen ideal (con volumen parcial, supermuestreo 5x5) ----------------
x = (np.arange(nx) - (nx-1)/2)*dx; y = (np.arange(ny) - (ny-1)/2)*dx
def ideal_map(ss=5):
    o = (np.arange(ss) - (ss-1)/2)/ss*dx; f = np.zeros((ny, nx))
    for oy in o:
        for ox in o:
            X, Y = np.meshgrid(x+ox, y+oy)
            g = np.where(X**2+Y**2 <= R_BG**2, A_BG, 0.0)
            for D, xc in RODS: g = np.where((X-xc)**2+(Y-Y_ROD)**2 <= (D/2)**2, A_ROD, g)
            for _, xc, yc in COLD: g = np.where((X-xc)**2+(Y-yc)**2 <= R_COLD**2, 0.0, g)
            f += g
    return f/ss**2
ideal = ideal_map()
# orientación de los ejes de PeneloPET respecto a (x, y): se elige la simetría que mejor encaja con la verdad MC
cands = {"id": lambda a: a, "flip y": lambda a: a[::-1], "flip x": lambda a: a[:, ::-1], "rot180": lambda a: a[::-1, ::-1],
         "T": lambda a: a.T, "T flip y": lambda a: a.T[::-1], "T flip x": lambda a: a.T[:, ::-1], "T rot180": lambda a: a.T[::-1, ::-1]}
cor = {k: np.corrcoef(fn(dec).ravel(), ideal.ravel())[0, 1] for k, fn in cands.items()} if nx == ny else {"id": 1.0}
best = max(cor, key=cor.get); fix = cands[best]
print(f"Orientación detectada: '{best}' (correlación {cor[best]:.3f}; siguiente {sorted(cor.values())[-2] if len(cor)>1 else 0:.3f})")
dec, ann = fix(dec), fix(ann)
s = ideal.sum()/dec.sum(); dec *= s; ann *= s     # unidades de concentración (fondo = 1)

# ---------------- kernel: psf2d de la Simulación A (+ detector opcional) ----------------
K = np.load(f"psf_{nom}/psf_{nom}.npz"); k2 = K["psf2d"]; dxk = float(K["dx_mm"])
def rebin(a, dxo, dxn):                            # remuestreo conservando el área (integral acumulada)
    n = a.shape[0]; eo = (np.arange(n+1) - n/2)*dxo
    m = 2*int(n*dxo/2/dxn) + 1; en = (np.arange(m+1) - m/2)*dxn
    for ax_ in (0, 1):
        c = np.concatenate([np.zeros_like(np.take(a, [0], ax_)), np.cumsum(a, ax_)], ax_)
        c = np.apply_along_axis(lambda v: np.interp(en, eo, v), ax_, c); a = np.diff(c, axis=ax_)
    return a
if abs(dxk - dx) > 1e-6: k2 = rebin(k2, dxk, dx); print(f"Kernel remuestreado de {dxk} a {dx} mm")
k2 = k2/k2.sum()
P = int(2**np.ceil(np.log2(max(ny, nx) + k2.shape[0])))
def otf(k):
    Kp = np.zeros((P, P)); a, b = k.shape; Kp[:a, :b] = k
    return np.fft.rfft2(np.roll(Kp, (-(a//2), -(b//2)), (0, 1)))
Hr = otf(k2)
if FWHM_DET:
    sg = FWHM_DET/2.3548; m = 2*int(4*sg/dx)+1; t = (np.arange(m)-(m-1)/2)*dx
    gk = np.exp(-(t[:, None]**2 + t[None, :]**2)/(2*sg**2)); Hd = otf(gk/gk.sum())
else: Hd = 1.0
H = Hr*Hd
pad = lambda a: np.pad(a, ((0, P-a.shape[0]), (0, P-a.shape[1])))
conv = lambda a, Hf: np.fft.irfft2(np.fft.rfft2(pad(a))*Hf, s=(P, P))[:ny, :nx]
corr = lambda a, Hf: np.fft.irfft2(np.fft.rfft2(pad(a))*np.conj(Hf), s=(P, P))[:ny, :nx]

# ---------------- imagen medida g ----------------
modelo = conv(dec, Hr)                             # modelo LSI: verdad MC * aPSF
g = conv(ann, Hd) if FWHM_DET else ann.copy()
if CUENTAS:
    lam = np.clip(g, 0, None); f_ = CUENTAS/(lam.sum()/s); g = rng.poisson(lam/s*f_)*s/f_
    print(f"Ruido de bajas cuentas: {CUENTAS:.1e} cuentas en el corte")

# ---------------- métricas ----------------
X, Y = np.meshgrid(x, y); disk = lambda xc, yc, r: (X-xc)**2 + (Y-yc)**2 <= r**2
m_bg = disk(*BG_ROI); m_ph = disk(0, 0, R_BG)
def ssim(a, b, L=A_ROD, sig=1.5):
    t_ = np.arange(-5, 6); w = np.exp(-(t_[:, None]**2+t_[None, :]**2)/(2*sig**2)); Hw = otf(w/w.sum())
    mu_a, mu_b = conv(a, Hw), conv(b, Hw)
    va, vb, cab = conv(a*a, Hw)-mu_a**2, conv(b*b, Hw)-mu_b**2, conv(a*b, Hw)-mu_a*mu_b
    C1, C2 = (0.01*L)**2, (0.03*L)**2
    return float((((2*mu_a*mu_b+C1)*(2*cab+C2))/((mu_a**2+mu_b**2+C1)*(va+vb+C2)))[m_ph].mean())
def metricas(img):
    mb, sb = img[m_bg].mean(), img[m_bg].std()
    rc = [img[disk(xc, Y_ROD, max(D/4, dx))].mean()/(A_ROD/A_BG*mb) for D, xc in RODS]
    sor = [100*img[disk(xc, yc, R_COLD/2)].mean()/mb for _, xc, yc in COLD]
    cnr = abs(img[disk(-3.0, Y_ROD, 0.75)].mean() - mb)/sb if sb > 0 else np.nan
    mse = ((img - ideal)[m_ph]**2).mean()
    return dict(STD=100*sb/mb, RC1=rc[0], RC2=rc[1], RC3=rc[2], RC4=rc[3], RC5=rc[4], SORagua=sor[0], SORaire=sor[1],
                CNR3=cnr, RMSE=np.sqrt(mse), PSNR=10*np.log10(A_ROD**2/max(mse, 1e-12)), SSIM=ssim(img, ideal))

# ---------------- Wiener (K óptimo por barrido) ----------------
G = np.fft.rfft2(pad(g)); A2 = np.abs(H)**2
def wiener(Kw): return np.fft.irfft2(G*np.conj(H)/(A2 + Kw), s=(P, P))[:ny, :nx]
Ks = np.logspace(-5, 0, 41); err = [np.sqrt(((wiener(k_)-ideal)[m_ph]**2).mean()) for k_ in Ks]
Kopt = Ks[int(np.argmin(err))]; f_w = wiener(Kopt)
print(f"Wiener: K óptimo = {Kopt:.2e}")

# ---------------- Richardson-Lucy (= MLEM en espacio imagen) ----------------
gp = np.clip(g, 0, None); f_rl = np.full_like(gp, gp[m_ph].mean())*m_ph + 1e-6
hist, imgs = [], {}
for it in range(1, KMAX+1):
    f_rl = f_rl*corr(gp/np.maximum(conv(f_rl, H), 1e-9), H)
    hist.append((it, np.sqrt(((f_rl-ideal)[m_ph]**2).mean()), ssim(f_rl, ideal), 100*f_rl[m_bg].std()/f_rl[m_bg].mean()))
    if it in (20, 50, KMAX): imgs[it] = f_rl.copy()
    if it == 1 or hist[-1][1] <= min(h[1] for h in hist): kbest, f_best = it, f_rl.copy()
hist = np.array(hist); print(f"RL: mínimo RMSE en k = {kbest}")
if kbest == KMAX: print(f"AVISO: el mínimo de RMSE está en la última iteración (k={KMAX}); el óptimo real está más allá. Repite con --iter {2*KMAX}")

# ---------------- resultados ----------------
casos = {"Ideal": ideal, "Verdad MC (desint.)": dec, "Medida (aniq.)": g, f"Wiener K={Kopt:.1e}": f_w,
         "RL k=20": imgs.get(20, f_rl), f"RL k={kbest} (óptimo)": f_best}
res = {k_: metricas(v) for k_, v in casos.items()}
cols = list(next(iter(res.values())).keys())
print(f"\n{'Imagen':24s}" + "".join(f"{c:>8s}" for c in cols))
for k_, r in res.items(): print(f"{k_:24s}" + "".join(f"{r[c]:8.3f}" for c in cols))
with open(f"metricas_{tag}.csv", "w") as fo:
    fo.write("imagen," + ",".join(cols) + "\n")
    for k_, r in res.items(): fo.write(k_ + "," + ",".join(f"{r[c]:.5g}" for c in cols) + "\n")
b4 = lambda a: a[:ny//4*4, :nx//4*4].reshape(ny//4, 4, nx//4, 4).sum((1, 3))      # bloques de 0.8 mm para reducir ruido
mb4 = b4(m_ph.astype(float)) == 16
sesgo = 100*(ann[m_ph].sum() - modelo[m_ph].sum())/modelo[m_ph].sum()
rel = np.sqrt(((b4(ann) - b4(modelo))[mb4]**2).mean())/b4(modelo)[mb4].mean()
ruido = np.sqrt((b4(np.abs(ann))[mb4]/s + b4(modelo)[mb4]/s).mean())/(b4(modelo)[mb4]/s).mean()   # Poisson esperado (aprox.)
print(f"\nValidación del modelo LSI (aniq. PeneloPET frente a verdad MC * aPSF): sesgo {sesgo:+.2f} %, "
      f"RMS de la diferencia en bloques de 0.8 mm {100*rel:.2f} % (ruido de Poisson esperado ~{100*ruido:.2f} %)")
np.savez(f"fantoma_{tag}.npz", ideal=ideal, dec=dec, ann=ann, g=g, wiener=f_w, rl_best=f_best, rl20=imgs.get(20, f_rl),
         modelo=modelo, x_mm=x, y_mm=y, kernel=k2, Kopt=Kopt, kbest=kbest, hist=hist)

fig = plt.figure(figsize=(20, 9.5)); ext = [x[0]-dx/2, x[-1]+dx/2, y[0]-dx/2, y[-1]+dx/2]
kw_ = [c for c in res if c.startswith("Wiener")][0]; kr_ = [c for c in res if "óptimo" in c][0]
for i, (k_, v, rk) in enumerate([("Ideal f", ideal, "Ideal"), (f"Medida g ({nom}, PeneloPET)", g, "Medida (aniq.)"),
                                 (f"Wiener (K={Kopt:.1e})", f_w, kw_), (f"Richardson-Lucy (k={kbest})", f_best, kr_)]):
    a_ = fig.add_subplot(2, 4, i+1); im = a_.imshow(v, origin="lower", extent=ext, cmap="inferno", vmin=0, vmax=1.15*A_ROD)
    r = res[rk]
    a_.set_title(f"({'abcd'[i]}) {k_}\nSSIM={r['SSIM']:.3f}  SOR$_{{aire}}$={r['SORaire']:.1f}%", fontsize=11)
    a_.axhline(Y_ROD, color="c", lw=.6, ls="--"); a_.set_xlabel("x (mm)"); a_.set_ylabel("y (mm)")
    a_.set_xlim(-R_BG-2, R_BG+2); a_.set_ylim(-R_BG-2, R_BG+2)
fig.colorbar(im, ax=fig.axes[:4], fraction=0.015, label="actividad relativa")
fila = np.abs(y - Y_ROD) <= dx
a_ = fig.add_subplot(2, 4, 5)
for lab, v, st in [("Ideal", ideal, "k-"), ("Medida (PeneloPET)", g, "C0-"), ("Modelo LSI: verdad MC * aPSF", conv(dec, H), "C1--"),
                   ("Wiener", f_w, "C2-"), ("RL", f_best, "C3-")]:
    a_.plot(x, v[fila].mean(0), st, lw=1.3, label=lab)
a_.set(xlabel="x (mm)", ylabel="actividad relativa", title=f"(e) Perfil por las varillas (y={Y_ROD} mm)", xlim=(-R_BG, R_BG)); a_.legend(fontsize=8); a_.grid(alpha=.3)
a_ = fig.add_subplot(2, 4, 6)
a_.plot(hist[:, 0], hist[:, 1], "C3-", label="RL: RMSE"); a_.axhline(res[[c for c in res if c.startswith("Wiener")][0]]["RMSE"], color="C2", ls="--", label="Wiener: RMSE")
a_.axhline(res["Medida (aniq.)"]["RMSE"], color="C0", ls=":", label="sin corregir"); a_.set(xlabel="iteración k", ylabel="RMSE", title="(f) Semiconvergencia de RL")
a2 = a_.twinx(); a2.plot(hist[:, 0], hist[:, 3], "C7-", lw=.8); a2.set_ylabel("%STD fondo (gris)"); a_.legend(fontsize=8); a_.grid(alpha=.3)
a_ = fig.add_subplot(2, 4, 7); Ds = [D for D, _ in RODS]
for k_, st in [("Medida (aniq.)", "C0o-"), ([c for c in res if c.startswith("Wiener")][0], "C2s-"), ([c for c in res if "óptimo" in c][0], "C3^-")]:
    a_.plot(Ds, [res[k_][f"RC{D}"] for D in Ds], st, label=k_.split(" K=")[0])
a_.axhline(1, color="k", lw=.8); a_.set(xlabel="diámetro de la varilla (mm)", ylabel="RC", title="(g) Recuperación de contraste"); a_.legend(fontsize=8); a_.grid(alpha=.3)
a_ = fig.add_subplot(2, 4, 8); dif = ann - modelo; v = 4*np.std(dif[m_ph])
im = a_.imshow(dif, origin="lower", extent=ext, cmap="RdBu_r", vmin=-v, vmax=v); fig.colorbar(im, ax=a_, fraction=0.046)
a_.set(title=f"(h) PeneloPET − modelo LSI (RMS {100*rel:.1f} %)", xlabel="x (mm)", xlim=(-R_BG-2, R_BG+2), ylim=(-R_BG-2, R_BG+2))
plt.subplots_adjust(wspace=0.38, hspace=0.32)
plt.savefig(f"fantoma_{tag}.png", dpi=200, bbox_inches="tight")
print(f"Figura: fantoma_{tag}.png   Métricas: metricas_{tag}.csv   Datos: fantoma_{tag}.npz")
