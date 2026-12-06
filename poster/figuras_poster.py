# figuras_poster.py — Figuras del póster (paleta de la guía) a partir de los .npz y .csv de datos_poster/
# Uso (desde ~/PeneloPET/work):   python3 figuras_poster.py      (busca los .npz/.csv en subcarpetas)
# Genera en ./figuras_poster/: fig1_psf.pdf, fig2_ga68.pdf, fig3_metricas.pdf, fig4_transporte.pdf (vectoriales)
# Al guardar cada figura comprueba solapes (texto/texto, leyenda o etiqueta sobre curvas, paneles que se invaden).
# Tipografía LaTeX (Latin Modern / Computer Modern). Si no está instalada:  sudo apt install -y fonts-lmodern
import sys, os, csv, glob, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec

D = sys.argv[1] if len(sys.argv) > 1 else "."
# FWHM del sistema (sin rango): Inveon, NEMA NU4, centro del FOV: 1,46 mm radial y 1,49 mm tangencial
# (Constantinescu y Mukherjee, Phys. Med. Biol. 54, 2885, 2009)  ->  1.5 mm. Debe coincidir con fantoma.py --det
DET = 1.5
TAGD = f"Ga68_det{DET:g}_2e06"
OUT = os.path.join(D, "figuras_poster"); os.makedirs(OUT, exist_ok=True)
def fp(n):
    """Busca el fichero n en D, D/<nombre_sin_ext>/, D/datos_poster/ y, si no, en cualquier subcarpeta de D."""
    if n.startswith("fig") and n.endswith(".pdf"): return os.path.join(OUT, n)
    for c in (os.path.join(D, n), os.path.join(D, os.path.splitext(n)[0], n), os.path.join(D, "datos_poster", n)):
        if os.path.exists(c): return c
    hall = sorted((r.count(os.sep), os.path.join(r, n)) for r, _, fs in os.walk(D) if n in fs and "sinBM" not in r)
    return hall[0][1] if hall else os.path.join(D, n)
NAVY, RED, AMBER, GREY, INK = "#0F2C59", "#990033", "#C2780E", "#7C8AA0", "#1E293B"
# ---- tipografía LaTeX: Latin Modern Roman (= Computer Modern con acentos) o CMU Serif; si no, cmr10 de matplotlib ----
from matplotlib import font_manager as fm
for pat in ("/usr/share/texmf/fonts/opentype/public/lm/lmroman10-*.otf", "/usr/share/texlive/texmf-dist/fonts/opentype/public/lm/lmroman10-*.otf",
            "/usr/share/fonts/**/lmroman10-*.otf", "/usr/share/fonts/**/cmun*.ttf", "/usr/share/fonts/**/cmun*.otf",
            os.path.expanduser("~/.local/share/fonts/**/lmroman10-*.otf"), os.path.expanduser("~/.fonts/**/lmroman10-*.otf")):
    for f_ in glob.glob(pat, recursive=True):
        try: fm.fontManager.addfont(f_)
        except Exception: pass
# Latin Modern trae varios tamaños ópticos (5-17) con el mismo nombre: dejar solo el de 10 pt (el de LaTeX)
fm.fontManager.ttflist = [f for f in fm.fontManager.ttflist if not (f.name == "Latin Modern Roman" and
                          not os.path.basename(f.fname).lower().startswith("lmroman10-"))]
_disp = {f.name for f in fm.fontManager.ttflist}
SERIF = next((n for n in ("Latin Modern Roman", "CMU Serif") if n in _disp), None)
if SERIF is None:
    print("AVISO: no encuentro Latin Modern. Instálala para que las tildes salgan en la fuente de LaTeX:\n"
          "       sudo apt install -y fonts-lmodern     (y vuelve a ejecutar el script)")
    SERIF = "cmr10"
plt.rcParams.update({"font.family": "serif", "font.serif": [SERIF, "DejaVu Serif"], "mathtext.fontset": "cm",
                     "axes.formatter.use_mathtext": True, "axes.unicode_minus": SERIF != "cmr10",
                     "pdf.fonttype": 42 if SERIF == "CMU Serif" else 3, "image.interpolation": "nearest"})
plt.rcParams.update({"font.size": 15, "axes.titlesize": 16, "axes.labelsize": 15,
                     "legend.fontsize": 12.5, "xtick.labelsize": 13, "ytick.labelsize": 13, "axes.edgecolor": INK,
                     "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "text.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titleweight": "bold",
                     "axes.titlelocation": "left", "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.03})
MARCA = os.environ.get("MARCA", "")            # (solo para borradores) p.ej. MARCA=1,2,4 -> marca de agua
def revisar(fig, nombre):
    """Detecta solapes texto-texto, leyenda-curva y texto-curva (ejecutar con REVISAR=1)."""
    from matplotlib.text import Text
    from matplotlib.lines import Line2D
    r = fig.canvas.get_renderer(); avisos = []
    def bb(t): return t.get_window_extent(r)
    caj = []
    for ax in fig.axes:
        for t in [ax.title, ax._left_title, ax._right_title, ax.xaxis.label, ax.yaxis.label] + list(ax.texts):
            if t.get_visible() and t.get_text().strip(): caj.append((t.get_text()[:25], bb(t), ax, t in ax.texts))
        axb = ax.get_window_extent(r)
        for t in ax.get_xticklabels() + ax.get_yticklabels():       # solo las marcas que se dibujan (dentro de los límites)
            if not (t.get_visible() and t.get_text().strip()): continue
            e = bb(t); cx, cy = (e.x0 + e.x1)/2, (e.y0 + e.y1)/2
            esx = t in ax.get_xticklabels()
            if (esx and not axb.x0 - 2 <= cx <= axb.x1 + 2) or (not esx and not axb.y0 - 2 <= cy <= axb.y1 + 2): continue
            caj.append(("tick " + t.get_text(), e, ax, False))
        lg = ax.get_legend()
        if lg: caj.append(("leyenda", lg.get_window_extent(r), ax, True))
    for t in fig.texts:
        if t.get_text().strip() and "PROVISIONAL" not in t.get_text(): caj.append((t.get_text()[:25], bb(t), None, False))
    for i in range(len(caj)):
        for j in range(i+1, len(caj)):
            a, b = caj[i], caj[j]
            if a[0].startswith("tick") and b[0].startswith("tick") and (a[2] is b[2] or (a[2] is not None and b[2] is not None
                                                                         and a[2].bbox.bounds == b[2].bbox.bounds)): continue
            if a[1].overlaps(b[1]): avisos.append(f"texto/texto: '{a[0]}' <-> '{b[0]}'")
    for nom_, box, ax, interior in caj:              # texto o leyenda dentro de un eje frente a sus curvas
        if not interior or ax is None: continue
        for ln in ax.get_lines():
            if not ln.get_visible() or ln.get_linestyle() in ("None", "") or len(ln.get_xdata()) < 2: continue
            xy = ln.get_transform().transform(np.column_stack([ln.get_xdata(), ln.get_ydata()]).astype(float))
            xy = xy[np.isfinite(xy).all(1)]
            if len(xy) < 2: continue
            tt = np.linspace(0, 1, 8)[:, None, None]
            pts = (xy[:-1][None] * (1 - tt) + xy[1:][None] * tt).reshape(-1, 2)
            axb = ax.get_window_extent(r); pts = pts[(pts[:, 0] >= axb.x0) & (pts[:, 0] <= axb.x1) & (pts[:, 1] >= axb.y0) & (pts[:, 1] <= axb.y1)]
            dentro = (pts[:, 0] > box.x0+1) & (pts[:, 0] < box.x1-1) & (pts[:, 1] > box.y0+1) & (pts[:, 1] < box.y1-1)
            if dentro.any() and not (ln.get_label() or "").startswith("_ref"):
                avisos.append(f"curva/texto: '{nom_}' tapa la curva '{ln.get_label()}'")
    for nom_, box, ax, interior in caj:              # textos de un eje que invaden el área de dibujo de otro eje
        for ax2 in fig.axes:
            if ax is None or ax2 is ax or ax2.bbox.bounds == ax.bbox.bounds: continue
            if box.overlaps(ax2.get_window_extent(r)): avisos.append(f"texto/eje: '{nom_}' invade otro panel")
    for ax1 in fig.axes:                              # ejes que se pisan entre sí
        for ax2 in fig.axes:
            if ax1 is ax2 or id(ax1) > id(ax2) or ax1.get_shared_x_axes().joined(ax1, ax2) or ax1.bbox.bounds == ax2.bbox.bounds: continue
            if ax1.get_window_extent(r).overlaps(ax2.get_window_extent(r)) and ax1.get_label() != "<colorbar>" and ax2.get_label() != "<colorbar>":
                avisos.append("ejes que se pisan")
    for a_ in sorted(set(avisos)): print(f"  [{nombre}] {a_}")
    if not avisos: print(f"  [{nombre}] sin solapamientos")

def guardar(nombre, n):
    if os.environ.get("REVISAR", "1") != "0": plt.gcf().canvas.draw(); revisar(plt.gcf(), nombre)
    if str(n) in MARCA.split(","):
        plt.gcf().text(0.5, 0.5, "PROVISIONAL · datos sintéticos", ha="center", va="center", rotation=12,
                       fontsize=46, color="#CC0000", alpha=0.28, fontweight="bold", zorder=100)
    plt.savefig(fp(nombre)); plt.close(); hechas.append(nombre)
ISO = {"F18": (r"$^{18}$F", NAVY), "Ga68": (r"$^{68}$Ga", RED), "Rb82": (r"$^{82}$Rb", AMBER)}
R_BG, Y_ROD, RODS = 15.0, -5.0, [(1, -11.0), (2, -7.5), (3, -3.0), (4, 2.5), (5, 9.0)]
CHAMB, R_CH = [("agua", -6.0, 4.5), ("aire", 6.0, 4.5)], 2.7

def metr(nombre):
    """Lee metricas_*.csv -> {clave: dict}; claves cortas: Medida, Wiener, RL20, RLopt."""
    out = {}
    if not os.path.exists(fp(nombre)): return out
    for r in csv.DictReader(open(fp(nombre), encoding="utf-8")):
        k = r["imagen"]
        key = ("Medida" if k.startswith("Medida") else "Wiener" if k.startswith("Wiener") else
               "RL20" if k.startswith("RL k=20") and "ópt" not in k else "RLopt" if "ópt" in k else k)
        out[key] = {c: float(v) for c, v in r.items() if c != "imagen"}; out[key]["_lab"] = k
    return out

def cruce(x, y, nivel):
    i0 = int(np.argmax(y))
    for i in range(i0, len(y)-1):
        if y[i] >= nivel > y[i+1]: return x[i] + (y[i]-nivel)*(x[i+1]-x[i])/(y[i]-y[i+1])
    return np.nan

hechas = []
# ------------------------------------------------ Fig. 1: PSF del rango ------------------------------------------------
try:
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.9))
    sg = DET/2.3548; f_d = np.linspace(0, 2.5, 300); periodos = []
    for iso, (lab, c) in ISO.items():
        P = np.load(fp(f"psf_{iso}.npz"))
        ax[0].semilogy(P["r_mm"], np.clip(P["g3d"], 1e-6, None), color=c, lw=2.4, label=lab)
        ax[1].semilogy(P["x_mm"], P["lsf"], color=c, lw=2.4, label=lab)
        ax[2].plot(P["f"], P["mtf"], color=c, lw=2.6, label=lab)
        f10 = cruce(P["f"], P["mtf"], 0.1)
        ax[2].plot([f10], [0.1], "o", color=c, ms=7, label="_ref")
        periodos.append((lab, c, f"{1/f10:.1f} mm" if 1/f10 >= 1 else f"{1/f10:.2f} mm"))
    if os.path.exists(fp("psfT_Ga68.npz")):
        T = np.load(fp("psfT_Ga68.npz"))
        ax[0].semilogy(T["r_mm"], np.clip(T["g3d"], 1e-6, None), "k--", lw=1.4, label=r"$^{68}$Ga transporte completo")
        ax[1].semilogy(T["x_mm"], T["lsf"], "k--", lw=1.4, label=r"$^{68}$Ga transporte completo")
        ax[2].plot(T["f"], T["mtf"], "k--", lw=1.4, label="_ref")
    ax[2].plot(f_d, np.exp(-2*(np.pi*sg*f_d)**2), ":", color=GREY, lw=2.2, label=f"detector (FWHM {DET:g} mm)")
    ax[2].axhline(0.1, color=GREY, lw=0.8, ls="--", label="_ref")
    ax[2].text(0.97, 0.80, "Periodo mínimo resoluble\n(MTF = 10 %):", transform=ax[2].transAxes, ha="right", va="top",
               fontsize=12.5, linespacing=1.15)
    for j_, (lab, c, txt) in enumerate(periodos):
        ax[2].text(0.97, 0.62 - 0.085*j_, f"{lab}  {txt}", transform=ax[2].transAxes, ha="right", va="top",
                   color=c, fontsize=13.5, fontweight="bold")
    ax[0].set(xlabel="r (mm)", ylabel=r"$g_{3D}(r)$ (mm$^{-1}$)", title="(a) Distribución radial de aniquilación",
              xlim=(0, 14), ylim=(1e-3, 12))
    ax[1].set(xlabel="x (mm)", ylabel="LSF (normalizada)", title="(b) Proyección 1D: picos y colas", xlim=(-12, 12), ylim=(1e-4, 1.3))
    ax[2].set(xlabel="frecuencia espacial (ciclos/mm)", ylabel="MTF", title=r"(c) MTF del rango ($\bullet$ = 10 %)", xlim=(0, 2.5), ylim=(0, 1.02))
    for a in ax: a.grid(alpha=.25)
    ax[0].legend(frameon=False, loc="upper right"); ax[2].legend(frameon=False, loc="upper right", fontsize=11.5,
                                                          handles=[l for l in ax[2].get_lines() if l.get_label().startswith("detector")])
    plt.tight_layout(); guardar("fig1_psf.pdf", 1)
except FileNotFoundError as e: print("Fig. 1 omitida:", e)

# --------------------------------------- Fig. 2: maniquí 68Ga (escenario realista) ---------------------------------------
try:
    Z = np.load(fp(f"fantoma_{TAGD}.npz")); M = metr(f"metricas_{TAGD}.csv")
    x, y = Z["x_mm"], Z["y_mm"]; dx = x[1]-x[0]; ext = [x[0]-dx/2, x[-1]+dx/2, y[0]-dx/2, y[-1]+dx/2]
    kb = int(Z["kbest"])
    fig = plt.figure(figsize=(16, 9.2)); gs = GridSpec(2, 4, height_ratios=[1, 0.85], hspace=0.16, wspace=0.08, figure=fig)
    paneles = [("Ideal", Z["ideal"], None), ("Medida (PeneloPET)", Z["g"], "Medida"),
               ("Wiener", Z["wiener"], "Wiener"), ("Richardson-Lucy", Z["rl_best"], "RLopt")]
    for i, (t, im_, k) in enumerate(paneles):
        a = fig.add_subplot(gs[0, i]); im = a.imshow(im_, origin="lower", extent=ext, cmap="inferno", vmin=0, vmax=4.6)
        a.set_xlim(-16, 16); a.set_ylim(-16, 16); a.set_xticks([]); a.set_yticks([])
        for s in a.spines.values(): s.set_visible(False)
        a.set_title(f"({'abcd'[i]}) {t}", fontsize=15)
        if k and k in M:
            a.text(0.03, 0.03, (f"k = {kb}\n" if k == "RLopt" else "") + f"SSIM {M[k]['SSIM']:.2f}\nSOR$_{{\\mathrm{{aire}}}}$ {M[k]['SORaire']:.1f} %".replace("-", "−"), transform=a.transAxes,
                   color="white", fontsize=12.5, va="bottom", fontweight="bold")
        if i == 0:
            a.plot([-14, -9], [-14.5, -14.5], color="white", lw=3); a.text(-11.5, -13.6, "5 mm", color="white", ha="center", fontsize=11)
            a.axhline(Y_ROD, color="#9FD3FF", lw=1, ls="--")
    cb = fig.colorbar(im, ax=fig.axes[:4], fraction=0.012, pad=0.01); cb.set_label("actividad relativa")
    gsB = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, :], width_ratios=[2.75, 1], wspace=0.24)
    a = fig.add_subplot(gsB[0, 0]); fila = np.abs(y - Y_ROD) <= dx
    for lab, im_, st, c, lw in [("Ideal", Z["ideal"], "-", "k", 1.8), ("Medida", Z["g"], "-", GREY, 2.2),
                                ("Wiener", Z["wiener"], "-", NAVY, 2.0), (f"RL (k={kb})", Z["rl_best"], "-", RED, 2.4)]:
        a.plot(x, im_[fila].mean(0), st, color=c, lw=lw, label=lab)
    top = max(np.nanmax(l.get_ydata()) for l in a.get_lines())
    for D_, xc in RODS: a.text(xc, top + 0.25, f"{D_} mm", ha="center", va="bottom", fontsize=12, color=INK)
    a.set(xlabel="x (mm)", ylabel="actividad relativa", title=f"(e) Perfil por las varillas (y = {Y_ROD:g} mm)".replace("-", "−"),
          xlim=(-15.5, 15.5), ylim=(-0.3, top + 2.1)); a.grid(alpha=.25); a.legend(frameon=False, ncol=4, loc="upper center")
    a = fig.add_subplot(gsB[0, 1]); h = Z["hist"]
    a.plot(h[:, 0], h[:, 1], color=RED, lw=2.4, label="RMSE (RL)")
    if "Wiener" in M: a.axhline(M["Wiener"]["RMSE"], color=NAVY, ls="--", lw=1.8, label="RMSE Wiener")
    a.set(xlabel="iteración k", ylabel="RMSE", title="(f) Semiconvergencia RL"); a.grid(alpha=.25)
    yv = list(h[:, 1]) + ([M["Wiener"]["RMSE"]] if "Wiener" in M else []); lo, hi = min(yv), max(yv); rg = hi - lo
    a.set_ylim(lo - 0.08*rg, hi + 0.85*rg)
    a2 = a.twinx(); a2.plot(h[:, 0], h[:, 3], color=GREY, lw=1.8, label="%STD fondo (eje dcho.)"); a2.set_ylabel("%STD fondo", color=GREY)
    g_lo, g_hi = np.nanmin(h[:, 3]), np.nanmax(h[:, 3]); gr = g_hi - g_lo; a2.set_ylim(g_lo - 0.08*gr, g_hi + 0.85*gr)
    a2.spines["right"].set_visible(True); a2.tick_params(axis="y", colors=GREY)
    a.legend(handles=a.get_lines() + a2.get_lines(), frameon=False, fontsize=11, loc="upper right")
    guardar("fig2_ga68.pdf", 2)
except FileNotFoundError as e: print("Fig. 2 omitida:", e)

# --------------------------------------------- Fig. 3: métricas (solo csv) ---------------------------------------------
try:
    Mr = metr(f"metricas_{TAGD}.csv"); Mi = {iso: metr(f"metricas_{iso}.csv") for iso in ISO}
    if not Mr or not all(Mi.values()): raise FileNotFoundError("faltan metricas_*.csv")
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.9), gridspec_kw={"width_ratios": [1, 1.15, 1.15]})
    Ds = [1, 2, 3, 4, 5]
    for k, lab, c, mk, ls in [("Medida", "Medida", GREY, "o", "-"), ("Wiener", "Wiener", NAVY, "s", "-"),
                              ("RL20", "RL k=20", RED, "^", "--"), ("RLopt", f"RL {Mr['RLopt']['_lab'].split()[1]}", RED, "^", "-")]:
        ax[0].plot(Ds, [Mr[k][f"RC{d}"] for d in Ds], ls, marker=mk, color=c, lw=2.2, ms=8, label=lab)
    ax[0].axhline(1, color="k", lw=1); ax[0].set(xlabel="diámetro de la varilla (mm)", ylabel="RC", xticks=Ds,
                                                 title=r"(a) Recuperación de contraste ($^{68}$Ga)", ylim=(0.2, 1.35))
    ax[0].legend(frameon=False, fontsize=11.5, loc="lower right")
    mets = [("Medida", "Medida", GREY), ("Wiener", "Wiener", NAVY), ("RL20", "RL k=20", "#D98AA4"), ("RLopt", "RL mín. RMSE", RED)]
    xi = np.arange(3); w = 0.2
    casi0 = [all(abs(Mi[iso][k]["SORaire"]) < 1 for k, _, _ in mets) for iso in ISO]   # grupo con todo ~0 -> una sola etiqueta
    for i_, z_ in enumerate(casi0):
        if z_: ax[1].text(xi[i_], 1.5, r"$\approx$0 % (los cuatro)", ha="center", va="bottom", fontsize=11, color=INK)
    for j, (k, lab, c) in enumerate(mets):
        vals = [Mi[iso][k]["SORaire"] for iso in ISO]
        ax[1].bar(xi + (j-1.5)*w, vals, w, color=c, label=lab)
        for i_, (xx, v) in enumerate(zip(xi + (j-1.5)*w, vals)):
            if casi0[i_]: continue
            ax[1].text(xx, v + (1.2 if v >= 0 else -1.2), (f"{v:.0f}" if abs(v) >= 1 else f"{v:.1f}").replace("-", "−"), ha="center",
                       va="bottom" if v >= 0 else "top", fontsize=10.5, color=INK)
        ax[2].bar(xi + (j-1.5)*w, [Mi[iso][k]["SSIM"] for iso in ISO], w, color=c, label=lab)
    for a, t, yl in [(ax[1], "(b) Spill-over en cámara fría", "SOR (%)"), (ax[2], "(c) Similitud estructural", "SSIM")]:
        a.set_xticks(xi); a.set_xticklabels([v[0] for v in ISO.values()], fontsize=15); a.set(title=t, ylabel=yl)
        a.axhline(0, color="k", lw=1); a.grid(alpha=.25, axis="y")
    vmax_ = max(Mi[iso][k]["SORaire"] for iso in ISO for k, _, _ in mets); vmin_ = min(Mi[iso][k]["SORaire"] for iso in ISO for k, _, _ in mets)
    ax[1].set_ylim(min(vmin_, 0) - 0.12*vmax_, vmax_*1.12)
    ax[2].set_ylim(0, 1); ax[1].legend(frameon=False, fontsize=11.5, loc="upper left")
    for a in ax: a.grid(alpha=.25)
    plt.tight_layout(); guardar("fig3_metricas.pdf", 3)
except FileNotFoundError as e: print("Fig. 3 omitida:", e)

# ----------------------------------- Fig. 4: modo rápido frente a transporte completo -----------------------------------
try:
    A = np.load(fp("fantoma_Ga68.npz")); B = np.load(fp("fantoma_fanT_Ga68.npz"))
    MA, MB = metr("metricas_Ga68.csv"), metr("metricas_fanT_Ga68.csv")
    x, y = A["x_mm"], A["y_mm"]; dx = x[1]-x[0]; ext = [x[0]-dx/2, x[-1]+dx/2, y[0]-dx/2, y[-1]+dx/2]
    def suav(im_, s_mm):                           # suavizado gaussiano (solo para visualizar el ruido MC)
        s = s_mm/dx; n = int(4*s)*2+1; t = np.arange(n)-n//2; k = np.exp(-t**2/(2*s**2)); k /= k.sum()
        im_ = np.apply_along_axis(lambda v: np.convolve(v, k, "same"), 0, im_)
        return np.apply_along_axis(lambda v: np.convolve(v, k, "same"), 1, im_)
    fig = plt.figure(figsize=(16, 4.6)); gs = GridSpec(1, 3, width_ratios=[1, 1, 1.15], wspace=0.22, figure=fig)
    for i, (t, im_, Mx) in enumerate([("(a) Kernel de agua (rápido)", A["ann"], MA),
                                      ("(b) Transporte completo", suav(B["ann"], 0.5), MB)]):
        a = fig.add_subplot(gs[0, i]); a.imshow(im_, origin="lower", extent=ext, cmap="inferno", vmin=0, vmax=1.6)
        a.set_xlim(-11, 11); a.set_ylim(-3, 12.5); a.set_xticks([]); a.set_yticks([]); a.set_title(t, fontsize=15)
        for s in a.spines.values(): s.set_visible(False)
        for nom_, xc, yc in CHAMB:
            a.add_patch(plt.Circle((xc, yc), R_CH, fill=False, ec="#9FD3FF", lw=1.2, ls="--"))
            if "Medida" in Mx:
                a.text(xc, yc+R_CH+0.7, f"{nom_}\nSOR {Mx['Medida']['SOR'+nom_]:.1f} %".replace("-", "−"), color="white", ha="center",
                       va="bottom", fontsize=12.5, linespacing=1.1, fontweight="bold")
    a = fig.add_subplot(gs[0, 2]); fila = np.abs(y - 4.5) <= 1.0
    a.plot(x, A["ideal"][fila].mean(0), "k-", lw=1.8, label="Ideal")
    a.plot(x, A["ann"][fila].mean(0), color=NAVY, lw=2.4, label="Kernel de agua (LSI)")
    pb = B["ann"][fila].mean(0); n2 = len(pb)//2*2
    a.plot(x[:n2].reshape(-1, 2).mean(1), pb[:n2].reshape(-1, 2).mean(1), color=RED, lw=2.0, label="Transporte completo")
    a.axvspan(-6-R_CH, -6+R_CH, color=NAVY, alpha=.07); a.axvspan(6-R_CH, 6+R_CH, color=RED, alpha=.07)
    top = max(np.nanmax(l.get_ydata()) for l in a.get_lines())
    a.text(-6, top + 0.06, "agua", ha="center", va="bottom", fontsize=13); a.text(6, top + 0.06, "aire", ha="center", va="bottom", fontsize=13)
    a.set(xlabel="x (mm)", ylabel="actividad relativa", title="(c) Perfil por las cámaras (y = 4.5 mm)",
          xlim=(-15.5, 15.5), ylim=(-0.05, top + 0.75)); a.grid(alpha=.25)
    a.legend(frameon=False, fontsize=11.5, loc="upper center", ncol=3, handlelength=1.4, handletextpad=0.4, columnspacing=0.8,
             labels=["Ideal", "Kernel agua (LSI)", "Transp. completo"], handles=a.get_lines()[:3])
    guardar("fig4_transporte.pdf", 4)
except FileNotFoundError as e: print("Fig. 4 omitida:", e)

print("Figuras generadas en", os.path.abspath(OUT) + ":", ", ".join(hechas) if hechas else "ninguna")
