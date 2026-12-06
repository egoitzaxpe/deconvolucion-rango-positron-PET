# Deconvolución del rango del positrón en PET con kernels Monte Carlo (PeneloPET): Wiener frente a Richardson-Lucy

**Egoitz Axpe** · Procesado de Señales · Máster Universitario en Física Biomédica · Universidad Complutense de Madrid (2026)

📄 **Póster:** [`poster/3_Egoitz_Axpe.pdf`](poster/3_Egoitz_Axpe.pdf)

Este repositorio contiene el código, los ficheros de entrada de las simulaciones, los resultados numéricos y las figuras del póster.

---

## Resumen

Antes de aniquilarse, el positrón recorre en agua un rango medio de 0.5 mm (¹⁸F), 2.6 mm (⁶⁸Ga) y 5.4 mm (⁸²Rb). Eso emborrona la imagen PET.

1. **Kernel del rango.** Con el simulador Monte Carlo **PeneloPET** se calcula la «mancha» que deja una fuente puntual en agua (Fig. 1).
2. **Validación.** En medio homogéneo, la imagen de PeneloPET coincide, salvo ruido, con la verdad convolucionada con ese kernel. Es decir, se cumple el modelo lineal e invariante (LSI).
3. **Deconvolución.** En un maniquí tipo NEMA NU4 de ⁶⁸Ga, con detector gaussiano de 1.5 mm y 2·10⁶ cuentas, se corrige la imagen con **Wiener** y con **Richardson-Lucy** (RL ≡ MLEM en espacio imagen).
4. **Límite del modelo.** Con transporte completo, los positrones cruzan el aire, así que el kernel de agua deja de ser válido cerca de las interfaces (Fig. 4).

| ⁶⁸Ga (detector 1.5 mm, 2·10⁶ cuentas) | SSIM | RMSE | RC 3 mm | SOR aire (%) | %STD |
|---|---|---|---|---|---|
| Medida | 0.47 | 0.530 | 0.54 | 37.6 | 10.4 |
| Wiener (K = 3.16·10⁻³) | 0.65 | 0.315 | 1.01 | −8.8 | 11.4 |
| RL, k = 20 | **0.75** | 0.371 | 0.79 | 10.8 | **3.6** |
| RL, k = 212 (mínimo RMSE) | 0.72 | **0.309** | 1.22 | **1.0** | 10.8 |

Valores ideales: SSIM = 1, RMSE = 0, RC = 1, SOR = 0. K y k se eligen por el mínimo RMSE frente a la verdad, que solo se conoce en simulación.

---

## Estructura

```
├── poster/                 Póster (PDF y fuente LaTeX/tikzposter) con sus figuras
├── figuras/                Figuras del póster en PDF vectorial (Fig. 1–4)
├── simulacion/
│   ├── entradas/           Ficheros de entrada de PeneloPET (*.inp) de cada simulación
│   ├── preparar_fantoma.sh Crea los maniquíes fan_<iso> a partir de psf_<iso>
│   ├── lanzar_paralelo.sh  Lanza N copias con semillas distintas (transporte completo)
│   └── sumar_semillas.py   Suma las imágenes de las semillas
├── analisis/
│   ├── ver_psf.py          Kernel del rango (PSF 2D, LSF, ⟨r⟩, MTF) → psf_<iso>.npz
│   ├── ver_psfT.py         Ídem con transporte completo → psfT_<iso>.npz
│   ├── fantoma.py          Maniquí: modelo LSI, ruido, Wiener, RL y métricas
│   └── figuras_poster.py   Genera las 4 figuras del póster a partir de .npz y .csv
└── resultados/
    ├── csv/                Métricas (RC, SOR, %STD, CNR, RMSE, PSNR, SSIM) de cada caso
    ├── npz/                Datos intermedios (kernels e imágenes) para rehacer las figuras
    └── logs/               Salidas de los análisis
```

### Simulaciones

| Carpeta | Qué simula |
|---|---|
| `psf_F18`, `psf_Ga68`, `psf_Rb82` | Fuente puntual en agua, modo rápido: kernel del rango (Fig. 1) |
| `psfT_Ga68` | Ídem con transporte completo del positrón (validación, Fig. 1) |
| `fan_F18`, `fan_Ga68`, `fan_Rb82` | Maniquí de 30 mm: fondo, varillas de 1–5 mm y cámaras frías de agua y aire, modo rápido |
| `fanT_Ga68` | Maniquí de ⁶⁸Ga con transporte completo (Fig. 4) |

---

## Cómo reproducir los resultados

Requisitos: Python ≥ 3.9 con `numpy` y `matplotlib` (`pip install -r requirements.txt`). Para la tipografía de las figuras: `sudo apt install fonts-lmodern`.

### Opción A: rehacer solo las figuras (sin simular)

```bash
python3 analisis/figuras_poster.py resultados
# → resultados/figuras_poster/fig1_psf.pdf … fig4_transporte.pdf
```

### Opción B: cadena completa (requiere PeneloPET)

PeneloPET **no se incluye** en este repositorio. Lo distribuye bajo petición el Grupo de Física Nuclear de la UCM (España *et al.*, Phys. Med. Biol. 54, 1723, 2009). Desde el directorio `work/` de PeneloPET v3.0:

```bash
cp -r <repo>/simulacion/entradas/* .            # carpetas psf_*, fan_*, …
cp <repo>/simulacion/*.sh <repo>/simulacion/*.py <repo>/analisis/*.py .
./penelopet.x psf_Ga68                          # ídem psf_F18, psf_Rb82 (Simulación A)
python3 ver_psf.py psf_F18 psf_Ga68 psf_Rb82    # kernels → psf_<iso>/psf_<iso>.npz
./penelopet.x psfT_Ga68 && python3 ver_psfT.py psfT_Ga68   # kernel con transporte completo
bash preparar_fantoma.sh 1.0                    # crea fan_<iso> (≈1.4·10⁷ desintegraciones)
./penelopet.x fan_Ga68                          # ídem fan_F18, fan_Rb82
python3 fantoma.py fan_Ga68                     # solo rango (ídem fan_F18, fan_Rb82)
python3 fantoma.py fan_Ga68 --det 1.5 --cuentas 2e6 --iter 400   # escenario realista
bash lanzar_paralelo.sh fanT_Ga68 4 0.1 && python3 sumar_semillas.py fanT_Ga68   # transporte completo
python3 fantoma.py fanT_Ga68
python3 figuras_poster.py                       # → figuras_poster/*.pdf
```

---

## Limitaciones

Maniquí 2D simulado, sin reconstrucción tomográfica (imagen de aniquilaciones más un detector gaussiano estacionario) y con parámetros elegidos conociendo la verdad. Las conclusiones valen para este maniquí simulado.

## Referencias

1. S. España *et al.*, «PeneloPET, a Monte Carlo PET simulation tool based on PENELOPE», *Phys. Med. Biol.* 54, 1723 (2009).
2. W. H. Richardson, *JOSA* 62, 55 (1972); L. B. Lucy, *Astron. J.* 79, 745 (1974).
3. J. L. Herraiz, A. Bembibre, A. López-Montes, «Deep-learning based positron range correction of PET images», *Appl. Sci.* 11, 266 (2021).
4. M. Conti, L. Eriksson, «Physics of pure and non-pure positron emitters for PET», *EJNMMI Phys.* 3, 8 (2016).
5. NEMA NU 4-2008; A. Constantinescu, R. Mukherjee, *Phys. Med. Biol.* 54, 2885 (2009).

## Licencia

Código bajo licencia MIT (ver `LICENSE`). Figuras, póster y datos: CC BY 4.0.
