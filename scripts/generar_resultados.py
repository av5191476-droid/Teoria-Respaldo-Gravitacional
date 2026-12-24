"""Genera las figuras y tablas de resultados/. Uso: python scripts/generar_resultados.py"""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ / "src"))
from hrg import espectro, hayward, informacion, rebote  # noqa: E402

SALIDA = RAIZ / "resultados"
SALIDA.mkdir(exist_ok=True)


def guardar(fig, nombre):
    fig.tight_layout()
    fig.savefig(SALIDA / nombre, dpi=160)
    plt.close(fig)


r = np.linspace(0.02, 40, 1500)
fig, ax = plt.subplots(figsize=(7, 4))
ax.plot(r, r * espectro.potencial(r, espectro.HRG_EJEMPLO), label="HRG (−3, 1, 2, 1)")
ax.plot(r, r * 5 * espectro.potencial(r, espectro.TFG_MODERADO), label="TFG (5, 5, 0, 5)")
ax.axhline(-1, color="gray", ls="--", label="Newton")
ax.set(xlabel="r", ylabel="γ r φ(r) / GM", title="Con los signos del TFG el potencial no deja de oscilar")
ax.legend()
guardar(fig, "potencial.png")

fig, ax = plt.subplots(figsize=(7, 4))
x = np.linspace(0, 9, 500)
for M, nombre in ((1.0, "sin horizonte"), (hayward.masa_critica(1), "extremo"), (3.0, "dos horizontes")):
    ax.plot(x, hayward.f(x, M, 1), label=f"M = {M:.2f} ℓ, {nombre}")
ax.axhline(0, color="gray", lw=0.8)
ax.set(xlabel="r / ℓ", ylabel="f(r)", title="Los horizontes son los ceros de f")
ax.legend()
guardar(fig, "horizontes.png")

d_total = 2**9
hijo = [2**k for k in range(10)]
phi = [np.mean([informacion.simular_reparto(8, d_total // d, d, s).phi_hijo for s in range(5)]) for d in hijo]
fig, ax = plt.subplots(figsize=(7, 4))
ax.plot(range(10), phi, "o-", label="hijo")
ax.plot(range(10), 1 - np.array(phi), "s-", label="padre")
ax.plot(range(10), np.minimum(1, np.arange(10) / 3), "--", color="gray", label="cota del cuello (hijo)")
ax.set(xlabel="cúbits que pasan al hijo (de 9)", ylabel="fracción recuperable φ",
       title="Lo que gana el hijo lo pierde el padre")
ax.legend()
guardar(fig, "reparto.png")

with open(SALIDA / "tabla_capacidad.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["objeto", "masas_solares", "S_kB", "phi_max_r_lP", "phi_max_dens_Planck", "bits_semilla", "t_Page_anios"])
    for nombre, m in (("Estelar", 10), ("Sagitario A*", 4.3e6), ("M87*", 6.5e9)):
        c = informacion.ficha_cuello(m)
        w.writerow([nombre, m] + [f"{v:.3e}" for v in (c.entropia_total, c.phi_nucleo_planck, c.phi_densidad_planck,
                                                      c.bits_semilla, rebote.tiempo_page(m))])
print("Resultados guardados en", SALIDA)
