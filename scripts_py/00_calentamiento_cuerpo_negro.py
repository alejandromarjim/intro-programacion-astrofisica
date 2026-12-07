# %% [markdown]
# # 0. Calentamiento: el espectro de una estrella
#
# **Problema.** ¿A qué longitud de onda emite más luz una estrella de temperatura $T$? ¿Por qué el Sol
# es amarillo y Rigel azul?
#
# **¿Qué tenemos?** La ley de Planck, que da la radiancia espectral de un cuerpo negro, y las constantes
# físicas ($h$, $c$, $k_B$), que vienen en `scipy.constants`.
#
# **¿Qué queremos?** Dibujar el espectro para varias temperaturas, encontrar numéricamente su máximo y
# comprobarlo con la ley de Wien.
#
# **Ecuaciones.**
# $$B_\lambda(\lambda,T)=\frac{2hc^2}{\lambda^5}\,\frac{1}{e^{hc/(\lambda k_BT)}-1},\qquad \lambda_{\max}\,T=b_{\rm Wien}=2.898\times10^{-3}\ \mathrm{m\,K}$$
#
# | Símbolo | Qué es |
# |---|---|
# | $B_\lambda$ | potencia emitida por unidad de área, de ángulo sólido y de longitud de onda (W m$^{-3}$ sr$^{-1}$) |
# | $\lambda$ | longitud de onda (m) |
# | $T$ | temperatura de la superficie (K) |
# | $h$, $c$, $k_B$ | constantes de Planck, velocidad de la luz y constante de Boltzmann |
#
# **Lógica del programa.**
# 1. Cargar las constantes.
# 2. Escribir $B_\lambda$ como una **función** que acepte un **array** de longitudes de onda.
# 3. Crear un vector de $\lambda$ y evaluar la función para varias $T$.
# 4. Buscar el máximo con `np.argmax` y compararlo con Wien.

# %%
# [dado] Bibliotecas: numpy (arrays), matplotlib (gráficas), scipy.constants (constantes en SI)
import time
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import constants as cte

plt.rcParams.update({"font.size": 15, "figure.figsize": (7.5, 4.6), "axes.grid": True, "grid.alpha": 0.3})
FIG = Path("../figuras"); FIG.mkdir(exist_ok=True)   # aquí se guardan las figuras

# %%
# Paso 1: constantes físicas en unidades SI
h = cte.h       # J s
c = cte.c       # m/s
kB = cte.k      # J/K
print(f"h = {h:.4e} J s,  c = {c:.4e} m/s,  kB = {kB:.4e} J/K")

# %%
# Paso 2: la ley de Planck como función. lam en METROS (puede ser un array), T en kelvin
def planck(lam, T):
    """Radiancia espectral B_lambda en W m^-3 sr^-1."""
    return 2 * h * c**2 / lam**5 / np.expm1(h * c / (lam * kB * T))   # expm1(x) = e^x - 1, más preciso

print(planck(500e-9, 5772))   # un número: el Sol a 500 nm

# %%
# Paso 3: lista frente a array. Con un array, la misma función se evalúa en 3000 puntos de una vez
lam_nm = np.linspace(100, 3000, 3000)    # nm
lam = lam_nm * 1e-9                      # ¡a metros!

t0 = time.perf_counter()
B_bucle = [planck(l, 5772) for l in lam]   # bucle de Python, punto a punto
t1 = time.perf_counter()
B_vector = planck(lam, 5772)               # vectorizado: una sola llamada
t2 = time.perf_counter()
print(f"bucle: {1e3 * (t1 - t0):.2f} ms   vectorizado: {1e3 * (t2 - t1):.3f} ms   ¿iguales? {np.allclose(B_bucle, B_vector)}")

# %%
# Paso 4: dibujar el espectro de tres estrellas
estrellas = {"enana roja, 3500 K": 3500, "Sol, 5772 K": 5772, "estrella A, 10 000 K": 10000}
fig, ax = plt.subplots()
for nombre, T in estrellas.items():
    ax.plot(lam_nm, planck(lam, T), label=nombre)
ax.axvspan(380, 750, color="gold", alpha=0.15, label="visible")
ax.set_yscale("log"); ax.set_ylim(1e8, 1e16)
ax.set_xlabel("longitud de onda (nm)"); ax.set_ylabel(r"$B_\lambda$ (W m$^{-3}$ sr$^{-1}$)")
ax.legend(fontsize=12)
fig.tight_layout(); fig.savefig(FIG / "ej0_planck.png", dpi=150)

# %%
# Paso 5: máximo numérico (argmax) y comprobación con la ley de Wien
for nombre, T in estrellas.items():
    i = np.argmax(planck(lam, T))           # índice del máximo
    lam_max_num = lam_nm[i]
    lam_max_wien = cte.Wien / T * 1e9       # nm
    print(f"{nombre:22s}: numérico {lam_max_num:6.1f} nm   Wien {lam_max_wien:6.1f} nm")

# %% [markdown]
# **Comprobación.** El máximo numérico coincide con Wien hasta la resolución de la rejilla (≈ 1 nm).
#
# **Error típico.** Si se pasan las longitudes de onda en nm en vez de en m, `planck` devuelve basura
# (exponentes enormes, desbordamientos o ceros). Regla: **todo en SI dentro de las funciones** y las
# conversiones a nm, Mpc o Gaños solo al dibujar o imprimir.

# %%
# Paso 6 (para ver el error): ¿qué pasa si olvidamos convertir nm a m?
print(planck(500, 5772))    # 500 "metros": ¡no tiene sentido físico!
