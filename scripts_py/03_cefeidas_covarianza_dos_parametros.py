# %% [markdown]
# # 3. Errores correlacionados y dos parámetros: matriz de covarianza y contornos
#
# **Problema.** El punto cero $b$ de la relación de Leavitt no es exacto: tiene un error $\sigma_b=0.1$ mag.
# Ese error desplaza **a la vez** las 40 cefeidas. Además, queremos comprobar la pendiente $a$ con nuestros
# propios datos. ¿Cuánto valen $\mu$ y $a$, y con qué error?
#
# **¿Qué tenemos?** Los mismos datos que en el ejemplo 2, los errores individuales $\sigma_i$ y el error común $\sigma_b$.
#
# **¿Qué queremos?** El mejor $(\mu, a)$, sus regiones de confianza en el plano y el error de cada uno.
#
# **Ecuaciones.**
# $$C_{ij}=\sigma_i^2\,\delta_{ij}+\sigma_b^2,\qquad
# \chi^2(\mu,a)=\mathbf r^T C^{-1}\mathbf r,\qquad r_i=m_i-\big[a(\log_{10}P_i-1)+b+\mu\big]$$
#
# | Símbolo | Qué es |
# |---|---|
# | $C$ | matriz de covarianza de las medidas ($N\times N$) |
# | $\sigma_i^2\,\delta_{ij}$ | errores independientes: solo en la diagonal |
# | $\sigma_b^2$ | error común: aparece en **todos** los elementos, también fuera de la diagonal |
# | $\mathbf r$ | vector de residuos |
# | $C^{-1}$ | inversa de la covarianza: pesa cada combinación de residuos |
# | $\Delta\chi^2$ | 2.30, 6.18, 11.83 para las regiones de 1, 2 y 3σ con **dos** parámetros |
#
# **Lógica del programa.**
# 1. Construir $C$ y su inversa (una sola vez).
# 2. Función $\chi^2(\mu,a)$ con productos de matrices (`@`).
# 3. Rejilla 2D: doble bucle → matriz de $\chi^2$.
# 4. Contornos con `plt.contour` a los niveles de $\Delta\chi^2$.
# 5. Error de cada parámetro: minimizar en el otro (perfil) y usar $\Delta\chi^2=1$.
# 6. Comparar con la covarianza diagonal (sin el error común).

# %%
# [dado] Bibliotecas, carpetas y datos
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import minimize

plt.rcParams.update({"font.size": 15, "figure.figsize": (7.5, 4.6), "axes.grid": True, "grid.alpha": 0.3})
FIG = Path("../figuras"); FIG.mkdir(exist_ok=True)
DATOS = next(p for p in (Path("datos"), Path("../datos")) if (p / "cefeidas_galaxia.txt").exists())
logP, m, sigma = np.loadtxt(DATOS / "cefeidas_galaxia.txt", unpack=True)
N = len(m)
b, sigma_b = -4.05, 0.10

# %%
# Paso 1: construir la matriz de covarianza
C_diag = np.diag(sigma**2)                         # solo errores independientes
C = C_diag + sigma_b**2 * np.ones((N, N))          # + error común en todos los elementos
print(C.shape, "   C[0,0] =", round(C[0, 0], 4), "   C[0,1] =", round(C[0, 1], 4))

fig, ax = plt.subplots(figsize=(5.2, 4.4))
im = ax.imshow(C / np.sqrt(np.outer(np.diag(C), np.diag(C))), cmap="RdBu_r", vmin=-1, vmax=1)
fig.colorbar(im, label="correlación"); ax.set_xlabel("cefeida j"); ax.set_ylabel("cefeida i"); ax.grid(False)
fig.tight_layout(); fig.savefig(FIG / "ej3_correlacion.png", dpi=150)

# %%
# Paso 2: invertir UNA vez y comprobar
Cinv = np.linalg.inv(C)
Cinv_diag = np.linalg.inv(C_diag)
print("¿C · C^-1 = I?", np.allclose(C @ Cinv, np.eye(N)))

# %%
# Paso 3: chi^2 con matrices. Cuidado: en numpy, * multiplica elemento a elemento; @ es el producto matricial
def residuos(mu, a):
    return m - (a * (logP - 1) + b + mu)

def chi2(mu, a, Ci):
    r = residuos(mu, a)
    return r @ Ci @ r

print(f"chi2(29.4, -2.43): completa {chi2(29.4, -2.43, Cinv):.2f}   diagonal {chi2(29.4, -2.43, Cinv_diag):.2f}")

# %%
# Paso 4: rejilla 2D. Fila i = valor de mu, columna j = valor de a
mus = np.linspace(28.9, 29.9, 201)
as_ = np.linspace(-2.9, -2.0, 181)
G = np.zeros((len(mus), len(as_)))
G_diag = np.zeros_like(G)
for i, mu in enumerate(mus):
    for j, a in enumerate(as_):
        G[i, j] = chi2(mu, a, Cinv)
        G_diag[i, j] = chi2(mu, a, Cinv_diag)
i, j = np.unravel_index(np.argmin(G), G.shape)
print(f"mínimo de la rejilla: mu = {mus[i]:.3f}, a = {as_[j]:.3f}, chi2 = {G[i, j]:.2f}")

# %%
# Paso 5: afinar el mínimo con un minimizador (parte del punto de la rejilla)
res = minimize(lambda p: chi2(p[0], p[1], Cinv), x0=[mus[i], as_[j]])
res_d = minimize(lambda p: chi2(p[0], p[1], Cinv_diag), x0=[mus[i], as_[j]])
print(f"C completa: mu = {res.x[0]:.4f}, a = {res.x[1]:.4f}, chi2_min = {res.fun:.2f}")
print(f"C diagonal: mu = {res_d.x[0]:.4f}, a = {res_d.x[1]:.4f}, chi2_min = {res_d.fun:.2f}")

# %%
# Paso 6: contornos de 1, 2 y 3 sigma (dos parámetros: 2.30, 6.18, 11.83)
niveles = [2.30, 6.18, 11.83]
fig, ax = plt.subplots()
ax.contourf(as_, mus, G - G.min(), levels=[0] + niveles, colors=["#08519C", "#6BAED6", "#C6DBEF"])
ax.contour(as_, mus, G_diag - G_diag.min(), levels=niveles, colors="C3", linestyles="--")
ax.plot(res.x[1], res.x[0], "w+", ms=12, mew=2)
ax.plot([], [], "C3--", label="solo diagonal")
ax.set_xlabel("pendiente a"); ax.set_ylabel(r"$\mu$"); ax.legend(fontsize=12, loc="upper right")
fig.tight_layout(); fig.savefig(FIG / "ej3_contornos.png", dpi=150)

# %%
# Paso 7: error de cada parámetro. Perfil: para cada mu, el mejor a (mínimo por filas); Delta chi^2 = 1
def error_perfil(valores, perfil):
    dentro = valores[perfil - perfil.min() <= 1]
    return dentro.min(), dentro.max()

for nombre, Gm in (("completa", G), ("diagonal", G_diag)):
    lo, hi = error_perfil(mus, Gm.min(axis=1))
    lo_a, hi_a = error_perfil(as_, Gm.min(axis=0))
    print(f"C {nombre}: mu en [{lo:.3f}, {hi:.3f}] (±{(hi - lo) / 2:.3f});  a en [{lo_a:.3f}, {hi_a:.3f}] (±{(hi_a - lo_a) / 2:.3f})")

# %% [markdown]
# **Qué hemos aprendido.**
# - El mejor ajuste es el mismo con las dos matrices: un error común desplaza todas las cefeidas igual que
#   $\mu$, así que no cambia dónde está el mínimo, pero sí cuánto podemos fiarnos de él.
# - Un error común a todas las medidas no se reduce al promediar: aparece fuera de la diagonal de $C$.
# - Con solo la diagonal, el error de $\mu$ sale varias veces menor de lo real.
# - Con dos parámetros: rejilla 2D, contornos con los umbrales de dos parámetros, y el error de cada
#   parámetro con el perfil y $\Delta\chi^2=1$.
#
# **Para cerrar.** Los datos se simularon con $\mu=29.40$ y un punto cero desplazado 0.08 mag respecto
# al valor dado. ¿Qué ajuste es compatible con el valor verdadero?

# %%
# Paso 8: comparación con el valor usado en la simulación
mu_verdadero = 29.40
for nombre, Gm, x in (("completa", G, res.x), ("diagonal", G_diag, res_d.x)):
    lo, hi = error_perfil(mus, Gm.min(axis=1))
    print(f"C {nombre}: (mu - mu_verdadero) / error = {(x[0] - mu_verdadero) / ((hi - lo) / 2):+.1f}")
