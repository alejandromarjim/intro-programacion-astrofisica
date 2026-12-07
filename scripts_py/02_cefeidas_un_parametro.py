# %% [markdown]
# # 2. ¿A qué distancia está esta galaxia? Leer datos y ajustar un parámetro con $\chi^2$
#
# **Problema.** Hemos medido 40 cefeidas en una galaxia: su periodo de pulsación $P$ y su magnitud
# aparente media $m$. ¿A qué distancia está la galaxia?
#
# **¿Qué tenemos?** El fichero `cefeidas_galaxia.txt` (datos **simulados**) con $\log_{10}P$, $m$ y su error
# $\sigma_m$. Y la relación periodo–luminosidad de Leavitt, ya calibrada: $a=-2.43$, $b=-4.05$.
#
# **¿Qué queremos?** El módulo de distancia $\mu$ de la galaxia con su error, y la distancia en Mpc.
#
# **Ecuaciones.**
# $$M=a\,(\log_{10}P-1)+b,\qquad m^{\rm th}_i(\mu)=M_i+\mu,\qquad
# \chi^2(\mu)=\sum_{i=1}^{N}\left(\frac{m_i-m^{\rm th}_i(\mu)}{\sigma_i}\right)^2$$
#
# | Símbolo | Qué es |
# |---|---|
# | $P$ | periodo de la cefeida (días) |
# | $M$ | magnitud absoluta que predice la relación de Leavitt |
# | $a$, $b$ | pendiente y punto cero de la relación (dados) |
# | $\mu$ | módulo de distancia de la galaxia: **el parámetro que buscamos** |
# | $m_i$, $\sigma_i$ | magnitud medida de la cefeida $i$ y su error |
# | $\chi^2$ | suma de residuos al cuadrado, cada uno en unidades de su error |
#
# **Lógica del programa.**
# 1. Leer el fichero y **dibujar** los datos antes de hacer nada.
# 2. Función modelo $m^{\rm th}(\log P,\mu)$ y función $\chi^2(\mu)$.
# 3. Barrer $\mu$ en una rejilla y quedarse con el mínimo (`np.argmin`).
# 4. Error: los $\mu$ con $\Delta\chi^2=\chi^2-\chi^2_{\min}\le1$.
# 5. Comprobar con la solución analítica (media ponderada) y mirar los residuos.

# %%
# [dado] Bibliotecas y carpetas
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq

plt.rcParams.update({"font.size": 15, "figure.figsize": (7.5, 4.6), "axes.grid": True, "grid.alpha": 0.3})
FIG = Path("../figuras"); FIG.mkdir(exist_ok=True)
DATOS = next(p for p in (Path("datos"), Path("../datos")) if (p / "cefeidas_galaxia.txt").exists())

# %%
# Paso 1: leer el fichero. Las líneas que empiezan por # se ignoran solas
logP, m, sigma = np.loadtxt(DATOS / "cefeidas_galaxia.txt", unpack=True)
print(f"{len(logP)} cefeidas;  log10 P de {logP.min():.2f} a {logP.max():.2f};  sigma de {sigma.min():.2f} a {sigma.max():.2f} mag")

# %%
# Paso 2: dibujar SIEMPRE los datos primero. En magnitudes, más brillante = más arriba
fig, ax = plt.subplots()
ax.errorbar(logP, m, yerr=sigma, fmt="o", capsize=2)
ax.invert_yaxis()
ax.set_xlabel(r"$\log_{10}(P/\mathrm{días})$"); ax.set_ylabel("magnitud aparente m")
fig.tight_layout(); fig.savefig(FIG / "ej2_datos.png", dpi=150)

# %%
# Paso 3: el modelo y la función chi^2
a, b = -2.43, -4.05                       # relación de Leavitt calibrada (dada)

def m_modelo(logP, mu):
    M = a * (logP - 1) + b
    return M + mu

def chi2(mu):
    residuos = (m - m_modelo(logP, mu)) / sigma
    return np.sum(residuos**2)

print(f"chi2(mu = 29) = {chi2(29):.1f}    chi2(mu = 29.5) = {chi2(29.5):.1f}")

# %%
# Paso 4: barrido en una rejilla de mu y mínimo
mus = np.arange(29.0, 29.8, 0.0005)
chis = np.array([chi2(mu) for mu in mus])
i = np.argmin(chis)
mu_min, chi2_min = mus[i], chis[i]
print(f"mejor ajuste: mu = {mu_min:.4f},  chi2_min = {chi2_min:.2f}")

# %%
# Paso 5: error con Delta chi^2 = 1. Dos formas: mirar la rejilla o buscar el cruce con brentq
dentro = mus[chis <= chi2_min + 1]
print(f"rejilla:  mu entre {dentro.min():.4f} y {dentro.max():.4f}")

g = lambda mu: chi2(mu) - (chi2_min + 1)
mu_izq, mu_der = brentq(g, mu_min - 0.5, mu_min), brentq(g, mu_min, mu_min + 0.5)
print(f"brentq:   mu = {mu_min:.4f} -{mu_min - mu_izq:.4f} +{mu_der - mu_min:.4f}")

fig, ax = plt.subplots()
ax.plot(mus, chis - chi2_min)
ax.axhline(1, color="C3", ls="--"); ax.axvspan(mu_izq, mu_der, color="C3", alpha=0.15)
ax.set_xlim(mu_min - 0.12, mu_min + 0.12); ax.set_ylim(-0.5, 12)
ax.set_xlabel(r"$\mu$"); ax.set_ylabel(r"$\chi^2-\chi^2_{\min}$")
fig.tight_layout(); fig.savefig(FIG / "ej2_parabola.png", dpi=150)

# %%
# Paso 6: comprobación analítica. Con un solo parámetro que entra sumando, el mínimo es la media ponderada
w = 1 / sigma**2
mu_analitico = np.sum(w * (m - m_modelo(logP, 0))) / np.sum(w)
sigma_analitico = 1 / np.sqrt(np.sum(w))
print(f"analítico: mu = {mu_analitico:.4f} ± {sigma_analitico:.4f}")

# %%
# Paso 7: bondad del ajuste y distancia
nu = len(m) - 1                           # grados de libertad: datos - parámetros
print(f"chi2_min / nu = {chi2_min:.1f} / {nu} = {chi2_min / nu:.2f}")
d_Mpc = 10**(mu_min / 5 + 1) / 1e6        # mu = 5 log10(d / 10 pc)
sigma_d = d_Mpc * np.log(10) / 5 * sigma_analitico
print(f"distancia: {d_Mpc:.2f} ± {sigma_d:.2f} Mpc")

# %%
# Paso 8: residuos. Si el modelo es bueno, se reparten alrededor de 0 sin tendencia
fig, ax = plt.subplots()
ax.errorbar(logP, m - m_modelo(logP, mu_min), yerr=sigma, fmt="o", capsize=2)
ax.axhline(0, color="C3")
ax.set_xlabel(r"$\log_{10}(P/\mathrm{días})$"); ax.set_ylabel(r"$m-m^{\rm th}$ (mag)")
fig.tight_layout(); fig.savefig(FIG / "ej2_residuos.png", dpi=150)

# %% [markdown]
# **Qué hemos aprendido.**
# - Leer datos con `np.loadtxt(..., unpack=True)` y dibujarlos antes de ajustar.
# - Un ajuste por $\chi^2$ es: función modelo → función $\chi^2$ → mínimo → $\Delta\chi^2=1$.
# - Siempre que exista, comparar con la solución analítica.
#
# **Pregunta para el siguiente ejemplo.** Hemos supuesto que $b$ es exacto. Si $b$ tiene un error de 0.1 mag,
# ese error es **el mismo para las 40 cefeidas**: ¿cómo se mete en el $\chi^2$?
