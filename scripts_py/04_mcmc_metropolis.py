# %% [markdown]
# # 4. Muestrear en vez de barrer: una cadena de Metropolis
#
# **Problema.** Con 2 parámetros la rejilla del ejemplo 3 costó unas 36 000 evaluaciones de $\chi^2$. Con 6
# parámetros y 20 valores por eje serían $6.4\times10^7$. ¿Se puede obtener lo mismo con menos?
#
# **¿Qué tenemos?** La función $\chi^2(\mu,a)$ del ejemplo 3 y un generador de números aleatorios.
#
# **¿Qué queremos?** Una muestra de puntos $(\mu,a)$ distribuida como $\mathcal L\propto e^{-\chi^2/2}$, y de ella
# la media, los percentiles y el histograma de cada parámetro.
#
# **Ecuación (regla de Metropolis).** Desde $\boldsymbol\theta$ se propone $\boldsymbol\theta'=\boldsymbol\theta+\boldsymbol\delta$ y se acepta con
# $$P_{\rm acept}=\min\left[1,\ e^{-[\chi^2(\boldsymbol\theta')-\chi^2(\boldsymbol\theta)]/2}\right]$$
#
# | Símbolo | Qué es |
# |---|---|
# | $\boldsymbol\theta=(\mu,a)$ | posición actual de la cadena |
# | $\boldsymbol\delta$ | paso aleatorio gaussiano (su tamaño lo elegimos) |
# | $P_{\rm acept}$ | si $\chi^2$ baja, se acepta siempre; si sube, a veces |
#
# **Lógica del programa.**
# 1. Generador aleatorio con semilla (resultados reproducibles).
# 2. Bucle: proponer → calcular $\chi^2$ → aceptar o no → guardar el punto actual.
# 3. Mirar la cadena (traza), descartar el principio (quemado).
# 4. Histograma y percentiles 16, 50, 84.

# %%
# [dado] Bibliotecas, datos y chi^2 del ejemplo 3
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 15, "figure.figsize": (7.5, 4.6), "axes.grid": True, "grid.alpha": 0.3})
FIG = Path("../figuras"); FIG.mkdir(exist_ok=True)
DATOS = next(p for p in (Path("datos"), Path("../datos")) if (p / "cefeidas_galaxia.txt").exists())
logP, m, sigma = np.loadtxt(DATOS / "cefeidas_galaxia.txt", unpack=True)
N = len(m); b, sigma_b = -4.05, 0.10
Cinv = np.linalg.inv(np.diag(sigma**2) + sigma_b**2 * np.ones((N, N)))

def chi2(theta):
    mu, a = theta
    r = m - (a * (logP - 1) + b + mu)
    return r @ Cinv @ r

# %%
# Paso 1: preparar la cadena
rng = np.random.default_rng(2026)          # semilla: el mismo resultado cada vez
n_pasos = 20000
paso = np.array([0.08, 0.10])              # tamaño del salto en (mu, a)
theta = np.array([29.0, -2.0])             # punto inicial, lejos a propósito
c_actual = chi2(theta)
cadena = np.zeros((n_pasos, 2))
aceptados = 0

# %%
# Paso 2: el bucle de Metropolis
for k in range(n_pasos):
    propuesta = theta + paso * rng.standard_normal(2)
    c_prop = chi2(propuesta)
    if rng.random() < np.exp(-(c_prop - c_actual) / 2):   # si chi2 baja, exp(...) > 1: siempre acepta
        theta, c_actual = propuesta, c_prop
        aceptados += 1
    cadena[k] = theta                                      # si se rechaza, se repite el punto actual
print(f"fracción aceptada: {aceptados / n_pasos:.2f}   (conviene entre 0.25 y 0.5)")

# %%
# Paso 3: traza de la cadena. Los primeros pasos son el viaje desde el punto inicial (quemado)
fig, axs = plt.subplots(2, 1, sharex=True, figsize=(7.5, 4.6))
axs[0].plot(cadena[:, 0], lw=0.6); axs[0].set_ylabel(r"$\mu$")
axs[1].plot(cadena[:, 1], lw=0.6, color="C1"); axs[1].set_ylabel("a")
for ax in axs: ax.axvline(500, color="C3", ls="--")
axs[1].set_xlabel("paso"); axs[1].set_xlim(0, 3000)
fig.tight_layout(); fig.savefig(FIG / "ej4_traza.png", dpi=150)

# %%
# Paso 4: quitar el quemado, histogramas y percentiles 16, 50, 84
buena = cadena[500:]
fig, axs = plt.subplots(1, 2, figsize=(8.5, 4))
for ax, col, nombre, texto in zip(axs, (0, 1), (r"$\mu$", "a"), ("mu", "a")):
    p16, p50, p84 = np.percentile(buena[:, col], [16, 50, 84])
    ax.hist(buena[:, col], bins=50, density=True, color="C0" if col == 0 else "C1", alpha=0.8)
    for p in (p16, p50, p84): ax.axvline(p, color="k", ls="--", lw=1)
    ax.set_xlabel(nombre); ax.set_yticks([])
    print(f"{texto:>3s}: {p50:.3f} -{p50 - p16:.3f} +{p84 - p50:.3f}")
fig.tight_layout(); fig.savefig(FIG / "ej4_histogramas.png", dpi=150)

# %% [markdown]
# **Comprobación.** Los intervalos del 68 % de la cadena deben coincidir con los errores del perfil
# ($\Delta\chi^2=1$) del ejemplo 3.
#
# **Prueba en clase.** Cambia `paso` a `[0.005, 0.005]` y a `[1, 1]`: ¿qué pasa con la fracción aceptada
# y con la traza?
