# %% [markdown]
# # 1. ¿Qué edad tiene el universo? Integración numérica
#
# **Problema.** Cuando miramos una galaxia lejana la vemos como era cuando salió su luz. ¿Hace cuánto
# tiempo salió la luz de una galaxia con redshift $z$? ¿Qué edad tiene el universo?
#
# **¿Qué tenemos?** Un modelo cosmológico: $H_0=100\,h$ km s$^{-1}$ Mpc$^{-1}$, $\Omega_M$ y $\Omega_\Lambda$
# (la curvatura es $\Omega_k=1-\Omega_M-\Omega_\Lambda$). Y la relación entre tiempo y redshift,
# $dt=-dz/[(1+z)H(z)]$.
#
# **¿Qué queremos?** El tiempo de retrospección $t_{\rm retro}(z)$, la edad $t_0$ y el redshift al que la luz
# salió hace 10 mil millones de años.
#
# **Ecuaciones.**
# $$E(z)=\frac{H(z)}{H_0}=\sqrt{\Omega_M(1+z)^3+\Omega_k(1+z)^2+\Omega_\Lambda},\qquad
# t_{\rm retro}(z)=\frac{1}{H_0}\int_0^z\frac{dz'}{(1+z')\,E(z')},\qquad t_0=t_{\rm retro}(\infty)$$
#
# | Símbolo | Qué es |
# |---|---|
# | $1/H_0$ | tiempo de Hubble: la escala de tiempo del problema (≈ 14 Gaños para $h=0.7$) |
# | $E(z)$ | ritmo de expansión en el pasado, en unidades de $H_0$ |
# | $z'$ | variable de integración: los redshifts por los que pasa la luz |
# | $t_{\rm retro}$ | cuánto hace que salió la luz |
# | $t_0$ | edad del universo: la integral hasta $z\to\infty$ |
#
# **Caso de comprobación.** En el universo de Einstein–de Sitter ($\Omega_M=1$, $\Omega_\Lambda=0$) la integral es
# analítica: $t_0=\tfrac{2}{3}\,\tfrac{1}{H_0}$.
#
# **Lógica del programa.**
# 1. Unidades: calcular $1/H_0$ en Gaños.
# 2. Función $E(z)$ y función integrando.
# 3. Integrar con `scipy.integrate.quad` → función $t_{\rm retro}(z)$.
# 4. **Comprobar** con Einstein–de Sitter antes de seguir.
# 5. Recorrer muchos $z$ (bucle) y dibujar; después, versión rápida con `cumulative_trapezoid`.
# 6. Resolver $t_{\rm retro}(z)=10$ Gaños con `brentq`.

# %%
# [dado] Bibliotecas
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import constants as cte
from scipy.integrate import quad, cumulative_trapezoid
from scipy.optimize import brentq

plt.rcParams.update({"font.size": 15, "figure.figsize": (7.5, 4.6), "axes.grid": True, "grid.alpha": 0.3})
FIG = Path("../figuras"); FIG.mkdir(exist_ok=True)

# %%
# Paso 1: unidades. 1/H0 en Gaños, con H0 = 100 h km/s/Mpc
Mpc_km = cte.parsec * 1e6 / 1e3          # 1 Mpc en km
Gano_s = 1e9 * cte.Julian_year           # mil millones de años en segundos

def tiempo_hubble(h):
    """1/H0 en Gaños."""
    H0 = 100 * h / Mpc_km                # en s^-1
    return 1 / H0 / Gano_s

print(f"1/H0 = {tiempo_hubble(0.7):.2f} Gaños para h = 0.7")

# %%
# Paso 2: E(z) y el integrando. Los parámetros van como argumentos, nunca como variables globales
def E(z, Om, OL):
    Ok = 1 - Om - OL
    return np.sqrt(Om * (1 + z)**3 + Ok * (1 + z)**2 + OL)

def integrando(z, Om, OL):
    return 1 / ((1 + z) * E(z, Om, OL))

print(E(0, 0.3, 0.7))   # debe dar 1: hoy H = H0

# %%
# Paso 3: integrar con quad. Devuelve (valor, estimación del error)
def t_retro(z, h, Om, OL):
    """Tiempo de retrospección en Gaños."""
    integral, error = quad(integrando, 0, z, args=(Om, OL))
    return tiempo_hubble(h) * integral

def edad(h, Om, OL):
    return t_retro(np.inf, h, Om, OL)    # quad acepta límites infinitos

# %%
# Paso 4: COMPROBACIÓN con el caso analítico (Einstein-de Sitter)
h = 0.7
print(f"EdS numérico: {edad(h, 1.0, 0.0):.4f} Gaños   analítico 2/3 · 1/H0: {2 / 3 * tiempo_hubble(h):.4f} Gaños")

# %%
# Paso 5: el modelo estándar, y con parámetros de Planck (h = 0.674, Om = 0.315)
print(f"ΛCDM (h = 0.7, Om = 0.3):     {edad(0.7, 0.3, 0.7):.2f} Gaños")
print(f"ΛCDM (h = 0.674, Om = 0.315): {edad(0.674, 0.315, 0.685):.2f} Gaños")

# %%
# Paso 6: t_retro(z) para muchos z. Primero con un bucle (claro pero lento)
zs = np.linspace(0, 6, 300)
modelos = {r"ΛCDM ($\Omega_M$=0.3, $\Omega_\Lambda$=0.7)": (0.3, 0.7),
           r"solo materia ($\Omega_M$=0.3)": (0.3, 0.0),
           r"Einstein–de Sitter ($\Omega_M$=1)": (1.0, 0.0)}
fig, ax = plt.subplots()
for nombre, (Om, OL) in modelos.items():
    t = np.array([t_retro(z, h, Om, OL) for z in zs])      # un quad por cada z
    ax.plot(zs, t, label=nombre)
ax.axhline(10, color="gray", ls="--", lw=1)
ax.set_xlabel("redshift z"); ax.set_ylabel("tiempo de retrospección (Gaños)")
ax.legend(fontsize=12, loc="lower right")
fig.tight_layout(); fig.savefig(FIG / "ej1_retrospeccion.png", dpi=150)

# %%
# Paso 7: versión rápida. Una sola integral acumulada en una rejilla fina de z
zf = np.linspace(0, 6, 3001)
t_rapido = tiempo_hubble(h) * cumulative_trapezoid(integrando(zf, 0.3, 0.7), zf, initial=0)
print(f"t_retro(z=6): quad {t_retro(6, h, 0.3, 0.7):.4f}   trapecios {t_rapido[-1]:.4f} Gaños")

# %%
# Paso 8: problema inverso. ¿A qué z salió la luz hace 10 Gaños? Buscar el cero de f(z) = t_retro(z) - 10
f = lambda z: t_retro(z, h, 0.3, 0.7) - 10
z10 = brentq(f, 0.01, 20)               # hace falta un intervalo en el que f cambie de signo
print(f"La luz salió hace 10 Gaños de las galaxias con z = {z10:.3f}")
print(f"Edad del universo entonces: {edad(h, 0.3, 0.7) - 10:.2f} Gaños")

# %% [markdown]
# **Qué hemos aprendido.**
# - Una integral que depende de parámetros se programa como función `integrando(z, *parámetros)` y se pasa a `quad` con `args`.
# - Antes de fiarse del código, se comprueba con un caso con solución analítica.
# - Para muchos valores, un bucle con `quad` funciona; `cumulative_trapezoid` lo hace de una vez.
# - Para "¿para qué $x$ vale tanto?", `brentq` busca el cero de $f(x)-\text{valor}$.
#
# **Error típico.** Mezclar unidades: $H_0$ en km s$^{-1}$ Mpc$^{-1}$ no se puede invertir directamente;
# hay que pasar Mpc a km para obtener segundos.
