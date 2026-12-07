"""Genera el catálogo simulado de cefeidas de una galaxia que usan los ejemplos 2, 3 y 4.

Los datos son SIMULADOS (no son una galaxia real). Se fijan unos valores "verdaderos" y se
añade ruido gaussiano, para que en clase se pueda comprobar si el ajuste los recupera.

Modelo: relación periodo-luminosidad de Leavitt en la banda V,
    M = a (log10 P - 1) + b,     m = M + mu
Valores ilustrativos (del orden de los publicados para la banda V):
    a = -2.43,  b = -4.05
Además, el punto cero real de la calibración está desplazado DELTA_B respecto al valor
"publicado" b: es un error común a todas las cefeidas (ejemplo 3).
"""
from pathlib import Path
import numpy as np

SEMILLA = 2026
N = 40                 # número de cefeidas
MU_VERDADERO = 29.40   # módulo de distancia de la galaxia (unos 7.6 Mpc)
A_VERDADERO = -2.43    # pendiente de la relación de Leavitt
B_PUBLICADO = -4.05    # punto cero que se da a los alumnos
SIGMA_B = 0.10         # incertidumbre de ese punto cero (mag)
DELTA_B = 0.08         # error real del punto cero en esta simulación (mag)
SIGMA_INT = 0.10       # dispersión intrínseca de la relación (mag)

rng = np.random.default_rng(SEMILLA)
logP = np.sort(rng.uniform(0.4, 1.8, N))                 # periodos de 2.5 a 63 días
sigma_fot = rng.uniform(0.05, 0.15, N)                    # error fotométrico de cada cefeida
sigma = np.sqrt(sigma_fot**2 + SIGMA_INT**2)              # error total que se da en el fichero
M = A_VERDADERO * (logP - 1) + (B_PUBLICADO + DELTA_B)
m = M + MU_VERDADERO + rng.normal(0, sigma)

salida = Path(__file__).with_name("cefeidas_galaxia.txt")
cabecera = ("Catálogo SIMULADO de cefeidas de una galaxia (generar_datos.py, semilla 2026)\n"
            "Columnas: log10(P/días)  m_V (mag aparente)  sigma_m (mag)")
np.savetxt(salida, np.column_stack([logP, m, sigma]), fmt="%.4f", header=cabecera)
print(f"Escrito {salida.name}: {N} cefeidas")
print(f"Valores verdaderos: mu = {MU_VERDADERO}, a = {A_VERDADERO}, b real = {B_PUBLICADO + DELTA_B:.2f}")
