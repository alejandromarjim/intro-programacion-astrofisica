# Introducción a la programación en Astrofísica y Cosmología

Material de la sesión de introducción a la programación científica de la asignatura **Astrofísica y Cosmología**
(Grado en Física, Universidad de Castilla-La Mancha, Toledo). Es una sesión de unas **2 horas** que se hace antes de la
práctica [CosmoLab](https://github.com/alejandromarjim/cosmolab-supernovas). En ella se resuelven en directo cinco
problemas pequeños de astrofísica. Los problemas son distintos de los de la práctica, pero usan las mismas técnicas.

Cada ejemplo se trabaja siempre de la misma forma:

1. **Problema**: qué pregunta física queremos responder.
2. **Qué tenemos**: datos, constantes y ecuaciones conocidas.
3. **Qué queremos**: el número o la gráfica que lo responde.
4. **Ecuaciones**: cada símbolo, con su significado y sus unidades.
5. **Lógica del programa**: los pasos en palabras, antes de escribir código.
6. **Código paso a paso**, ejecutando y mirando la salida en cada paso.
7. **Comprobación**: un caso que sabemos resolver a mano (un límite analítico, una ley conocida).

El lenguaje de la sesión es **Python** en cuadernos **Jupyter**. También están los mismos cinco ejemplos en **MATLAB**
(carpeta [`matlab/`](matlab)) para quien prefiera ese lenguaje.

---

## Contenido del repositorio

```
intro-programacion-astrofisica/
├── presentacion/          Presentación de la sesión (.pptx editable y .pdf)
├── cuadernos_clase/       Cuadernos para seguir la clase: texto, ecuaciones y pistas; el código lo escribes tú
├── cuadernos_resueltos/   Los mismos cuadernos resueltos y ejecutados, con sus gráficas
├── scripts_py/            Los cuadernos resueltos como scripts .py con celdas "# %%" (VS Code, Spyder)
├── matlab/                Los cinco ejemplos en MATLAB (también funcionan en GNU Octave)
├── datos/                 Catálogo simulado de cefeidas y el programa que lo genera
├── figuras/               Gráficas que guardan los cuadernos resueltos
├── regenerar_cuadernos_clase.py   (profesor) crea cuadernos_clase/ a partir de scripts_py/
├── requirements.txt       Paquetes de Python (para pip)
├── environment.yml        Entorno de conda con los mismos paquetes
├── LICENSE                Licencia MIT del código
└── LICENSE-CONTENIDOS.md  Licencia CC BY 4.0 de los contenidos y créditos de las imágenes
```

### ¿Qué fichero uso?

| Si quieres… | Abre… |
|---|---|
| Seguir la clase escribiendo el código tú mismo | `cuadernos_clase/` |
| Repasar después de clase o comprobar tu solución | `cuadernos_resueltos/` |
| Trabajar en un editor (VS Code, Spyder, PyCharm) en vez de Jupyter | `scripts_py/` |
| Hacerlo en MATLAB | `matlab/` |
| Ver las diapositivas sin PowerPoint | `presentacion/Introduccion_programacion.pdf` |

---

## Los cinco ejemplos

| # | Cuaderno | Problema físico | Qué se aprende de programación |
|---|---|---|---|
| 0 | `00_calentamiento_cuerpo_negro` | ¿A qué longitud de onda emite más una estrella? Ley de Planck y ley de Wien | Constantes y unidades del SI, funciones, *arrays* de `numpy`, bucles frente a operaciones vectorizadas, gráficas con escala logarítmica, `argmax`. Qué pasa si se olvida pasar de nm a m |
| 1 | `01_edad_del_universo` | ¿Qué edad tiene el universo? Tiempo de retrospección en un universo de Friedmann | Integración numérica con `scipy.integrate.quad` (también hasta infinito), funciones con parámetros, conversión de unidades (km/s/Mpc → Gaños), **comprobar con un caso analítico** (Einstein–de Sitter), integral acumulada (`cumulative_trapezoid`), resolver una ecuación con `brentq` |
| 2 | `02_cefeidas_un_parametro` | ¿A qué distancia está una galaxia? Ajuste del módulo de distancia μ con la relación periodo-luminosidad de las cefeidas | Leer un fichero de datos (`loadtxt`), dibujar los datos antes de nada (`errorbar`), escribir una función χ², barrido en una rejilla, error con Δχ² = 1, comprobación con la media ponderada, bondad del ajuste (χ²/ν), residuos, propagación de errores |
| 3 | `03_cefeidas_covarianza_dos_parametros` | El mismo problema con un error común a todas las cefeidas (el punto cero) y dos parámetros libres | Matriz de covarianza, producto matricial (`@`), inversa, χ² con covarianza, rejilla 2D, contornos de 1, 2 y 3σ (`contour`), perfil de un parámetro, minimización con `scipy.optimize.minimize`. Por qué ignorar las correlaciones da errores demasiado pequeños |
| 4 | `04_mcmc_metropolis` | Muestrear la distribución de (μ, a) en vez de barrer una rejilla | Números aleatorios con semilla, bucle con una condición de aceptación, algoritmo de Metropolis, traza de la cadena y quemado, histogramas, percentiles 16-50-84 |

Los cuadernos 2, 3 y 4 usan el mismo fichero de datos, `datos/cefeidas_galaxia.txt`: 40 cefeidas **simuladas** con
periodo (log₁₀ P), magnitud aparente m y su error. Lo genera `datos/generar_datos.py` con semilla fija (2026), así que
siempre sale el mismo fichero. Los valores de la relación periodo-luminosidad son ilustrativos.

### Correspondencia Python ↔ MATLAB

| Python (`scripts_py/`, cuadernos) | MATLAB (`matlab/`) |
|---|---|
| `00_calentamiento_cuerpo_negro.py` | `ej0_calentamiento_cuerpo_negro.m` |
| `01_edad_del_universo.py` | `ej1_edad_del_universo.m` |
| `02_cefeidas_un_parametro.py` | `ej2_cefeidas_un_parametro.m` |
| `03_cefeidas_covarianza_dos_parametros.py` | `ej3_cefeidas_covarianza_dos_parametros.m` |
| `04_mcmc_metropolis.py` | `ej4_mcmc_metropolis.m` |

| En Python | En MATLAB |
|---|---|
| `scipy.integrate.quad` | `integral` |
| `scipy.optimize.brentq` | `fzero` |
| `scipy.optimize.minimize` | `fminsearch` |
| `scipy.integrate.cumulative_trapezoid` | `cumtrapz` |
| `np.loadtxt` | `textscan` (con `'CommentStyle', '#'`) |
| `A @ B` (producto matricial), `A * B` (elemento a elemento) | `A * B` (producto matricial), `A .* B` (elemento a elemento) |
| índices desde 0 | índices desde 1 |
| `np.random.default_rng(2026)` | `rng(2026)` |

Los números aleatorios de MATLAB y de numpy no son iguales, así que en el ejemplo 4 los valores coinciden dentro de
los errores, no cifra a cifra.

---

## Instalación

Necesitas **Python 3** (3.9 o posterior) con `numpy`, `scipy`, `matplotlib` y **Jupyter**. Elige una de estas opciones.

### Opción A (recomendada): Anaconda o Miniconda

[Anaconda](https://www.anaconda.com/download) ya trae Python, Jupyter, numpy, scipy y matplotlib, así que no hay que
instalar nada más. Es lo más sencillo en Windows.

1. Descarga e instala Anaconda (o [Miniconda](https://docs.conda.io/en/latest/miniconda.html), más ligero).
2. Abre **Anaconda Navigator** y lanza **JupyterLab**, o abre *Anaconda Prompt* y escribe `jupyter lab`.

Si prefieres un entorno aparte solo para la asignatura (por ejemplo, con Miniconda), en la carpeta del repositorio:

```bash
conda env create -f environment.yml
conda activate astro-prog
jupyter lab
```

### Opción B: Python y pip

Si ya tienes Python instalado:

```bash
python -m venv .venv
# Windows:      .venv\Scripts\activate
# Linux/macOS:  source .venv/bin/activate
pip install -r requirements.txt
jupyter lab
```

### Opción C: VS Code

[Visual Studio Code](https://code.visualstudio.com/) con las extensiones **Python** y **Jupyter** abre directamente los
`.ipynb`, y también los `.py` de `scripts_py/`: cada línea `# %%` es una celda que se ejecuta con *Run Cell*. Necesitas
igualmente Python con los paquetes (opción A o B).

### Opción D: MATLAB o GNU Octave

- **MATLAB** R2019b o posterior, sin *toolboxes* adicionales. La UCLM tiene licencia de campus para estudiantes.
- **GNU Octave** (gratuito, [octave.org](https://octave.org)) también ejecuta los cinco ficheros de `matlab/`.

### Comprobar que todo funciona

En una celda de Jupyter (o en la terminal, con `python -c "..."`):

```python
import numpy, scipy, matplotlib
print(numpy.__version__, scipy.__version__, matplotlib.__version__)
```

Si imprime tres números de versión, está todo listo.

---

## Cómo descargar el material

- **Sin git**: botón verde **Code → Download ZIP** en esta página, y descomprime el ZIP.
- **Con git** (recomendado, porque así recibes las actualizaciones):

  ```bash
  git clone https://github.com/alejandromarjim/intro-programacion-astrofisica.git
  cd intro-programacion-astrofisica
  ```

  Cuando el profesor actualice el material, para traer los cambios:

  ```bash
  git pull
  ```

  Si has modificado algún cuaderno y `git pull` protesta, guarda tu versión con otro nombre (o trabaja siempre en una
  copia, por ejemplo `02_cefeidas_un_parametro_mio.ipynb`) para no chocar con las actualizaciones.

## Cómo ejecutarlo

### Python / Jupyter

1. Abre JupyterLab **en la carpeta del repositorio**.
2. Entra en `cuadernos_clase/` (o `cuadernos_resueltos/`) y abre el cuaderno.
3. Ejecuta las celdas en orden con **Mayús + Intro**.

Los cuadernos leen los datos de `../datos` y guardan las figuras en `../figuras`, así que hay que abrirlos **desde su
carpeta** del repositorio, sin moverlos.

Los scripts de `scripts_py/` se ejecutan desde su carpeta:

```bash
cd scripts_py
python 01_edad_del_universo.py
```

### MATLAB / Octave

Pon como carpeta actual la raíz del repositorio o la carpeta `matlab/` y ejecuta el fichero (botón **Run** o escribiendo
su nombre). Cada fichero está dividido en secciones `%%` que se pueden ejecutar una a una con **Run Section**
(Ctrl + Intro), igual que las celdas de un cuaderno.

```matlab
cd matlab
ej2_cefeidas_un_parametro
```

---

## Plan de la sesión (2 horas)

| Min. | Parte | Contenido |
|---|---|---|
| 10 | Introducción | Objetivos, método de trabajo, herramientas, cómo funciona Jupyter |
| 10 | Ejemplo 0 | Espectro de cuerpo negro |
| 25 | Ejemplo 1 | Edad del universo e integración numérica |
| 30 | Ejemplo 2 | Distancia con cefeidas: χ² con un parámetro |
| 30 | Ejemplo 3 | Covarianza y dos parámetros |
| 15 | Ejemplo 4 | Cadena de Metropolis |
| 10 | Cierre | De esta clase a la práctica CosmoLab; errores típicos; lista de comprobación |

Si falta tiempo, el ejemplo 4 queda como tarea: el cuaderno resuelto se puede seguir solo.

## Resultados para comprobar

Si tu código está bien, deberías obtener esto (cuadernos resueltos; en MATLAB salen los mismos números):

| Ejemplo | Resultado |
|---|---|
| 0 | Máximo del Sol (5772 K): 502.3 nm numérico y 502.0 nm con la ley de Wien |
| 1 | 1/H₀ = 13.97 Gaños (h = 0.7). Einstein–de Sitter: 9.3123 Gaños, igual que (2/3)·1/H₀. ΛCDM (Ω_M = 0.3, Ω_Λ = 0.7): 13.47 Gaños; con h = 0.674 y Ω_M = 0.315: 13.80 Gaños. La luz que salió hace 10 Gaños viene de z = 1.856 |
| 2 | μ = 29.457 ± 0.022 (igual que la media ponderada); χ²/ν = 38.3/39; d = 7.79 ± 0.08 Mpc |
| 3 | (μ, a) = (29.46, −2.47) con las dos matrices. Error de μ: ±0.100 con la covarianza completa y ±0.023 solo con la diagonal |
| 4 | Fracción aceptada ≈ 0.49; μ ≈ 29.46 ± 0.10 y a ≈ −2.47 ± 0.06, como el perfil del ejemplo 3 |

## Errores típicos

- **Unidades**: la ley de Planck con λ en nm en vez de en m da números sin sentido (el ejemplo 0 lo muestra a propósito).
- **Abrir el cuaderno fuera de su carpeta**: entonces no encuentra `../datos/cefeidas_galaxia.txt`.
- **Ejecutar las celdas desordenadas**: si algo falla sin motivo, *Kernel → Restart Kernel and Run All Cells*.
- **`*` frente a `@`** en Python (y `.*` frente a `*` en MATLAB): uno multiplica elemento a elemento y el otro es el
  producto de matrices.
- **No dibujar los datos** antes de ajustar.

---

## Para el profesor

- La presentación (`presentacion/Introduccion_programacion.pptx`) tiene, para cada ejemplo, el problema, las ecuaciones
  con su tabla de símbolos, la lógica del programa, el código paso a paso con su salida y la comprobación. Las **notas
  del orador** dicen qué hacer en cada diapositiva.
- Los cuadernos de clase se generan desde `scripts_py/`. Si cambias un script, ejecuta (necesita `jupytext`):

  ```bash
  python regenerar_cuadernos_clase.py
  ```

  Se mantienen el texto, las celdas marcadas como `[dado]` y la primera línea de comentario de cada paso, que es la
  pista; el resto del código queda en blanco.
- Para regenerar los cuadernos resueltos ejecutados: `jupytext --to ipynb --execute scripts_py/*.py` y moverlos a
  `cuadernos_resueltos/`.

## Siguiente paso: la práctica CosmoLab

Con estas técnicas se hace la práctica **CosmoLab**: medir la expansión del universo con supernovas de tipo Ia del
catálogo Pantheon+SH0ES. Repositorio: **https://github.com/alejandromarjim/cosmolab-supernovas**

| Técnica en esta sesión | Dónde aparece en CosmoLab |
|---|---|
| Integral con `quad` y comprobación analítica (ej. 1) | Distancia de luminosidad d_L(z) |
| χ² y Δχ² = 1 (ej. 2) | Ajuste de H₀ y de Ω_M |
| Matriz de covarianza y contornos (ej. 3) | Covarianza 277×277 de las supernovas, contornos en (Ω_M, Ω_Λ) |
| Metropolis (ej. 4) | MCMC de los parámetros cosmológicos |

## Licencia

- Código: [MIT](LICENSE).
- Presentación, textos y figuras propias: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/deed.es).
- Las imágenes astronómicas de la presentación son de ESA/Hubble (CC BY 4.0) y llevan su crédito en la diapositiva.
  Los logotipos de la UCLM son marcas de la universidad.

Detalles y créditos en [LICENSE-CONTENIDOS.md](LICENSE-CONTENIDOS.md).

## Contacto

Dr. Alejandro Martínez Jiménez · Departamento de Física, Universidad de Castilla-La Mancha (Toledo) ·
alejandro.mjimenez@uclm.es

Si encuentras un error en el material, abre una *issue* en este repositorio o escríbeme por correo.
