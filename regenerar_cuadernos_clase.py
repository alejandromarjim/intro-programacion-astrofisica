"""Crea los cuadernos de clase a partir de los resueltos: mantiene el texto, las celdas [dado]
y la primera línea de comentario de cada paso (la pista); el resto del código se deja en blanco."""
from pathlib import Path
import jupytext

BASE = Path(__file__).parent
(BASE / "cuadernos_clase").mkdir(exist_ok=True)
for src in sorted((BASE / "scripts_py").glob("*.py")):
    nb = jupytext.read(src)
    for cell in nb.cells:
        if cell.cell_type != "code" or "[dado]" in cell.source:
            continue
        lines = cell.source.splitlines()
        pista = []
        for ln in lines:
            if ln.startswith("#"):
                pista.append(ln)
            else:
                break
        cell.source = "\n".join(pista + ["", "# Escribe aquí el código", ""])
        cell.outputs = []
    nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
    out = BASE / "cuadernos_clase" / (src.stem + "_clase.ipynb")
    jupytext.write(nb, out)
    print("escrito", out.name)
