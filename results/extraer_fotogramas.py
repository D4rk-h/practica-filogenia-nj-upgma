"""Extrae fotogramas del GIF generado por provided/generar_animacion.py para el informe."""
from pathlib import Path
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
gif = Image.open(ROOT / "data/generado/imagenes/construccion-upgma.gif")
# El GIF optimizado guarda un fotograma por pantalla: secuencias, alineamiento, matriz, 4 pasos UPGMA, árbol
for idx, name in [(1, "fotograma-alineamiento.png"), (3, "fotograma-upgma-paso1.png"), (4, "fotograma-upgma-paso2.png")]:
    gif.seek(idx)
    gif.convert("RGB").save(ROOT / "results" / name)
    print(name, gif.size)
