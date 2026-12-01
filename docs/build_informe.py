"""Genera docs/informe.html (y con Edge headless, docs/informe.pdf) a partir de docs/informe.md.

Uso:  uv run --with markdown python docs/build_informe.py
"""
import re
import shutil
import subprocess
from pathlib import Path

import markdown

DOCS = Path(__file__).resolve().parent
CSS = """
@page { size: A4; margin: 16mm 17mm 16mm 17mm; }
body { font-family: 'Segoe UI', Calibri, Arial, sans-serif; font-size: 10pt; line-height: 1.38; color: #1d2733; }
h1 { font-size: 19pt; color: #123f5a; margin: 0 0 2px; }
h2 { font-size: 12.5pt; color: #155e63; margin: 13px 0 5px; border-bottom: 1px solid #c9d6df; padding-bottom: 2px; }
h1 + h2 { border: none; color: #4a6b80; font-weight: 500; font-style: italic; margin-top: 0; }
p, li { text-align: justify; margin: 4px 0; }
ul, ol { margin: 3px 0 3px 0; padding-left: 20px; }
table { border-collapse: collapse; width: 100%; margin: 6px 0; font-size: 8.6pt; page-break-inside: avoid; }
th, td { border: 1px solid #c9d6df; padding: 2px 5px; text-align: left; vertical-align: top; }
th { background: #eaf1f5; }
code { font-family: Consolas, monospace; font-size: 8.6pt; background: #f2f5f7; padding: 0 2px; }
pre { background: #f2f5f7; padding: 5px 7px; font-size: 7.6pt; overflow-wrap: anywhere; white-space: pre-wrap; margin: 5px 0; }
pre code { background: none; font-size: 7.6pt; }
img { display: block; max-width: 100%; margin: 6px auto 0; }
.caption { text-align: center; font-size: 8.5pt; color: #4a5a68; margin: 0 0 6px; }
a { color: #155e63; }
"""


def build():
    md = (DOCS / "informe.md").read_text(encoding="utf-8")
    html = markdown.markdown(md, extensions=["tables", "fenced_code"])
    # pie de figura a partir del texto alternativo
    html = re.sub(r'<p><img alt="([^"]*)" src="([^"]*)" ?/?></p>',
                  lambda m: f'<img alt="{m[1]}" src="{m[2]}"><p class="caption">Figura 1. {m[1]}</p>', html)
    doc = ("<!doctype html><html lang='es'><head><meta charset='utf-8'>"
           f"<title>Práctica A · Reconstrucción filogenética</title><style>{CSS}</style></head>"
           f"<body>{html}</body></html>")
    out = DOCS / "informe.html"
    out.write_text(doc, encoding="utf-8")
    edge = shutil.which("msedge") or r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe"
    if Path(edge).exists():
        subprocess.run([edge, "--headless", "--disable-gpu", "--no-pdf-header-footer",
                        f"--print-to-pdf={DOCS / 'informe.pdf'}", out.as_uri()], check=True, timeout=120)
        print("PDF:", DOCS / "informe.pdf")
    else:
        print("Edge no encontrado: abre informe.html e imprime a PDF")


if __name__ == "__main__":
    build()
