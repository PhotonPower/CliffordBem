"""Typ-Stubs fuer das Erweiterungsmodul cliffordbem._cbem (v0.68).

Erzeugt bindings/python/cliffordbem/_cbem.pyi mit pybind11-stubgen aus dem gebauten Modul. Editoren, Jupyter und
Typpruefer (mypy, pyright) sehen damit Signaturen, Standardwerte und Docstrings. Die Typumwandler des Kerns beschreiben
Vektoren als ``numpy.ndarray[float64[3]]`` bzw. ``numpy.ndarray[complex128[3]]`` (lesbar in den Docstrings, aber kein
gueltiger Python-Typ); hier werden daraus die Aliase ``_Vec3Like`` und ``_CVec3Like``: Folge von drei Zahlen oder Array.
Standardwerte, die sich nicht als Ausdruck schreiben lassen (z. B. ``HMatrixParams(...)``), erscheinen als ``...``.

Aufruf nach dem Bau mit Python-Anbindung, aus dem Projektverzeichnis (braucht ``pip install pybind11-stubgen``):
  PYTHONPATH=build/python python3 tools/make_stubs.py            # schreibt die Stub-Datei
  PYTHONPATH=build/python python3 tools/make_stubs.py --check    # Ausgang 1, wenn die Stub-Datei veraltet ist
Nach jeder Aenderung der Python-Anbindung neu erzeugen und mit einchecken.
"""
import argparse
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TARGET = os.path.join(ROOT, "bindings", "python", "cliffordbem", "_cbem.pyi")
HEADER = "# Erzeugt von tools/make_stubs.py (pybind11-stubgen) aus dem gebauten Modul; nicht von Hand aendern.\n"
ALIASES = (
    "_Vec3Like: typing.TypeAlias = collections.abc.Sequence[float] | numpy.typing.NDArray[numpy.float64]\n"
    "_CVec3Like: typing.TypeAlias = collections.abc.Sequence[complex] | numpy.typing.NDArray[numpy.complex128]\n"
)


def generate() -> str:
    with tempfile.TemporaryDirectory() as tmp:
        cmd = [sys.executable, "-m", "pybind11_stubgen", "cliffordbem._cbem", "-o", tmp,
               "--enum-class-locations", "ThinLayerModel:cliffordbem._cbem",
               "--ignore-unresolved-names", "float64|complex128",
               "--ignore-invalid-expressions", r"HMatrixParams\(.*"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        errors = [l for l in r.stderr.splitlines() if "ERROR" in l]
        if r.returncode != 0 or errors:
            sys.stderr.write(r.stderr)
            raise SystemExit("make_stubs: pybind11-stubgen meldet Fehler")
        with open(os.path.join(tmp, "cliffordbem", "_cbem.pyi"), encoding="utf-8") as f:
            text = f.read()
    text = text.replace("numpy.ndarray[float64[3]]", "_Vec3Like").replace("numpy.ndarray[complex128[3]]", "_CVec3Like")
    # Artefakte von pybind11: __hash__ = None neben __eq__, Vergleiche mit konkretem Argumenttyp (zur Laufzeit korrekt)
    out = []
    for l in text.splitlines(keepends=True):
        st = l.strip()
        if st.startswith("__version__: str = "):                   # Wert aus CMakeLists.txt, sonst bei jeder Version veraltet
            l = "__version__: str\n"
        elif st.startswith("_SOURCE_DATA_DIR: str = "):            # Pfad des Bau-Rechners, nicht in die Stubs
            l = "_SOURCE_DATA_DIR: str\n"
        elif st.startswith("__hash__: typing.ClassVar[None] = None"):
            l = l.rstrip("\n") + "  # type: ignore[assignment]\n"
        elif st.startswith(("def __eq__(self, arg0:", "def __ne__(self, arg0:")) and "object" not in st:
            l = l.rstrip("\n") + "  # type: ignore[override]\n"
        out.append(l)
    text = "".join(out)
    lines = text.splitlines(keepends=True)
    # Aliase nach dem Importblock; benoetigte Importe ergaenzen
    last_import = max(i for i, l in enumerate(lines) if l.startswith(("import ", "from ")))
    head = lines[:last_import + 1]
    for mod in ("collections.abc", "numpy", "numpy.typing", "typing"):
        if f"import {mod}\n" not in head:
            head.append(f"import {mod}\n")
    return HEADER + "".join(head) + "\n" + ALIASES + "".join(lines[last_import + 1:])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="nur pruefen, ob die Stub-Datei aktuell ist")
    a = ap.parse_args()
    text = generate()
    if a.check:
        old = open(TARGET, encoding="utf-8").read() if os.path.exists(TARGET) else ""
        if old != text:
            print("make_stubs: bindings/python/cliffordbem/_cbem.pyi ist veraltet (tools/make_stubs.py ausfuehren)")
            raise SystemExit(1)
        print("make_stubs: Stub-Datei aktuell")
        return
    with open(TARGET, "w", encoding="utf-8") as f:
        f.write(text)
    print(f"make_stubs: {TARGET} geschrieben ({text.count(chr(10))} Zeilen)")


if __name__ == "__main__":
    main()
