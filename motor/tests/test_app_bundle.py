"""A calculadora roda só com os arquivos do py_bundle.json: reconstrói o pacote e executa todas as abas isoladas."""
import pathlib
import subprocess
import sys

APP = pathlib.Path(__file__).resolve().parents[2] / "app" / "src"


def test_bundle_completo_roda_todas_as_abas():
    subprocess.run([sys.executable, str(APP / "build_bundle.py")], check=True, capture_output=True)
    r = subprocess.run([sys.executable, str(APP / "test_bundle.py")], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
