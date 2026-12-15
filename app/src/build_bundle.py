"""Gera app/py_bundle.json com o código Python do motor usado pela calculadora (rodar após mudar o motor)."""
import json, pathlib, shutil
root = pathlib.Path(__file__).parent  # app/src
site = root.parent / "site"
motor = root.parent.parent / "motor" / "verto_struct"
files = ["__init__.py", "model.py", "solver.py", "verification.py",
         "design/__init__.py", "design/materials.py", "design/beam.py", "design/column.py", "design/section.py", "design/slab.py", "design/foundations.py", "design/foundations2.py", "design/wind.py", "design/stability.py", "design/stairs.py", "design/retaining.py", "design/special.py", "design/building.py", "design/slabs_special.py", "design/shed.py", "design/steel.py", "design/tanks.py", "design/combos.py", "design/detailing.py", "design/coldformed.py", "design/fsm.py", "design/flatslab.py", "design/connections.py", "design/foundations3.py", "io/__init__.py", "io/dxf.py", "frame3d.py",
         "fem/__init__.py", "fem/mesh.py", "fem/q4.py", "fem/recovery.py", "fem/plate.py", "fem/membrane.py"]
bundle = {f"py/verto_struct/{f}": (motor / f).read_text(encoding="utf-8") for f in files}
bundle["py/verto_app.py"] = (root / "verto_app.py").read_text(encoding="utf-8")
(site / "py_bundle.json").write_text(json.dumps(bundle, ensure_ascii=False), encoding="utf-8")
print(len(bundle), "arquivos,", (site / "py_bundle.json").stat().st_size // 1024, "KB")
