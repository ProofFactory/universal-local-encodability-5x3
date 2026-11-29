"""Verify the printed appendix tables against their independent integer computations."""
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

here = Path(__file__).resolve().parent
manuscript = (here / "ule_5x3.tex").read_text().split(r"\heading{appendix}", 1)[1]
compact = "".join(manuscript.split())
group_checks = run_path(str(here.parent / "outputs/verify_5x3.py"))
coordinate = group_checks["off_diagonal"]


def tex_linear(a, b, variable):
    """Render a+b*variable in the convention of the two manuscript tables."""
    if b == 0:
        return str(a)
    coefficient = "" if abs(b) == 1 else str(abs(b))
    sign = "-" if b < 0 else ("+" if a else "")
    return (str(a) if a else "") + sign + coefficient + variable


for row, weights in enumerate(group_checks["coeff"][1:], 1):
    cells = []
    for j in (0, 1):
        a, b = coordinate(weights, j)
        cells.append("(" + tex_linear(*a, r"\phi") + "," + tex_linear(*b, r"\phi") + ")")
    literal = str(row) + "&$" + cells[0] + "$&$" + cells[1] + r"$\\"
    if literal not in compact:
        raise ValueError(f"Mismatch in unrephased coefficient row {row}: {literal}")

with TemporaryDirectory() as tmp, ZipFile(here / "audit/audit_checks.zip") as archive:
    script = Path(tmp) / "verify_class_sum.py"
    script.write_bytes(archive.read(script.name))
    class_sum = run_path(str(script))
matrix = class_sum["times"](4, class_sum["K"])
rows = ["&".join(tex_linear(v.a, v.b, "s") for v in row) for row in matrix]
literal = r"4K=\begin{pmatrix}" + r"\\".join(rows) + r"\end{pmatrix}"
if literal not in compact:
    raise ValueError("Printed 4K matrix differs from the exact twelve-rotation calculation.")
print("Verified all 16 unrephased coefficients and all 16 entries of 4K against the final TeX.")
