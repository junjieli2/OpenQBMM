#!/usr/bin/env python3
import math
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

case = pathlib.Path(__file__).resolve().parent
end = case / "0.1"

def value(path):
    text = path.read_text()
    match = re.search(r"internalField\s+uniform\s+([^;]+);", text)
    if not match:
        raise RuntimeError(f"Cannot read uniform internalField from {path}")
    return float(match.group(1))

s0 = value(end / "moment.0.singleCrystal")
a0 = value(end / "moment.0.agglomerate")
s3 = value(end / "moment.3.singleCrystal")
a3 = value(end / "moment.3.agglomerate")

Kss, Ksa, Kaa = 2e-7, 1e-7, 5e-8
s, a = 1e6, 0.0
dt = 1e-6
steps = round(0.1/dt)

def rhs(state):
    ss, aa = state
    return (
        -Kss*ss*ss - Ksa*ss*aa,
        0.5*Kss*ss*ss - 0.5*Kaa*aa*aa,
    )

for _ in range(steps):
    k1 = rhs((s, a))
    k2 = rhs((s + 0.5*dt*k1[0], a + 0.5*dt*k1[1]))
    k3 = rhs((s + 0.5*dt*k2[0], a + 0.5*dt*k2[1]))
    k4 = rhs((s + dt*k3[0], a + dt*k3[1]))
    s += dt*(k1[0] + 2*k2[0] + 2*k3[0] + k4[0])/6
    a += dt*(k1[1] + 2*k2[1] + 2*k3[1] + k4[1])/6

rel_s = abs(s0 - s)/max(abs(s), 1)
rel_a = abs(a0 - a)/max(abs(a), 1)
initial_m3 = 4.125e-6
m3_drift = abs((s3 + a3) - initial_m3)/initial_m3

all_values = []
for population in ("singleCrystal", "agglomerate"):
    for order in range(6):
        all_values.append(value(end / f"moment.{order}.{population}"))

assert a0 > 0, "ss collisions did not create the initially empty agglomerate population"
assert rel_s <= 2e-6, f"single m0 differs from RK4: {rel_s}"
assert rel_a <= 2e-6, f"agglomerate m0 differs from RK4: {rel_a}"
assert m3_drift <= 1e-9, f"total third-moment drift: {m3_drift}"
assert all(math.isfinite(v) and v >= -1e-14 for v in all_values)
print(f"PASS aggregationRegression rel_s={rel_s:.3e} rel_a={rel_a:.3e} m3_drift={m3_drift:.3e}")


def copy_case(work):
    for name in ("0", "constant", "system"):
        shutil.copytree(case / name, work / name, ignore=shutil.ignore_patterns("polyMesh"))


def run(work, *command, expected_error=None):
    result = subprocess.run(
        command, cwd=work, env=dict(os.environ, PWD=str(work)),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60,
    )
    if expected_error is None:
        if result.returncode:
            raise RuntimeError(result.stdout)
    elif result.returncode == 0 or expected_error not in result.stdout:
        raise RuntimeError(f"Expected {expected_error!r} from {command}\n{result.stdout}")


def check_euler(work):
    copy_case(work)
    prop = work / "constant/populationBalanceProperties"
    text = prop.read_text().replace("solveOde true;", "solveOde false;")
    prop.write_text(text)
    control = work / "system/controlDict"
    control.write_text(control.read_text().replace("0.1;", "0.01;"))
    run(work, "blockMesh")
    run(work, "crystallizationFoam")
    # One ordinary Euler step consumes 2000 singles and creates 1000 aggregates.
    for pop, expected in (("singleCrystal", 998000), ("agglomerate", 1000)):
        actual = value(work / "0.01" / f"moment.0.{pop}")
        assert math.isclose(actual, expected, rel_tol=1e-10), (pop, actual)

    # A larger ss kernel gives negative M0. Reject it before writing the step.
    shutil.rmtree(work / "0.01")
    prop.write_text(text.replace("2e-7;", "2e-3;"))
    run(work, "crystallizationFoam", expected_error="after the explicit Euler step")
    assert not (work / "0.01").exists()
    print("PASS explicit Euler accepts a valid step and rejects negative M0")


def check_parallel(work):
    copy_case(work)
    mesh = work / "system/blockMeshDict"
    mesh.write_text(mesh.read_text().replace("(1 1 1) simpleGrading", "(3 1 1) simpleGrading"))
    (work / "system/decomposeParDict").write_text("""
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
simpleCoeffs { n (2 1 1); delta 0.001; }
""")
    run(work, "blockMesh")
    run(work, "decomposePar")
    run(work, "mpirun", "-np", "2", "crystallizationFoam", "-parallel")
    run(work, "reconstructPar", "-latestTime")
    # The homogeneous solution must match the one-cell regression on both ranks.
    for pop in ("singleCrystal", "agglomerate"):
        for order in range(6):
            name = f"moment.{order}.{pop}"
            path = work / end.name / name
            match = re.search(r"internalField\s+nonuniform\s+List<scalar>\s+3\s*\(([^)]*)\)", path.read_text())
            cells = list(map(float, match.group(1).split())) if match else [value(path)] * 3
            expected = value(end / name)
            assert len(cells) == 3 and all(
                math.isclose(v, expected, rel_tol=1e-9) for v in cells
            ), (name, cells, expected)
    print("PASS two ranks with a 2+1 cell partition match the serial moments")


if "--check-euler" in sys.argv:
    with tempfile.TemporaryDirectory() as tmp:
        check_euler(pathlib.Path(tmp))

if "--check-parallel" in sys.argv:
    with tempfile.TemporaryDirectory() as tmp:
        check_parallel(pathlib.Path(tmp))
