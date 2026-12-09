"""Models for run_shg.py and shg_terms.py.

load(name) runs the model's engine notebook and ../notebooks/shg_sum.ipynb and returns their variables in a dict, plus
    n_occ      number of filled bands
    A_prim     primitive lattice vectors (rows, Angstrom)
    box        edges of the k-box centred on k = 0 (1/Angstrom)
    ops        point-group operations on k (3x3 matrices)
    taas_axes  True if k is in the TaAs axes
Names: wannier (32-band TaAs) and moore (4-band Weyl model).
"""
import json
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TAAS = os.path.dirname(HERE)
os.environ.setdefault("MPLBACKEND", "Agg")

C4 = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
C2 = C4 @ C4
Mx = np.diag([-1, 1, 1])
My = np.diag([1, -1, 1])
mm2 = [np.eye(3), C2, Mx, My]
C4v = [np.linalg.matrix_power(C4, n) @ M for n in range(4) for M in (np.eye(3), Mx)]


def code_cells(path):
    return ["".join(c["source"]) for c in json.load(open(path))["cells"] if c["cell_type"] == "code"]


def run_cells(path, ns, last=None, keep_out=("makedirs",)):
    """Runs the code cells of a notebook in the namespace ns (stops after the cell containing `last`)."""
    here = os.getcwd()
    os.chdir(os.path.dirname(path))
    for src in code_cells(path):
        src = "\n".join(line for line in src.split("\n") if not line.startswith("%run") and not any(x in line for x in keep_out))
        exec(compile(src, os.path.basename(path), "exec"), ns)
        if last and last in src:
            break
    os.chdir(here)


def load(name):
    ns = {}
    if name == "moore":                     # 4 bands, cubic cell, E_F = 0
        run_cells(f"{TAAS}/notebooks/weyl_4band/weyl4_engine.ipynb", ns)
        ns["mu"] = 0.0
        ns["T"] = 300.0                     # unused, fermi below is a step
        ns["fermi"] = lambda E: (E < 0) * 1.0
        a = ns["a_lat"]
        ns.update(n_occ=2, A_prim=a * np.eye(3), box=[2 * np.pi / a] * 3, ops=mm2, taas_axes=False)
    elif name == "wannier":
        run_cells(f"{TAAS}/notebooks/taas_32band/taas_engine.ipynb", ns)
        run_cells(f"{TAAS}/notebooks/taas_32band/taas_shg_terms.ipynb", ns, last="def dH_and_ddH")
        a, c = ns["a_lat"], ns["c_lat"]
        ns.update(n_occ=16, A_prim=ns["A"], box=[2 * np.pi / a, 2 * np.pi / a, 2 * np.pi / c], ops=C4v, taas_axes=True)
    else:
        raise SystemExit(f"no model called {name}")
    run_cells(f"{TAAS}/notebooks/shg_sum.ipynb", ns)

    if name == "wannier":                    # dH and ddH from taas_shg_terms.ipynb instead of finite differences
        def V_and_DV(k):
            dH, ddH = ns["dH_and_ddH"](k[None, :, 0], k[None, :, 1], k[None, :, 2])
            return dH[:, 0], ddH[:, :, 0]
        ns["V_and_DV"] = V_and_DV
    return ns


def wedge(ns, N):
    """k-points [k, 3] and weights of the half-shifted N^3 grid, reduced by the point group."""
    k1, k2, k3 = [((np.arange(N) + 0.5) / N - 0.5) * L for L in ns["box"]]
    out, weight = [], []
    for x in k1[k1 > 0]:
        for y in k2[k2 > 0]:
            if len(ns["ops"]) == 8 and y > x + 1e-12:
                continue
            w = 0.5 if len(ns["ops"]) == 8 and np.isclose(x, y) else 1.0
            for z in k3:
                out.append([x, y, z])
                weight.append(w)
    return np.array(out), np.array(weight)
