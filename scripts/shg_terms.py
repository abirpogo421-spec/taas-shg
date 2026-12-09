"""SHG term by term and the shift current at w and 2w, on the half-shifted N^3 grid (symmetry wedge).

python3 shg_terms.py N eta [part n_parts] [model=NAME]
python3 shg_terms.py N eta sum n_parts [model=NAME]      adds the parts
    NAME   wannier (default) or moore

Writes data/taas32_relation_N{N}_eta{eta}.npz (moore: data/moore_generic_relation_...), read by relation.py.
The terms come from table() in ../notebooks/taas_32band/taas_shg_terms.ipynb and add up to the full SHG.
The shift current is Eq. (109) of Mitscherling, Avdoshkin and Moore, PRB 112, 085104.
"""
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import models

model = ([a.split("=")[1] for a in sys.argv[1:] if a.startswith("model=")] + ["wannier"])[0]
args = [a for a in sys.argv[1:] if not a.startswith("model=")]
prefix = {"wannier": "taas32", "moore": "moore_generic"}.get(model, model)
N, eta = int(args[0]), float(args[1])
out_dir = os.path.join(HERE, "data")
names = ["shift", "hop", "inj", "drude", "anomalous", "double_resonant", "three_band", "group", "shift_res", "shift_disp", "shift_1", "shift_2", "shift_1_all", "shift_2_all"]

if len(args) > 2 and args[2] == "sum":
    n_parts = int(args[3])
    parts = [np.load(f"{out_dir}/{prefix}_relation_N{N}_eta{eta}_part{p}of{n_parts}.npz") for p in range(n_parts)]
    np.savez(f"{out_dir}/{prefix}_relation_N{N}_eta{eta}.npz", omega=parts[0]["omega"], **{n: sum(p[n] for p in parts) for n in names})
    sys.exit()
part, n_parts = (int(args[2]), int(args[3])) if len(args) > 3 else (0, 1)

ns = models.load(model)
if "groups" not in ns:                                    # moore: same grouping rule as the 32-band engine
    def groups(E, tol=2e-3):
        new_group = np.diff(E, axis=-1, prepend=-np.inf) >= tol
        group = np.cumsum(new_group, axis=-1)
        return (group[..., :, None] == group[..., None, :]).astype(float)
    ns["groups"] = groups
ns.setdefault("k_B", 8.617333262e-5)
src = [c for c in models.code_cells(f"{models.TAAS}/notebooks/taas_32band/taas_shg_terms.ipynb") if "def table(" in c][0]
exec(compile(src[src.index("def geometry("):], "taas_shg_terms.ipynb", "exec"), ns)
omega = np.linspace(0.05, 3.0, 200)
ns["omega"], ns["eta"] = omega, eta
table, geometry, groups, H, fermi = ns["table"], ns["geometry"], ns["groups"], ns["H"], ns["fermi"]


def extra(E, v_b, w_b, other):
    """Resonant and dispersive parts of the shift term, and the shift current at w and 2w, without (keys shift_1,
    shift_2) and with (shift_1_all, shift_2_all) the pairs inside a group."""
    out = split(E, v_b, w_b, other)
    all_pairs = (np.abs(E[:, :, :, None] - E[:, :, None, :]) > 1e-6).astype(float)
    for tag, pairs in [("", other), ("_all", all_pairs)]:
        w_mn, inv_w, v_n, dw_mn, J, Q_mn, C_mn, dv = geometry(E, v_b, w_b, pairs)
        F_mn = (fermi(E)[:, :, :, None] - fermi(E)[:, :, None, :]) * pairs
        W = omega[:, None, None, None, None]
        delta_1 = pairs * (eta / np.pi) / ((W - w_mn)**2 + eta**2)
        delta_2 = pairs * (eta / np.pi) / ((2 * W - w_mn)**2 + eta**2)
        absorb = F_mn * (F_mn < 0)
        C_nm = np.einsum('ijmnabc -> ijnmabc', C_mn)
        X_sc = 1j * np.pi * np.einsum('ijmn, ijmnabc -> ijmnabc', absorb, np.einsum('ijmnacb -> ijmnabc', C_nm) - C_mn)
        out["shift_1" + tag] = np.einsum('wijmn, ijmnabc -> wabc', delta_1, X_sc, optimize=True)
        out["shift_2" + tag] = np.einsum('wijmn, ijmnabc -> wabc', delta_2, X_sc, optimize=True)
    return out


def split(E, v_b, w_b, other):
    w_mn, inv_w, v_n, dw_mn, J, Q_mn, C_mn, dv = geometry(E, v_b, w_b, other)
    F_mn = (fermi(E)[:, :, :, None] - fermi(E)[:, :, None, :]) * other
    X_shift = -np.einsum('ijmn, ijmnbac -> ijmnabc', w_mn * F_mn, C_mn)
    W = omega[:, None, None, None, None]
    x_1, x_2 = W - w_mn, 2 * W - w_mn
    delta_1 = other * (eta / np.pi) / (x_1**2 + eta**2)
    delta_2 = other * (eta / np.pi) / (x_2**2 + eta**2)
    return {"shift_res": np.einsum('wijmn, ijmnabc -> wabc', 1j * np.pi / W * (delta_1 - delta_2), X_shift, optimize=True),
            "shift_disp": np.einsum('wijmn, ijmnabc -> wabc', -other / W * (x_1 / (x_1**2 + eta**2) - x_2 / (x_2**2 + eta**2)), X_shift, optimize=True)}


k, weight = models.wedge(ns, N)
k, weight = k[part::n_parts], weight[part::n_parts]
chunk = 16
print(f"N = {N}, eta = {eta}, {len(k)} wedge points in this part", flush=True)
S = {name: np.zeros((len(omega), 3, 3, 3), dtype=complex) for name in names}
t0 = time.time()
for start in range(0, len(k), chunk):
    kk, ww = k[start:start + chunk], weight[start:start + chunk]
    if "dH_and_ddH" in ns:                                    # wannier: dH, ddH from the hoppings
        k_x, k_y, k_z = kk[:, 0][None], kk[:, 1][None], kk[:, 2][None]          # shape [1, j]
        E, V = np.linalg.eigh(H(k_x, k_y, k_z))
        dH, ddH = ns["dH_and_ddH"](k_x, k_y, k_z)
        v_b = np.einsum('ijkm, aijkl, ijln -> aijmn', V.conj(), dH, V, optimize=True)
        w_b = np.einsum('ijkm, abijkl, ijln -> abijmn', V.conj(), ddH, V, optimize=True)
    else:                                                     # moore: finite differences (band_basis in ../notebooks/shg_sum.ipynb)
        E, v_b, w_b = ns["band_basis"](kk)
        E, v_b, w_b = E[None], v_b[:, None], w_b[:, :, None]
    for j in range(len(kk)):
        Ej, vj, wj = E[:, j:j + 1], v_b[:, :, j:j + 1], w_b[:, :, :, j:j + 1]
        same = groups(Ej)
        all_pairs = (np.abs(Ej[:, :, :, None] - Ej[:, :, None, :]) > 1e-6).astype(float)
        kept = table(Ej, vj, wj, 1 - same)
        for name in kept:
            S[name] += ww[j] * kept[name]
        if same.sum(axis=-1).max() > 1:                       # group term, only where a group exists
            full = table(Ej, vj, wj, all_pairs)
            for name in kept:
                S["group"] += ww[j] * (full[name] - kept[name])
        for name, x in extra(Ej, vj, wj, 1 - same).items():
            S[name] += ww[j] * x
    if (start // chunk) % 20 == 0:
        print(f"  {start + len(kk)} of {len(k)} points, {time.time() - t0:.0f} s", flush=True)

d3k = np.prod(ns["box"]) / N**3 / (2 * np.pi)**3
result = {}
for name in names:
    s = sum(np.einsum('ad, be, cf, wdef -> wabc', g, g, g, S[name]) for g in ns["ops"])
    sign = 1 if name.startswith(("shift_1", "shift_2")) else -1        # -1: prefactor of the SHG terms; MAM Eq. 109 carries its own
    result[name] = sign * (s + s.transpose(0, 1, 3, 2)) / 2 * d3k
tag = f"N{N}_eta{eta}" + (f"_part{part}of{n_parts}" if n_parts > 1 else "")
os.makedirs(out_dir, exist_ok=True)
np.savez(f"{out_dir}/{prefix}_relation_{tag}.npz", omega=omega, **result)
print(f"total {time.time() - t0:.0f} s, {(time.time() - t0) / len(k):.2f} s per wedge point")
