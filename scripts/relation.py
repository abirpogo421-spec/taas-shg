"""Table of the SHG terms and the shift-current test, from one output of shg_terms.py.

python3 relation.py N eta [PREFIX]   reads data/{PREFIX}_relation_N{N}_eta{eta}.npz (PREFIX: taas32 or moore_generic)
python3 relation.py FILE.npz         reads any saved output, e.g. ../data/taas32_relation_N80_eta0.05.npz

relation = -1/2 sigma_shift(w) + sigma_shift(2w). For each term: its size, the miss without it ('drop it')
and the miss of the term alone ('only it'), all over the largest |Re sigma| above 0.3 eV.
"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if sys.argv[1].endswith(".npz"):
    z, save = np.load(sys.argv[1]), False
else:
    N, eta = sys.argv[1], sys.argv[2]
    prefix = sys.argv[3] if len(sys.argv) > 3 else "taas32"
    z, save = np.load(f"{HERE}/data/{prefix}_relation_N{N}_eta{eta}.npz"), True
omega = z["omega"]
terms = ["shift", "hop", "inj", "drude", "anomalous", "double_resonant", "three_band", "group"]
fermi_surface = ["drude", "anomalous", "double_resonant"]
G0 = 1.602176634e-19**2 / 1.054571817e-34 * 1e6           # (e^2/hbar)/V to uA/V^2
sel = omega > 0.3
i0, i1 = np.argmin(abs(omega - 0.75)), np.argmin(abs(omega - 1.547))

out = {}
for label, (a, b, c) in [("zzz", (2, 2, 2)), ("zxx", (2, 0, 0)), ("xzx", (0, 2, 0))]:
    T = {t: z[t][:, a, b, c].real for t in terms}
    total = sum(T.values())
    rel = (-0.5 * z["shift_1"] + z["shift_2"])[:, a, b, c].real
    rel_all = (-0.5 * z["shift_1_all"] + z["shift_2_all"])[:, a, b, c].real
    scale = abs(total[sel]).max()
    dist = lambda x: abs(x - rel)[sel].max() / scale
    print(f"\n{label}: max |Re sigma^shg| = {G0 * scale:.1f} uA/V^2 (w > 0.3 eV); Re shg, relation at 0.75 eV: {G0 * total[i0]:.2f}, {G0 * rel[i0]:.2f}; "
          f"at 1.547 eV: {G0 * total[i1]:.2f}, {G0 * rel[i1]:.2f} uA/V^2")
    print(f"  max|Re shg - relation| / max|Re shg| = {dist(total):.3f}   (all-pairs shift current: {abs(total - rel_all)[sel].max() / scale:.3f})")
    print(f"  shift_res - relation: {dist(z['shift_res'][:, a, b, c].real):.3f};  Re shift_disp size {abs(z['shift_disp'][sel, a, b, c].real).max() / scale:.3f}")
    print(f"  {'term':16s} {'size':>7s} {'drop it':>8s} {'only it':>8s}")
    for t in terms + ["fermi_surface"]:
        x = sum(T[s] for s in fermi_surface) if t == "fermi_surface" else T[t]
        print(f"  {t:16s} {abs(x[sel]).max() / scale:7.3f} {dist(total - x):8.3f} {dist(x):8.3f}")
    out.update({f"{label}_total": total, f"{label}_relation": rel, **{f"{label}_{t}": T[t] for t in terms},
                f"{label}_shift_res": z["shift_res"][:, a, b, c].real})
if save:
    np.savez(f"{HERE}/data/analysis_{prefix}_N{N}_eta{eta}.npz", omega=omega, **out)
