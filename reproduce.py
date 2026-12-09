"""Print the main numbers from data/, or rerun the 32-band terms and compare.

    python3 reproduce.py                  numbers from data/ (a few seconds)
    python3 reproduce.py check N [jobs]   run scripts/shg_terms.py at N on `jobs` processes and compare with
                                          data/taas32_relation_N{N}_eta0.05.npz (stored for N = 80, 96)

N = 80 is about 5.5 core-hours.
"""
import os
import subprocess
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
e, hbar, eps0 = 1.602176634e-19, 1.054571817e-34, 8.8541878128e-12
G0 = e**2 / hbar
TERMS = ["shift", "hop", "inj", "drude", "anomalous", "double_resonant", "three_band", "group"]
COMPONENTS = {"zzz": (2, 2, 2), "zxx": (2, 0, 0), "xzx": (0, 2, 0)}


def chi_pmV(omega, sigma):                       # sigma in (e^2/hbar)/V to chi in pm/V
    return 1j * G0 * sigma / (2 * omega[:, None, None, None] * e / hbar * eps0) * 1e12


def chi_line(file, at=1.547):
    z = np.load(file)
    sigma = z["sigma"] if "sigma" in z else sum(z[t] for t in TERMS)
    i = np.argmin(abs(z["omega"] - at))
    chi = chi_pmV(z["omega"], sigma)
    return f"{z['omega'][i]:.3f} eV: " + ", ".join(f"{c} {abs(chi[i][idx]):.0f}" for c, idx in COMPONENTS.items()) + " pm/V"


def relation_miss(file):                         # max |Re sigma - relation| / max |Re sigma|, zzz, above 0.3 eV
    z = np.load(file)
    sel = z["omega"] > 0.3
    total = sum(z[t] for t in TERMS)[:, 2, 2, 2].real
    rel = (-0.5 * z["shift_1"] + z["shift_2"])[:, 2, 2, 2].real
    return abs(total - rel)[sel].max() / abs(total[sel]).max()


def summary():
    r = os.path.join(HERE, "data")
    print("32-band TaAs model, |chi| at 1.547 eV")
    print("  eta = 0.05 eV, N = 256:", chi_line(f"{r}/shg_taas32_N256_eta0.05.npz"))
    print("  eta = 0.05 eV, N = 448:", chi_line(f"{r}/shg_taas32_N448_eta0.05_n45.npz"))
    print("  eta = 0.1 eV,  N = 192:", chi_line(f"{r}/shg_taas32_N192_eta0.1_n45.npz"))
    z = np.load(f"{r}/shg_taas32_N256_eta0.05.npz")
    s = abs(G0 * z["sigma"][:, 2, 2, 2]) * 1e6
    sel = z["omega"] > 0.5
    print(f"  |sigma_zzz| peaks at {z['omega'][sel][np.argmax(s[sel])]:.3f} eV ({s[sel].max():.0f} uA/V^2), N = 256, eta = 0.05 eV")
    print("Shift-current relation Re sigma(w) = -1/2 sigma_shift(w) + sigma_shift(2w), zzz, largest miss over the largest Re sigma:")
    for name, label in [("taas32_relation_N80_eta0.05", "32 bands, N = 80"), ("taas32_relation_N96_eta0.05", "32 bands, N = 96"),
                        ("moore_generic_relation_N80_eta0.05", "Moore 4 bands, N = 80")]:
        print(f"  {label:24s} {relation_miss(f'{r}/{name}.npz'):.3f}")
    print("Table of terms: python3 scripts/relation.py data/<file>.npz")


def check(N, jobs):
    shg = os.path.join(HERE, "scripts")
    runs = [subprocess.Popen([sys.executable, "shg_terms.py", str(N), "0.05", str(p), str(jobs)], cwd=shg) for p in range(jobs)]
    if any(run.wait() for run in runs):
        raise SystemExit("a part failed")
    if jobs > 1:
        subprocess.run([sys.executable, "shg_terms.py", str(N), "0.05", "sum", str(jobs)], cwd=shg, check=True)
    new = f"{shg}/data/taas32_relation_N{N}_eta0.05.npz"
    print("this run:", chi_line(new), f"; relation miss {relation_miss(new):.3f}")
    stored = f"{HERE}/data/taas32_relation_N{N}_eta0.05.npz"
    if os.path.exists(stored):
        a, b = np.load(new), np.load(stored)
        diff = max(abs(a[k] - b[k]).max() / abs(b[k]).max() for k in b.files if k != "omega" and abs(b[k]).max() > 0)
        print(f"stored: {chi_line(stored)}; largest relative difference over all terms {diff:.1e}")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        summary()
    elif sys.argv[1] == "check":
        check(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else os.cpu_count())
    else:
        raise SystemExit(__doc__)
