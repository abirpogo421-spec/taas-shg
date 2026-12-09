"""SHG of one model on the half-shifted N^3 grid, summed over the symmetry wedge.

python3 run_shg.py MODEL N eta [n_omega] [part n_parts]
    MODEL     wannier or moore (models.py)
    n_omega   200 photon energies from 0.05 to 3.0 eV (default), or 45: every third one from 0.30 to 2.26 eV
    part      run only every n_parts-th k-point, starting at part; add the sigma of all parts afterwards

Writes data/shg_MODEL_N{N}_eta{eta}_n{n_omega}[_part{p}of{n}].npz, sigma in (e^2/hbar)/V.
"""
import os
import sys
import time
import numpy as np
import models

HERE = os.path.dirname(os.path.abspath(__file__))
args = sys.argv[1:]
name, N, eta = args[0], int(args[1]), float(args[2])
n_omega = int(args[3]) if len(args) > 3 else 200
part, n_parts = (int(args[4]), int(args[5])) if len(args) > 5 else (0, 1)

ns = models.load(name)
omega = np.linspace(0.05, 3.0, 200)
if n_omega == 45:
    omega = omega[(omega > 0.29) & (omega < 2.26)][::3]
elif n_omega != 200:
    omega = np.linspace(0.05, 3.0, n_omega)
ns["omega"], ns["eta"] = omega, eta

k, weight = models.wedge(ns, N)
ops = ns["ops"]
k, weight = k[part::n_parts], weight[part::n_parts]
n_band = ns["H_at"](k[:1]).shape[-1]
chunk = max(1, int(6e7 / (len(omega) * n_band**2 * 9 * 16)))          # k-points per call, keeps the largest array near 60 MB
print(f"{name}: {n_band} bands, N = {N}, eta = {eta} eV, {len(omega)} photon energies, {len(k)} k-points, {chunk} per call", flush=True)

S = np.zeros((len(omega), 3, 3, 3), dtype=complex)
t0 = time.time()
done = 0
for w in (1.0, 0.5):
    kw = k[weight == w]
    for start in range(0, len(kw), chunk):
        S += w * ns["S_sum"](*ns["band_basis"](kw[start:start + chunk]))
        done += len(kw[start:start + chunk])
        if (start // chunk) % max(1, len(kw) // chunk // 10) == 0:
            print(f"  {done} of {len(k)} points, {time.time() - t0:.0f} s", flush=True)
S = sum(np.einsum('ad, be, cf, wdef -> wabc', g, g, g, S) for g in ops)
d3k = np.prod(ns["box"]) / N**3 / (2 * np.pi)**3
sigma = -(S + S.transpose(0, 1, 3, 2)) / 2 * d3k
tag = f"{name}_N{N}_eta{eta}_n{len(omega)}" + (f"_part{part}of{n_parts}" if n_parts > 1 else "")
os.makedirs(f"{HERE}/data", exist_ok=True)
np.savez(f"{HERE}/data/shg_{tag}.npz", omega=omega, sigma=sigma)
print(f"total {time.time() - t0:.0f} s, {(time.time() - t0) / len(k) * 1e3:.2f} ms per k-point")

if n_parts == 1:
    chi = ns["chi_pmV"](omega, sigma)
    i = np.argmin(abs(omega - 1.547))
    s_zzz = abs(ns["G0"] * sigma[:, 2, 2, 2]) * 1e6
    w0, height, left, right = ns["peak"](omega, s_zzz)
    print(f"|chi|({omega[i]:.3f} eV): zzz {abs(chi[i, 2, 2, 2]):.1f}, zxx {abs(chi[i, 2, 0, 0]):.1f}, zyy {abs(chi[i, 2, 1, 1]):.1f}, xzx {abs(chi[i, 0, 2, 0]):.1f}, yzy {abs(chi[i, 1, 2, 1]):.1f} pm/V")
    print(f"|sigma_zzz| peak above 0.5 eV: {height:.1f} uA/V^2 at {w0:.3f} eV, half maximum from {left:.3f} to {right:.3f} eV, FWHM {right - left:.3f} eV")
