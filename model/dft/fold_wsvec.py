# Folds taas_wsvec.dat into taas_hr.dat: each hopping H_mn(R) / w_R is split equally over its N_T shifted vectors R + T
# (Wannier90 use_ws_distance), giving taas_hr_ws.dat in the same format with all weights 1.
import numpy as np

f = open("taas_hr.dat"); f.readline(); n = int(f.readline()); nR = int(f.readline())
w = []
while len(w) < nR:
    w += [int(x) for x in f.readline().split()]
lines = np.loadtxt(f).reshape(nR, n, n, 7)      # [R, n, m, column], m fastest
f.close()

index = {tuple(r): i for i, r in enumerate(lines[:, 0, 0, :3].astype(int))}
hop = {}                                        # (R1, R2, R3) -> 32 x 32 matrix H[m, n]
ws = open("taas_wsvec.dat"); ws.readline()
for line in ws:
    R1, R2, R3, m, n_ = map(int, line.split())
    N_T = int(ws.readline())
    shifts = [list(map(int, ws.readline().split())) for t in range(N_T)]
    iR = index[(R1, R2, R3)]
    value = (lines[iR, n_ - 1, m - 1, 5] + 1j * lines[iR, n_ - 1, m - 1, 6]) / w[iR] / N_T
    for T in shifts:
        key = (R1 + T[0], R2 + T[1], R3 + T[2])
        hop.setdefault(key, np.zeros((n, n), complex))[m - 1, n_ - 1] += value

keys = sorted(hop)
with open("taas_hr_ws.dat", "w") as out:
    out.write(" taas_hr.dat with taas_wsvec.dat folded in (fold_wsvec.py); weights all 1\n")
    out.write(f"{n:12d}\n{len(keys):12d}\n")
    for i in range(0, len(keys), 15):
        out.write("".join(f"{1:5d}" for _ in keys[i:i + 15]) + "\n")
    for key in keys:
        H = hop[key]
        for b in range(n):
            for a in range(n):
                out.write(f"{key[0]:5d}{key[1]:5d}{key[2]:5d}{a + 1:5d}{b + 1:5d}{H[a, b].real:16.10f}{H[a, b].imag:16.10f}\n")
print(f"{nR} vectors in, {len(keys)} out; sum of 1/w_R = {(1 / np.array(w)).sum():.1f}")
