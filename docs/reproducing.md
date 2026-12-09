# Reproducing the numbers

`python3 reproduce.py` reads all of these from `data/`.

## SHG of TaAs

$\lvert\chi\rvert$ at 1.547 eV (the grid point closest to 800 nm) from `scripts/run_shg.py`. Its arguments are `MODEL N eta [n_omega]`, with `n_omega` = 200 (0.05 to 3.0 eV) or 45 (0.30 to 2.26 eV).

| `N` | $\eta$ (eV) | $zzz$, $zxx$, $xzx$ (pm/V) | file | command (in `scripts/`) |
|---|---|---|---|---|
| 256 | 0.05 | 1795, 159, 349 | `shg_taas32_N256_eta0.05.npz` | `python3 run_shg.py wannier 256 0.05` |
| 448 | 0.05 | 1795, 159, 349 | `shg_taas32_N448_eta0.05_n45.npz` | `python3 run_shg.py wannier 448 0.05 45` |
| 192 | 0.1 | 1628, 174, 349 | `shg_taas32_N192_eta0.1_n45.npz` | `python3 run_shg.py wannier 192 0.1 45` |

All three components are converged: over 0.3 to 2.26 eV, $\sigma$ at `N = 256` and `N = 448` differ by at most 0.03% ($zzz$) and 0.3% ($zxx$, $xzx$) of the largest $\lvert\sigma\rvert$.

`run_shg.py` writes `scripts/data/shg_wannier_N{N}_eta{eta}_n{n_omega}.npz`, which holds the same `sigma` as `data/shg_taas32_N{N}_eta{eta}[_n45].npz`. The big grids were run in parts: `python3 run_shg.py wannier 256 0.05 200 P n` runs part `P` (0 to `n` - 1) of `n`, and the `sigma` arrays of the parts add up to the full one.

## Shift-current formula

Patankar *et al.* write the SHG in terms of the shift current:

$$\mathrm{Re}\ \sigma_{zzz}(\omega) = -\tfrac12\sigma^{\mathrm{shift}}_{zzz}(\omega) + \sigma^{\mathrm{shift}}_{zzz}(2\omega)$$

We call the largest gap between the two sides above 0.3 eV, over the largest $\lvert\mathrm{Re}\ \sigma_{zzz}\rvert$, the miss.

| model | `N` | miss | file |
|---|---|---|---|
| Wu *et al.*, 4 bands | 80 | 0.021 | `moore_generic_relation_N80_eta0.05.npz` |
| TaAs, 32 bands | 80 | 0.646 | `taas32_relation_N80_eta0.05.npz` |
| TaAs, 32 bands | 96 | 0.652 | `taas32_relation_N96_eta0.05.npz` |

To make the `N = 80` file, in `scripts/`:

```bash
python3 shg_terms.py 80 0.05
python3 relation.py 80 0.05
```

The first line takes about 5.5 core-hours. The second prints every term and what the miss becomes without it. For the 4-band model (about 20 min):

```bash
python3 shg_terms.py 80 0.05 model=moore
python3 relation.py 80 0.05 moore_generic
```

`python3 relation.py ../data/taas32_relation_N80_eta0.05.npz` prints the same table for a stored file.

`shg_terms.py` can also be split: `python3 shg_terms.py 80 0.05 P n` for each part `P` of `n`, then `python3 shg_terms.py 80 0.05 sum n`. `python3 reproduce.py check 80 8` does this on 8 processes and compares with the stored file.
