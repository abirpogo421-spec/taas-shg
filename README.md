# Second-harmonic generation in TaAs

[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/)
[![Jupyter](https://img.shields.io/badge/made%20with-Jupyter-orange.svg)](https://jupyter.org/)
[![notebooks](https://github.com/abirpogo421-spec/taas-shg/actions/workflows/notebooks.yml/badge.svg)](https://github.com/abirpogo421-spec/taas-shg/actions/workflows/notebooks.yml)

Ongoing work by Abir Mehta and Jyesta Adhidewata on second-harmonic generation (SHG) in the Weyl semimetal TaAs. The code and the numbers below may still change.

We compute the SHG susceptibility $\chi^{(2)}_{abc}(-2\omega;\omega,\omega)$ of TaAs in a 32-band Wannier tight-binding model built from our own DFT calculation, using the second-order density matrix of Bhalla *et al.* (PRL 129, 227401). Solving for the density matrix keeps every term at second order in the field, including the three-band term in which the light couples three different bands. Patankar *et al.* (PRB 98, 165113) estimated the SHG of TaAs from the shift current with an expression that is exact only for two bands, so we also test that expression against the full result.

![Current results for TaAs](docs/images/taas_converged_results.png)

(a) $\lvert\chi\rvert$ of TaAs for $zzz$, $zxx$ and $xzx$ (`N = 256`, $\eta$ = 0.05 eV) with the $zzz$ value measured at 800 nm (thin vertical line) by Zu *et al.* (npj Comput. Mater. 8, 246). (b) $\mathrm{Re}\ \sigma_{zzz}$ of TaAs and the shift-current formula $-\tfrac12\sigma^{\rm shift}_{zzz}(\omega) + \sigma^{\rm shift}_{zzz}(2\omega)$ (`N = 80`, $\eta$ = 0.05 eV). The plots start at 0.3 eV, the lower end of the formula test; below it $\lvert\chi\rvert$ rises steeply as $\omega \to 0$. In the 4-band Weyl model of Wu *et al.* (Nat. Phys. 13, 350) the two curves of (b) lie on top of each other (`weyl4_shift_relation.ipynb`).

## Current results

- $\lvert\chi_{zzz}\rvert$ = 1795 pm/V at 1.55 eV (800 nm), with no fitted parameter. The measured value is 1654 ± 78 pm/V.
- In TaAs the largest gap between $\mathrm{Re}\ \sigma_{zzz}$ and the shift-current formula in (b) is 65% of the peak of $\mathrm{Re}\ \sigma_{zzz}$. Without the three-band term, which the formula leaves out, the gap drops to 3% (`scripts/relation.py` prints the table of terms). In the 4-band model the gap is 2%.

## Repository layout

```
taas-shg/
├── README.md
├── LICENSE
├── requirements.txt
├── environment.yml
├── reproduce.py            prints the current numbers from data/
├── model/                  the 32-band Wannier model of TaAs
│   └── dft/                Quantum ESPRESSO and Wannier90 inputs
├── notebooks/
│   ├── taas_32band/                  the 32-band Wannier model of TaAs
│   │   ├── taas_engine.ipynb         reads the model and builds H(k)
│   │   ├── taas_bands.ipynb          band structure and density of states
│   │   ├── taas_shg.ipynb            SHG from the density matrix
│   │   ├── taas_shg_terms.ipynb      SHG term by term, three-band term included
│   │   └── taas_converged_results.ipynb   the figure above, from data/
│   ├── weyl_4band/                   the 4-band Weyl model of Wu et al.
│   │   ├── weyl4_engine.ipynb        the model
│   │   └── weyl4_shift_relation.ipynb     shift-current test, from data/
│   ├── shg_sum.ipynb                 SHG sum used by the scripts for both models
│   ├── paperstyle.py                 figure style
│   └── run_all.py                    runs notebooks without Jupyter
├── scripts/                large runs and the shift-current test
├── data/                   converged runs (see data/README.md)
├── docs/                   README image and reproducing.md
└── .github/workflows/      runs the quick notebooks on every push
```

The notebooks write their own runs to `data/` and their plots to `figures/`.

## Installation

The code needs Python 3.9 or newer with NumPy, SciPy and Matplotlib, and Jupyter for the notebooks.

```bash
git clone https://github.com/abirpogo421-spec/taas-shg.git
cd taas-shg
conda env create -f environment.yml
conda activate taas-shg
```

or `pip install -r requirements.txt`. `model/taas_hr_ws.dat` is about 50 MB.

## Usage

Start with

```bash
python3 reproduce.py
```

which prints the current numbers from `data/` in a few seconds. Then open the notebooks in `notebooks/`, one folder per model. The TaAs notebooks start by running `taas_engine.ipynb`, and none needs another notebook to have run first.

`N` is the number of k-points along each axis, and the run time grows as $N^3$. `N = 8` shows the shape of the spectra, though they come out spikier and larger than the converged ones, and the notebooks are set to `N = 24` (roughly an hour each, scaled from `N = 8`). Times are for a laptop.

| notebook | makes | time on one core |
|---|---|---|
| `taas_bands.ipynb` | `taas_bands.pdf`, `taas_dos.pdf`, the chemical potential of the neutral crystal | under a minute |
| `taas_shg.ipynb` | `taas_shg_N{N}_eta{eta}.pdf`, $\lvert\chi\rvert$ at 1.55 eV | 2.5 min at `N = 8` |
| `taas_shg_terms.ipynb` | `taas_shg_terms_*.pdf`, `taas_shg_no_three_band_*.pdf`, the size of each term | 2.5 min at `N = 8` |
| `taas_converged_results.ipynb` | `taas_converged_results.pdf` | seconds |
| `weyl4_shift_relation.ipynb` | `weyl4_shift_relation.pdf` | seconds |

The converged numbers need `N = 256`, which we ran in parts on several machines with the scripts in `scripts/`. [`docs/reproducing.md`](docs/reproducing.md) has the commands.

## Data

`data/` holds the converged results behind the numbers above, as NumPy `.npz` files (described in [`data/README.md`](data/README.md)). How the Wannier model was made is in [`model/README.md`](model/README.md).

## Notation

| symbol | code | meaning |
|---|---|---|
| $\hbar\omega$ | `omega` | photon energy (eV) |
| $\eta$ | `eta` | broadening $\hbar/\tau$ (eV) |
| $\sigma_{abc}$ | `sigma` | SHG conductivity, $j_a(2\omega) = \sigma_{abc}E_b(\omega)E_c(\omega)$, in µA/V² in the plots and $e^2/\hbar$ per volt in the files |
| $\chi_{abc}$ | `chi` | SHG susceptibility $i\sigma_{abc}/(2\omega\varepsilon_0)$ (pm/V) |
| $\sigma^{\rm shift}$ | `shift_1`, `shift_2` | shift current at $\omega$ and $2\omega$ |

Energies are in eV and lengths in Å.

## License

MIT, see [`LICENSE`](LICENSE). Questions and bug reports go to the issue tracker.
