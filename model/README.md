# The 32-band model

`taas_hr_ws.dat` has the hoppings $H_{mn}(\mathbf R)$ in Wannier90's `_hr.dat` format, and `taas_centres.xyz` the centres of the 32 Wannier functions (Ta $d$ and As $p$ with spin).

The DFT run uses Quantum ESPRESSO 7.6 (PBE, spin-orbit coupling, the measured lattice constants $a$ = 3.437 Å and $c$ = 11.656 Å) and Wannier90 3.1. It needs the PseudoDojo pseudopotentials `Ta-sp_r.upf` and `As-d_r.upf` in `model/pseudo/`, which are not included here (see pseudo-dojo.org).

`dft/` has the inputs and our `run.sh`. `run.sh` fills `taas.win.template` with the Fermi energy of the SCF run. For `taas_hr_ws.dat`, Wannier90 was rerun with `taas_ws.win`, which writes the Wigner-Seitz shifts of each hopping to `taas_wsvec.dat`, and `fold_wsvec.py` folds those shifts into the hoppings so the file can be read with all weights 1.
