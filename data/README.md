# Data

The converged runs behind the numbers in the main README. Every file has `omega`, the photon energies in eV, and arrays indexed `[omega, a, b, c]` with $x, y, z$ = 0, 1, 2, in units of $e^2/\hbar$ per volt.

`shg_taas32_*.npz`: $\sigma_{abc}$ of the 32-band model (`sigma`), from `scripts/run_shg.py`. Files ending in `_n45` have 45 photon energies from 0.30 to 2.26 eV, the other 200 from 0.05 to 3.0 eV.

`*_relation_*.npz`: output of `scripts/shg_terms.py`, for the 32-band model (`taas32`) and the 4-band model (`moore_generic`). Keys:

| key | content |
|---|---|
| `shift`, `hop`, `inj`, `drude`, `anomalous`, `double_resonant` | terms of Table I of Bhalla *et al.*: shift, higher-order pole, injection, Drude, anomalous and double-resonant |
| `three_band` | three-band term |
| `group` | the part from pairs of bands closer than 2 meV, which the other terms leave out |
| `shift_res`, `shift_disp` | resonant and dispersive parts of `shift` |
| `shift_1`, `shift_2` | shift current at $\omega$ and $2\omega$ |
| `shift_1_all`, `shift_2_all` | the same with all band pairs |

The eight terms from `shift` to `group` add up to $\sigma_{abc}$.

The notebooks also write their own smaller runs here (for example `taas_shg_N24_n200_eta0.05_T300.npz`). Those are not tracked by git.
