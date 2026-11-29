# Source code

Transfer-matrix solver for one-dimensional space–time modulated photonic crystals, with Fibonacci-type quasiperiodic supercells.

## Quick start

From the repository root:

```bash
pip install -r requirements.txt
```

```bash
cd src
```

```bash
jupyter notebook space_time_crystal.ipynb
```

Run the notebook from inside `src/`, because it imports the local `lib` package (`from lib.transfer import *`, …).

## Layout

| Path | Contents |
|---|---|
| [`space_time_crystal.ipynb`](space_time_crystal.ipynb) | **Main notebook**, with every figure in the report and talk: periodic crystal → complex frequency plane (EP) → time modulation → rotated frame → Fibonacci tilings (original / copy / ABBA) → gap maps |
| `lib/layers.py` | Fibonacci words (`fib_string`), layer stacks for original and copy tilings (`build_layers`, `build_layers_copy`), unit-cell monodromy |
| `lib/utils.py` | Layer coefficients $A, B, D$ for the Galilean, temporal and rotated frames (`get_AMatrix*`), propagation matrices |
| `lib/transfer.py` | Boundary (`M_region*`) and propagation (`M_propagation*`) matrices, unit-cell transfer matrices for every frame, ABBA tiling (`mapped_string_ABBA`, `build_layers_ABBA`, `T_supercell_ABBA`, `kappa_and_mask_ABBA`) |
| `lib/dispersion.py` | Layer eigenvalues, Bloch wavevector $\kappa(\omega)$ / Bloch frequency $\Omega(\kappa)$ from the transfer matrix, for the original and copy tilings (`kappa_and_mask`, `kappa_and_mask_copy`) |
| `lib/only_gap.py` | Band-gap extraction and gap-map plots across Fibonacci orders |
| `lib/plotting.py` | Plotting helpers: homogeneous eigenvalues, κ against modulation speed, Fibonacci comparison plots |
| `lib/_legacy.py` | Earlier single-file version of the functions, kept so old cells still run |
| `archive/` | Earlier exploratory notebooks and scripts: the self-contained original notebook, a velocity sweep, and a SymPy attempt to simplify the transfer matrix symbolically |

## Minimal example

```python
import numpy as np
from lib.dispersion import bloch_kappa
from lib.transfer import kappa_and_mask_ABBA

# two-layer crystal: (eps, mu, width) = (1, 1, 0.5) and (2, 1, 0.5), modulation speed v = 0.4
kappa = bloch_kappa(1.0, 1, 1, 2, 1, 0.5, 0.5, 0.4)

# ABBA Fibonacci supercell of order 3 over a frequency grid
omegas = np.linspace(0.01, 3, 400)
kappas, P = kappa_and_mask_ABBA(3, omegas, 1, 1, 0.5, 2, 1, 0.5, 0.4)   # Bloch κ for both branches, supercell length P
```
