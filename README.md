<div align="center">

# Space-Time Quasicrystals

**Band gaps, exceptional points and Fibonacci order in space–time modulated photonic media**

[![UROP](https://img.shields.io/badge/Imperial-UROP%202025-003E74?style=flat-square)](https://www.imperial.ac.uk/urop/)
[![Talk](https://img.shields.io/badge/slides-PDF-b31b1b?style=flat-square)](presentations/final-talk/space-time-quasicrystals-talk.pdf)
[![3MT](https://img.shields.io/badge/3MT-PDF-b31b1b?style=flat-square)](presentations/3mt/space-time-quasicrystals-3mt.pdf)
[![Notes](https://img.shields.io/badge/notes-PDF-b31b1b?style=flat-square)](notes/space-time-quasicrystal-notes.pdf)
[![Notebook](https://img.shields.io/badge/code-Jupyter-F37626?style=flat-square&logo=jupyter&logoColor=white)](src/space_time_crystal.ipynb)
[![Code: MIT](https://img.shields.io/badge/code-MIT-yellow?style=flat-square)](LICENSE)
[![Content: CC BY 4.0](https://img.shields.io/badge/content-CC%20BY%204.0-lightgrey?style=flat-square)](LICENSE-CC-BY-4.0.md)

<img src="figures/frames/galilean_schematic.png" width="85%" alt="A space-time crystal modulated along z - vt (left) becomes a static stratified medium in the Galilean co-moving frame z' = z - vt (right)" />

</div>

Undergraduate Research Opportunities Programme (UROP) project, **Imperial College London, Jun – Sep 2025**, supervised by **Dr T. V. Raziman**.

---

## Overview

Ordinary photonic crystals are static: they shape light only in **space**. If the permittivity and permeability are instead modulated as a travelling wave, $\varepsilon(z - vt)$ and $\mu(z - vt)$, time invariance is broken. The medium then becomes **non-reciprocal**, it **mixes frequencies**, and it has both **frequency gaps** and **momentum gaps**.

This project studies what happens when that space–time modulation is also **quasiperiodic**, following Fibonacci order instead of a simple period. Its three questions:

1. How do band gaps behave in subluminal ($v < c$) and superluminal ($v > c$) space–time crystals, and do they depend on the reference frame?
2. Where do **exceptional points (EPs)** form, at which two Floquet modes coalesce?
3. How does the band-gap hierarchy develop as we move from periodic approximants towards a true **space–time quasicrystal**?

## Method

```
Maxwell ──► non-dimensionalise ──► change frame ──► layer modes ──► transfer matrix ──► κ(ω)

frames:  Galilean   z' = z − vt          modulation static in space
         temporal   t' = t − z/v         modulation static in time
         rotated    (z,t) → (α,β)        tan θ = v
```

- In each frame the modulated medium becomes **stratified**, so each homogeneous layer has closed-form eigenmodes with exponents $\lambda_{1,2}$.
- Boundary matrices $M_{B}$ and propagation matrices $M_{P}$ multiply into a unit-cell transfer matrix $M_{\text{total}}$. Its Floquet multipliers give the dispersion relation $\kappa(\omega)$.
- In all three frames the boundary matrices have the same form, so one transfer-matrix pipeline serves all of them. With matched impedances, $Z_1 = Z_2$, the interfaces do not reflect.
- Quasiperiodic structures are built from **periodic approximants**: Fibonacci words $S_{n+2} = S_{n+1} + S_n$ used as supercells. We compare three constructions: the *original*, a *copy* (mirror-symmetrised) version, and a new **ABBA** construction.

## Key results

### 1. Frequency gaps and momentum gaps

| Subluminal, $v = 0.4c$: frequency gaps | Superluminal, $v = 1.6c$: momentum gaps |
|:---:|:---:|
| <img src="figures/periodic/dispersion_v0.4.png" alt="Dispersion at v = 0.4c" /> | <img src="figures/periodic/dispersion_v1.6.png" alt="Dispersion at v = 1.6c" /> |

When the modulation is slower than light, the folded dispersion opens ordinary **frequency gaps**. When it is faster than light, real $\kappa$ disappears over whole intervals at fixed $\omega$, and **momentum gaps** open.

### 2. Frame independence

| Moving frame ($v = 1.6c$) | Lab frame ($v = 1.6c$) |
|:---:|:---:|
| <img src="figures/frames/temporal_v1.6_moving.png" alt="Moving frame dispersion" /> | <img src="figures/frames/temporal_v1.6_lab.png" alt="Lab frame dispersion" /> |

Doppler coupling tilts the dispersion in the moving frame and makes it non-reciprocal. Moving to the lab frame makes it symmetric again. Overlaying the **spatial, temporal and rotated** methods in the first band gap gives the same gaps, so they are properties of the modulation, not of the frame:

<p align="center">
  <img src="figures/frames/overlay_three_frames_v0.4.png" width="48%" alt="Overlay of three methods, v = 0.4c" />
  <img src="figures/frames/overlay_three_frames_v1.6.png" width="48%" alt="Overlay of three methods, v = 1.6c" />
</p>

### 3. Exceptional points

<p align="center">
  <img src="figures/ep/mode_condition_1d.png" width="34%" alt="V-shaped dip signalling EP formation" />
  <img src="figures/ep/complex_frequency_plane_zoom.png" width="62%" alt="Mode condition in the complex frequency plane" />
</p>

Continuing $\omega$ into the complex plane, the contour where $\min_i \big|\, |\lambda_i(\omega)| - 1 \,\big| = 0$ forms an ellipse. At its tips two Floquet multipliers coalesce: the real band edge breaks into the complex plane at a branch point, which is an **exceptional point**. The system is extremely sensitive near an EP, which is why EPs are interesting for sensing and non-reciprocal devices.

### 4. From Fibonacci to ABBA

| Original Fibonacci | Copy Fibonacci | **ABBA** (this work) |
|:---:|:---:|:---:|
| <img src="figures/fibonacci/original_kP_omegaP_v0.4_zoom.png" alt="Original Fibonacci approximants" /> | <img src="figures/fibonacci/copy_kP_omegaP_v0.4_zoom.png" alt="Copy Fibonacci approximants" /> | <img src="figures/fibonacci/abba_kP_omegaP_v0.4_zoom.png" alt="ABBA Fibonacci approximants" /> |
| Gaps "move" with order $n$, an artefact of the tiling | Bragg plane centred, but $\Delta N_n = \pm 1$ makes odd and even orders behave differently | $\Delta N_n = 0$ for every $n$: Bragg plane always centred, faster convergence |

With the **ABBA** construction the gap shrinks steadily as the Fibonacci order grows, and should reach measure zero at a critical point. Projecting all gaps onto the frequency axis shows that gaps multiply and spread across the whole spectrum as $n$ grows:

<p align="center">
  <img src="figures/fibonacci/abba_gap_map.png" width="60%" alt="ABBA Fibonacci band-gap map at v = 0.1" />
</p>

All 40 figures are in [`figures/`](figures/), grouped into `periodic/`, `frames/`, `ep/` and `fibonacci/`. They include κ against modulation speed with sonic lines, the rotated-frame dispersion, reduced- vs extended-zone views for every tiling, and allowed bands against $v$.

## Code

The transfer-matrix solver is in [`src/lib/`](src/lib/). Every figure is reproduced in one notebook, [`src/space_time_crystal.ipynb`](src/space_time_crystal.ipynb).

```bash
pip install -r requirements.txt
```

```bash
cd src
```

```bash
jupyter notebook space_time_crystal.ipynb
```

```python
import numpy as np
from lib.transfer import kappa_and_mask_ABBA

omegas = np.linspace(0.01, 3, 400)
# ABBA supercell of order 3; layers (eps, mu, L) = (1, 1, 0.5) and (2, 1, 0.5); modulation speed v = 0.4
kappas, P = kappa_and_mask_ABBA(3, omegas, 1, 1, 0.5, 2, 1, 0.5, 0.4)
```

See [`src/README.md`](src/README.md) for a module-by-module guide.

## Roadmap

- [x] Transfer-matrix dispersion for space–time periodic crystals (Galilean, temporal, rotated frames)
- [x] Frequency and momentum gaps; frame independence of the band gaps
- [x] First exceptional points found in the complex frequency plane
- [x] Fibonacci periodic approximants; ABBA construction
- [x] Simulation code and notebook released in [`src/`](src/)
- [ ] Stabilise the interface matrices near the sonic points ($v \to$ layer wave speed), where they become ill-conditioned
- [ ] Map the full gap hierarchy against Fibonacci order
- [ ] Derive EP conditions (eigenvalue **and** eigenvector coalescence) for every system, and find an efficient way to locate *all* EPs

## Repository structure

```
.
├── README.md
├── LICENSE                    # MIT (code)
├── LICENSE-CC-BY-4.0.md       # CC BY 4.0 (notes, slides, figures)
├── requirements.txt
├── src/
│   ├── space_time_crystal.ipynb   # main notebook: all figures
│   ├── lib/                       # transfer-matrix solver (layers, transfer, dispersion, gaps, plotting)
│   └── archive/                   # earlier exploratory notebooks and scripts
├── notes/
│   └── space-time-quasicrystal-notes.pdf   # 31-page derivation write-up
├── figures/
│   ├── periodic/   frames/   ep/   fibonacci/
└── presentations/
    ├── final-talk/   # 32-slide talk (PDF + PPTX) and speaker notes
    └── 3mt/          # 3-minute-talk slides and script
```

## References & reading list

Papers I read week by week during the project. The PDFs are not redistributed here.

**Background: space-time and time-varying media**
- Y. Sharabi, A. Dikopoltsev, E. Lustig, Y. Lumer and M. Segev. *Spatiotemporal photonic crystals.* **Optica** 9(6):585, 2022.
- N. Chamanara, S. Taravati, Z.-L. Deck-Léger and C. Caloz. *Optical isolation based on space-time engineered asymmetric photonic band gaps.* **Phys. Rev. B** 96:155409, 2017.
- E. Galiffi, R. Tirole, S. Yin, H. Li, S. Vezzoli, P. A. Huidobro, M. G. Silveirinha, R. Sapienza, A. Alù and J. B. Pendry. *Photonics of time-varying media.* **Advanced Photonics** 4(1):014002, 2022.
- J. Zhang, W. Donaldson and G. P. Agrawal. *Conservation law for electromagnetic fields in a space-time-varying medium and its implications.* **Phys. Rev. A** 110:043526, 2024.
- A. C. Araújo, S. Azevedo, C. H. Costa, G. M. Viswanathan and C. G. Bezerra. *Optical properties of 1D-photonic time quasicrystals.* Preprint.

**Moving modulations and luminal effects**
- E. Galiffi, P. A. Huidobro and J. B. Pendry. *Broadband nonreciprocal amplification in luminal metamaterials.* **Phys. Rev. Lett.** 123:206101, 2019.
- Z.-L. Deck-Léger, N. Chamanara, M. Skorobogatiy, M. G. Silveirinha and C. Caloz. *Uniform-velocity spacetime crystals.* **Advanced Photonics** 1(5):056002, 2019.
- A. Bahrami, K. De Kinder, Z. Li and C. Caloz. *Space-time wedges.* **Nanophotonics**, 2025. doi:10.1515/nanoph-2024-0526

**Elastic analogues**
- G. Trainiti and M. Ruzzene. *Non-reciprocal elastic wave propagation in spatiotemporal periodic structures.* **New J. Phys.** 18:083047, 2016.
- Y. Ye, C. Liu, A. Marzani, E. Riva, A. Palermo and X. Wang. *Nonreciprocal scattering of elastic waves at time interfaces induced by spatiotemporal modulation.* arXiv:2504.19385, 2025.

**Quasiperiodic approximants**
- B. Davies and L. Morini. *Super band gaps and periodic approximants of generalised Fibonacci tilings.* **Proc. R. Soc. A**, 2024.

## Acknowledgements

I thank **Dr T. V. Raziman** for supervising this project and the **Imperial College London UROP** scheme for supporting it.

## Author

**Yanbo Huang**: BSc Mathematics, Imperial College London · M.S. Computer Science, NYU Courant · [GitHub](https://github.com/YanboHuang23)

## License

- **Code** (`src/`): [MIT License](LICENSE)
- **Notes, slides and figures** (`notes/`, `presentations/`, `figures/`): [CC BY 4.0](LICENSE-CC-BY-4.0.md)
- Third-party material in the slides (the Davies & Morini figure on slide 17 of the final talk, and the Tesseract imagery in the 3MT) remains the property of its owners. See [`LICENSE-CC-BY-4.0.md`](LICENSE-CC-BY-4.0.md).
