<div align="center">

# Space-Time Quasicrystals

**Band gaps, exceptional points and Fibonacci order in space–time modulated photonic media**

[![UROP](https://img.shields.io/badge/Imperial-UROP%202025-003E74?style=flat-square)](https://www.imperial.ac.uk/urop/)
[![Talk](https://img.shields.io/badge/slides-PDF-b31b1b?style=flat-square)](presentations/final-talk/space-time-quasicrystals-talk.pdf)
[![3MT](https://img.shields.io/badge/3MT-PDF-b31b1b?style=flat-square)](presentations/3mt/space-time-quasicrystals-3mt.pdf)
[![Status](https://img.shields.io/badge/status-in%20progress-e3b341?style=flat-square)](#roadmap)

<img src="figures/galilean_transform_schematic.png" width="85%" alt="A space-time crystal modulated along z - vt (left) becomes a static stratified medium in the Galilean co-moving frame z' = z - vt (right)" />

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
| <img src="figures/dispersion_v0.4_moving_frame.png" alt="Dispersion at v = 0.4c" /> | <img src="figures/dispersion_v1.6_moving_frame.png" alt="Dispersion at v = 1.6c" /> |

When the modulation is slower than light, the folded dispersion opens ordinary **frequency gaps**. When it is faster than light, real $\kappa$ disappears over whole intervals at fixed $\omega$, and **momentum gaps** open.

### 2. Frame independence

| Moving frame ($v = 1.6c$) | Lab frame ($v = 1.6c$) |
|:---:|:---:|
| <img src="figures/frame_moving_v1.6.png" alt="Moving frame dispersion" /> | <img src="figures/frame_lab_v1.6.png" alt="Lab frame dispersion" /> |

Doppler coupling tilts the dispersion in the moving frame and makes it non-reciprocal. Moving to the lab frame makes it symmetric again. Overlaying the **spatial, temporal and rotated** methods in the first band gap gives the same gaps, so they are properties of the modulation, not of the frame:

<p align="center">
  <img src="figures/overlay_bg1_v0.4.png" width="48%" alt="Overlay of three methods, v = 0.4c" />
  <img src="figures/overlay_bg1_v1.6.png" width="48%" alt="Overlay of three methods, v = 1.6c" />
</p>

### 3. Exceptional points

<p align="center">
  <img src="figures/ep_mode_condition_1d.png" width="34%" alt="V-shaped dip signalling EP formation" />
  <img src="figures/ep_complex_frequency_plane.png" width="62%" alt="Mode condition in the complex frequency plane" />
</p>

Continuing $\omega$ into the complex plane, the contour where $\min_i \big|\, |\lambda_i(\omega)| - 1 \,\big| = 0$ forms an ellipse. At its tips two Floquet multipliers coalesce: the real band edge breaks into the complex plane at a branch point, which is an **exceptional point**. The system is extremely sensitive near an EP, which is why EPs are interesting for sensing and non-reciprocal devices.

### 4. From Fibonacci to ABBA

| Original Fibonacci | Copy Fibonacci | **ABBA** (this work) |
|:---:|:---:|:---:|
| <img src="figures/fibonacci_original_v0.4.png" alt="Original Fibonacci approximants" /> | <img src="figures/fibonacci_copy_v0.4.png" alt="Copy Fibonacci approximants" /> | <img src="figures/fibonacci_abba_v0.4.png" alt="ABBA Fibonacci approximants" /> |
| Gaps "move" with order $n$, an artefact of the tiling | Bragg plane centred, but $\Delta N_n = \pm 1$ makes odd and even orders behave differently | $\Delta N_n = 0$ for every $n$: Bragg plane always centred, faster convergence |

With the **ABBA** construction the gap shrinks steadily as the Fibonacci order grows, and should reach measure zero at a critical point. Projecting all gaps onto the frequency axis shows that gaps multiply and spread across the whole spectrum as $n$ grows:

<p align="center">
  <img src="figures/abba_gap_map_v0.1.png" width="60%" alt="ABBA Fibonacci band-gap map at v = 0.1" />
</p>

More figures, including κ against modulation speed with sonic lines, rotated-frame dispersion, and reduced- vs extended-zone views, are in [`figures/`](figures/).

## Roadmap

- [x] Transfer-matrix dispersion for space–time periodic crystals (Galilean, temporal, rotated frames)
- [x] Frequency and momentum gaps; frame independence of the band gaps
- [x] First exceptional points found in the complex frequency plane
- [x] Fibonacci periodic approximants; ABBA construction
- [ ] Stabilise the interface matrices near the sonic points ($v \to$ layer wave speed), where they become ill-conditioned
- [ ] Map the full gap hierarchy against Fibonacci order
- [ ] Derive EP conditions (eigenvalue **and** eigenvector coalescence) for every system, and find an efficient way to locate *all* EPs
- [ ] Release the simulation code in [`src/`](src/)

## Repository structure

```
.
├── README.md
├── figures/                         # figures from the project (see Key results)
├── presentations/
│   ├── final-talk/
│   │   ├── space-time-quasicrystals-talk.pdf / .pptx   # 32-slide final presentation (+ appendices)
│   │   └── speaker-notes.md                            # slide-by-slide script
│   └── 3mt/
│       ├── space-time-quasicrystals-3mt.pdf / .pptx    # UROP 3-minute-talk competition
│       └── script.md
├── notes/                           # derivations (appendix A1–A3), coming soon
└── src/                             # simulation code, coming soon
```

## References

- E. Galiffi, R. Tirole, S. Yin, H. Li, S. Vezzoli, P. A. Huidobro, M. G. Silveirinha, R. Sapienza, A. Alù and J. B. Pendry. *Photonics of time-varying media.* **Advanced Photonics**, 4(1):014002, 2022.
- B. Davies and L. Morini. *Super band gaps and periodic approximants of generalised Fibonacci tilings.* **Proceedings of the Royal Society A**, 2024.
- C. Caloz *et al.*, 2017: work on space–time modulated metamaterials, cited on slide 2 *(full reference to be added)*.

## Acknowledgements

I thank **Dr T. V. Raziman** for supervising this project and the **Imperial College London UROP** scheme for supporting it.

## Author

**Yanbo Huang**: BSc Mathematics, Imperial College London · M.S. Computer Science, NYU Courant · [GitHub](https://github.com/YanboHuang23)
