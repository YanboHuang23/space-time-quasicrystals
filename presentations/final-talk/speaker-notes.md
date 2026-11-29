# Speaker notes: final UROP presentation

Script for [`space-time-quasicrystals-talk.pdf`](space-time-quasicrystals-talk.pdf), one section per slide. The grammar has been lightly edited from the spoken version; the content is unchanged.

---

### 1 · Space-time quasicrystal

Good afternoon. I'm Yanbo Huang, and welcome to my presentation. Today I'm going to share our work on space–time modulated media, and how this framework leads naturally to quasicrystals and exceptional points (EPs).

### 2 · Why space-time quasicrystals matter

Why focus on space–time quasicrystals? Conventional photonic crystals are static, so they only control light in space. Media modulated as a function of $z - vt$ break time invariance. That enables **non-reciprocity, frequency mixing, and both frequency and momentum band gaps**. Our goal is to understand quasiperiodic space–time modulation, which combines all of these. Along the way we will see hierarchical band gaps, mode coalescence, and new exceptional-point behaviour.

These effects could enable next-generation optical isolators, frequency mixers, sensors, and even ultrafast imaging systems, as illustrated on the right.

### 3 · Space-time periodic crystal

We start with space–time *periodic* crystals, because they have analytical solutions. Starting from Maxwell's curl equations, we non-dimensionalise the fields and parameters and then move into the moving frame.

### 4 · Frame and Floquet-multiplier definitions

Before looking at any band diagrams or choosing the next transform, we fix our conventions. We set the field as $E = E_0 e^{i(\kappa z - \omega t)}$ and define Floquet multipliers, which tell us how the field evolves over one period:

- in space, $\lambda_s = e^{i\kappa P}$;
- in time, $\lambda_t = e^{-i\omega P_t}$.

### 5 · Galilean transform

To see the structure clearly, we introduce the co-moving coordinate $z' = z - vt$. In this frame the modulation is static in $z'$, so the problem reduces to a stratified medium. This reduction is the key simplification: it lets us build a transfer matrix for each layer and then for each unit cell.

### 6 · Eigenmode characteristics

Here we define compact coefficients $A$, $B$ and $D$ for each homogeneous layer. They appear in the characteristic exponents and in the boundary matrices at the interfaces. The field amplitudes obey a $2\times 2$ system with exponents $\lambda_{1,2}$. $\lambda$ is the Floquet multiplier: it encodes how a mode evolves over one period.

The figure shows $\lambda$ numerically as the slopes of these lines; in the static case the slopes are symmetric.

### 7 · Deriving the transfer matrix

The interface conditions can be written compactly as a boundary matrix that maps modal amplitudes to fields. Inside each layer we introduce propagation matrices.

### 8 · Dispersion relation

From these matrices we build the unit-cell transfer matrix, which gives the dispersion relation. Defining the impedances $Z_i$ and simplifying, we find the interface non-reflecting condition $Z_1 = Z_2$.

### 9 · Dispersion relation and folding

We fold the $\kappa$–$\omega$ dispersion so that $\kappa P \in [-\pi, \pi]$. At $v = 0.4$ (subluminal) we see the usual **frequency gaps**. At $v = 1.6$ (superluminal), for a fixed $\omega$, $\kappa$ can be missing over wide intervals: these are **momentum gaps**.

### 10 · EP formation in the complex plane

This slide shows how an exceptional point appears in our system. On the left, the sharp V-shaped dip is the first clear signature of EP formation: two Floquet multipliers approach each other and eventually coalesce.

On the right, we extend the frequency $\omega$ into the complex plane. The bright contour is where the Floquet spectrum lies on the unit circle. At the tip of the ellipse, marked by the arrow, two eigenvalues collapse into one, and that is where the EP forms.

Why do we care about this point? At an EP:

- two solutions merge into one;
- the real band edge breaks into the complex plane;
- the point acts as a topological branch point in frequency space.

In other words, the EP is where the physics of the system changes fundamentally. That makes the system extremely sensitive there and opens the door to non-reciprocal and topological effects.

### 11 · κ versus modulation speed

If we fix $\omega$ and sweep $v$, two Bloch branches trace out real $\kappa$. Near the so-called sonic lines you can see dense streaks caused by phase-branch changes. Away from those lines, the smooth trends show where bands persist and where $\kappa$-gaps open.

### 12 · Temporal and rotated transforms

Next we introduce the temporal and rotated transforms. Space–time modulation couples space and time, so we look at two more frames. The first uses $t' = t - z/v$, which gives the horizontal strips shown here. The rotated one introduces new coordinates $(\alpha, \beta)$.

### 13 · Temporal transform

Under the temporal transform the modulation depends on time only. Carrying the algebra through, we get the same boundary matrices as in the spatial case, so the transfer-matrix pipeline is unchanged.

### 14 · Frame transformation

This slide shows how the frame transformation affects the dispersion. On the left we are in the moving frame, where the modulation travels at $v = 1.6c$. Doppler coupling between frequency and wavevector tilts the dispersion and makes it clearly non-reciprocal: the positive and negative branches are no longer symmetric.

On the right we transform to the lab frame. The modulation becomes static there and the Doppler shift is removed, so the band structure straightens out into a shape that is symmetric about the origin. This step matters because it gives a much cleaner picture of the underlying Bloch structure.

### 15 · Rotated transform

The rotated system follows the same steps in $(\alpha, \beta)$, and its boundary matrices are again the same. In the folded $\kappa$–$\omega$ map we again find frequency gaps and momentum gaps. In $\operatorname{Im}\kappa$ there is a line with circles on it, and the circles sit at the positions of the gaps in $\operatorname{Re}\kappa$, so they mark the band gaps.

### 16 · Overlay of the spatial, temporal and rotated methods in BG1

Here we overlay all three methods in the first band gap. They agree very well across frames, which gives us confidence that the gaps we report are properties of the modulation itself, not of the frame. This holds for both the frequency gap and the momentum gap. The overlap is not obvious in advance, because of Doppler coupling.

### 17 · Why quasiperiodic modulation?

So far we have looked at periodic space–time modulation. Periodicity gives only a finite set of discrete band gaps and a relatively simple spectrum.

If we switch to quasiperiodic structures such as Fibonacci sequences, the spectrum becomes much richer: the gaps become hierarchical and the spectrum develops a fractal-like structure. This allows multi-gap engineering, with many gaps spread densely across the spectrum, which is a powerful tool for robust wave control.

Another key idea is that periodic approximants, i.e. finite-order Fibonacci sequences, act as a bridge between a simple periodic structure and a truly quasiperiodic one.

### 18 · Quasiperiodic modulation: original Fibonacci words

First we use the original Fibonacci words: each $S_n$ is a supercell that is repeated periodically. Comparing $\kappa P$ against $\omega P$ for Fibonacci orders 2, 3 and 4, the gaps seem to "move" with $n$, shifting slightly up and down around the centre. This gap mismatch is a tiling artefact.

### 19 · Copy Fibonacci sequence

Next we use a "copy" Fibonacci sequence, which adds a symmetry: the Bragg plane is automatically centred and the tiling mismatch disappears. But a problem remains: the band gaps for $n = 3$ fall *between* those for $n = 2$ and $n = 4$, so we cannot follow the gaps as the order increases.

The reason is the following. Define $\Delta N_n = N_{\text{copy}} - N$. Because the length can be odd or even, the copied part does not always match the original, and $\Delta N_n = \pm 1$. So odd and even orders behave completely differently, since $\Delta N_n$ is not always 0.

### 20 · ABBA Fibonacci sequence

So we try a new construction, the **ABBA** sequence. Comparing $\kappa P$ against $\omega P$ for orders 2, 3 and 4, we now have $\Delta N_n = 0$ at every $n$. The Bragg plane is always centred, and the effective index converges faster as the order increases.

We also see that as $n$ grows this gap becomes smaller, and it should shrink to measure zero at a critical point.

### 21 · Why use different axes?

Before showing more band structures, here is why different plots use different axes:

1. Rescaling the axes collapses systems with different physical scales onto the same universal plot, which makes it easier to compare frames and Fibonacci orders.
2. Folding into normalised variables such as $\kappa P$ or $\omega P$ lines up the band structures inside the Brillouin zone, so gap alignment is easy to see.
3. Normalised quantities remove any dependence on absolute units, so large or small, periodic or quasiperiodic structures can be compared on the same footing.

### 22 · κP versus ωP in the first Brillouin zone

Here is $\kappa P$ against $\omega P$ in the first Brillouin zone, for both subluminal and superluminal modulation. This shows whether the band-gap positions agree across Fibonacci orders $n$; near 0 they clearly overlap. We compare $\kappa P$ with $\omega P$ because it folds the dispersion into a reduced-zone diagram, which shows gap position and alignment.

### 23 · κP versus ω in the first Brillouin zone

Here we compare $\kappa P$ with $\omega$ instead. This is the extended-zone view: it shows the actual dispersion without folding, which helps capture the Doppler shift and mode crossings.

### 24 · ABBA Fibonacci band-gap map

This projects all the gaps onto the $\omega$ axis for each order. As the order $n$ increases there are more gaps, and they cover the whole frequency range. Even at low orders there appears to be a relation between the orders.

### 25 · Conclusion and next steps

So far we have used the transfer-matrix method to obtain the $\kappa$–$\omega$ dispersion relation, located the band gaps, found exceptional points, and used Fibonacci sequences to study quasicrystals.

Still to do:

- near the sonic points the interface matrices are ill-conditioned and need treatment;
- find the hierarchy of the gap map in these systems;
- derive, for every system, where eigenvalues and eigenvectors merge, and find an efficient way to locate **all** EPs.

Thank you for listening.

### 26 – 32 · Appendices

If needed, I can walk through the appendices: (A1) derivation of the layer exponents and eigenvectors; (A2) the boundary matrices and their signs; (A3) details of the temporal and rotated transforms. They are included for completeness and for anyone who wants to reproduce the algebra.
