import numpy as np
import matplotlib.pyplot as plt
from typing import Sequence, Tuple

from .dispersion import *
from .transfer import *
from .layers import *
from .utils import *

def _gap_mask_from_kappa(kappa: np.ndarray, P: float, tol_kP: float = 1e-6
                        ):
    """
    way 1.
    for given kappa(ω) and P, return:
      - Im_kP_max: for ω, get max |Im(kappa)| * P
      - gap_mask which above 1e-6
    """
    Im_kP_max = np.max(np.abs(np.imag(kappa)) * P, axis=1)   # As kappa shape: (n_omega, 2) so this will be (n_omega,)
    gap_mask  = Im_kP_max > tol_kP
    return Im_kP_max, gap_mask


def plot_gaps_only(order_list: Sequence[int],
                   v: float,
                   eps1: float, mu1: float, L1: float,
                   eps2: float, mu2: float, L2: float,
                   omega_min: float = -10.0,
                   omega_max: float = 10.0,
                   n_omega: int = 4001,
                   tol_kP: float = 1e-6,
                   y_clip: float = None,
                   title: str = None):
    """
    only gap omegaP vs Im(kappa)P
    - only bandgap is gap_mask that Im_kP_max > tol_kP(we put copy fibonacci)
    - don't have Brillouin fold, and lab frame, which only affect real part.
    """
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, ax = plt.subplots(1, 1, figsize=(6.4, 5.0), tight_layout=True)

    for order in order_list:
        kappa, P = kappa_and_mask_copy(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)

        Im_kP_max, gap_mask = _gap_mask_from_kappa(kappa, P, tol_kP=tol_kP)

        x = omegas[gap_mask] * P
        y = Im_kP_max[gap_mask]
        ax.scatter(x, y, s=3, alpha=0.85, label=f"n={order}")

    if title is None:
        title = f"Gaps only  (v={v})"
    ax.set_title(title)
    ax.set_xlabel(r"Bloch frequency $\omega P$")
    ax.set_ylabel(r"$\mathrm{Im}\,\kappa \cdot P$")
    if y_clip is not None:
        ax.set_ylim(0, y_clip)
    ax.grid(alpha=0.3)
    ax.legend(fontsize='small', ncols=2)
    plt.show()

def plot_gaps_only_2(order_list, v,
                             eps1, mu1, L1, eps2, mu2, L2,
                             omega_min=-20, omega_max=20, n_omega=20001,
                             zone_rep=1, tol_kP=1e-6,
                             xlim=(0, 3), ylim=(-2, -0.5), ms=3,
                             title_prefix="Only gaps — Re κP vs ωP"):
    """
    Re(κ)·P follow zone copys vs (ω + v·Re(κ))·P
    """
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, ax = plt.subplots(1, 1, figsize=(7, 5), tight_layout=True)
    palette = plt.cm.tab10.colors

    for idx, order in enumerate(order_list):
        kappa, P = kappa_and_mask_copy(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)
        k_re = np.real(kappa)
        k_imP = np.abs(np.imag(kappa)) * P

        for b in range(2):
            mask_b = (k_imP[:, b] > tol_kP)
            if not np.any(mask_b):
                continue
            for zone in range(-zone_rep, zone_rep + 1):
                kz = k_re[:, b] + 2*np.pi*zone / P
                omega = omegas + v * kz

                ax.plot((kz[mask_b] * P),
                        (omega[mask_b] * P),
                        '.', ms=ms, color=palette[idx % len(palette)],
                        label=(f"n={order}" if (b == 0 and zone == 0) else None))

    ax.set_title(f"{title_prefix}  (v={v})")
    ax.set_xlabel(r"Bloch wavevector $\kappa P$")
    ax.set_ylabel(r"Bloch frequency $\omega P$")
    ax.grid(alpha=0.3)
    ax.legend(fontsize='small', ncols=2)
    ax.set_xlim(*xlim); ax.set_ylim(*ylim)
    plt.show()

def plot_allowed(order_list, v,
                         eps1, mu1, L1, eps2, mu2, L2,
                         omega_min=-20, omega_max=20, n_omega=20001,
                         zone_rep=1, tol_kP=1e-6,
                         xlim=(0,3), ylim=(-2,-0.5),
                         title_prefix="Subluminal"):
    """
    Only for allowed parts
    """
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, ax = plt.subplots(1, 1, figsize=(7, 5), tight_layout=True)
    palette = plt.cm.tab10.colors

    for idx, order in enumerate(order_list):
        color = palette[idx % len(palette)]
        kappa, P = kappa_and_mask_copy(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)

        for b in range(2):
            k_re   = np.real(kappa[:, b])
            k_im_P = np.abs(np.imag(kappa[:, b])) * P
            allowed = (k_im_P <= tol_kP)

            if not np.any(allowed):
                continue

            for zone in range(-zone_rep, zone_rep+1):
                kz   = k_re + 2*np.pi*zone / P
                ωlab = omegas + v*kz

                ax.scatter((kz[allowed]*P),
                           (ωlab[allowed]*P),
                           c=[color], s=2, marker='o',
                           alpha=0.35 if zone else 1.0,
                           label=(f"n={order}" if (b==0 and zone==0) else None))

    ax.set_title(f"Re κP  vs Bloch ωP —  (v={v})  • bands only")
    ax.set_xlabel("Bloch wavevector κP")
    ax.set_ylabel("Bloch frequency ωP")
    ax.grid(alpha=.3)
    ax.legend(fontsize='small', ncols=2)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    plt.show()

def plot_bands_and_gaps_pair(order_list, v,
                             eps1, mu1, L1, eps2, mu2, L2,
                             omega_min=-20, omega_max=20, n_omega=20001,
                             zone_rep=1, tol_kP=1e-6,
                             xlim=(0,3), ylim=(-2,-0.5),
                             title_prefix="Subluminal"):
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, axs = plt.subplots(1, 2, figsize=(12, 5), tight_layout=True)
    axL, axR = axs
    palette = plt.cm.tab10.colors
    last_sc = None

    for idx, order in enumerate(order_list):
        color = palette[idx % len(palette)]
        kappa, P = kappa_and_mask_copy(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)

        k_re   = np.real(kappa)
        k_im_P = np.abs(np.imag(kappa))*P

        for b in range(2):
            allowed_mask = (k_im_P[:, b] <= tol_kP)
            gap_mask = ~allowed_mask

            for zone in range(-zone_rep, zone_rep+1):
                kz   = k_re[:, b] + 2*np.pi*zone / P
                ωlab = omegas + v*kz

                # left: allowed
                axL.scatter((kz[allowed_mask]*P),
                            (ωlab[allowed_mask]*P),
                            c=[color], s=2, marker='o',
                            alpha=0.35 if zone else 1.0,
                            label=(f"n={order}" if (b==0 and zone==0) else None))

                # right:gap
                if np.any(gap_mask):
                    sc = axR.scatter((kz[gap_mask]*P),
                                     (ωlab[gap_mask]*P),
                                     c=k_im_P[gap_mask, b], cmap="viridis",  # color is the strength of |Im κ|·P
                                     s=3, marker='o', alpha=0.95,
                                     label=(f"n={order}" if (b==0 and zone==0) else None))
                    last_sc = sc

    axL.set_title(f"Re κP  vs Bloch ωP —  (v={v})  • bands only")
    axR.set_title(f"(v={v})  • gaps only")
    for ax in axs:
        ax.set_xlabel("Bloch wavevector κP")
        ax.set_ylabel("Bloch frequency ωP")
        ax.grid(alpha=.3)
        ax.set_xlim(*xlim); ax.set_ylim(*ylim)
    axL.legend(fontsize='small', ncols=2)

    if last_sc is not None:
        cb = plt.colorbar(last_sc, ax=axR, pad=0.01)
        cb.set_label(r"$|\mathrm{Im}\,\kappa|\,P$ (gap strength)")

    plt.show()

def plot_gaps_only_2_global(order_list, v,
                            eps1, mu1, L1, eps2, mu2, L2,
                            omega_min=-60, omega_max=60, n_omega=48001,
                            zone_rep=6, tol_kP=1e-6, stride=3,
                            xlim=None, ylim=None, ms=2.2,
                            title_prefix="Only gaps (global) — Re κP vs ωP"):
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, ax = plt.subplots(1, 1, figsize=(8.6, 5.4), tight_layout=True)
    palette = plt.cm.tab10.colors

    all_x, all_y = [], []

    for idx, order in enumerate(order_list):
        kappa, P = kappa_and_mask_copy(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)
        k_re  = np.real(kappa)
        k_imP = np.abs(np.imag(kappa)) * P
        color = palette[idx % len(palette)]

        for b in range(2):
            mask_b = (k_imP[:, b] > tol_kP)
            if not np.any(mask_b):
                continue
            idxs = np.flatnonzero(mask_b)[::max(1, stride)] # avoid too thick point
            if idxs.size == 0:
                continue

            base = k_re[:, b]
            for zone in range(-zone_rep, zone_rep + 1):
                kz    = base + 2*np.pi*zone / P
                omega = omegas + v * kz

                x = (kz[idxs] * P)
                y = (omega[idxs] * P)

                ax.plot(x, y, '.', ms=ms, color=color,
                        alpha=0.28 if zone else 0.9,
                        label=(f"n={order}" if (b == 0 and zone == 0) else None))

                all_x.append(x); all_y.append(y)

    ax.set_title(f"{title_prefix}  (v={v})")
    ax.set_xlabel(r"Bloch wavevector $\kappa P$")
    ax.set_ylabel(r"Bloch frequency $\omega P$")
    ax.grid(alpha=0.3)
    ax.legend(fontsize='small', ncols=2)

    if all_x and xlim is None:
        X = np.concatenate(all_x)
        pad = 0.02 * (X.max() - X.min() + 1e-9)
        ax.set_xlim(X.min() - pad, X.max() + pad)
    elif xlim is not None:
        ax.set_xlim(*xlim)

    if all_y and ylim is None:
        Y = np.concatenate(all_y)
        pad = 0.02 * (Y.max() - Y.min() + 1e-9)
        ax.set_ylim(Y.min() - pad, Y.max() + pad)
    elif ylim is not None:
        ax.set_ylim(*ylim)

    plt.show()

def plot_fib_band_gap(order_list, v,
                      eps1, mu1, L1, eps2, mu2, L2,
                      omega_min=-60, omega_max=60, n_omega=40001,
                      tol_kP=1e-6, stride=3,
                      show_allowed=True,
                      title_prefix="Fibonacci bands/gaps vs frequency"):
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, ax = plt.subplots(figsize=(9, 6), tight_layout=True)
    palette = plt.cm.tab10.colors

    for idx, order in enumerate(order_list):
        kappa, P = kappa_and_mask_copy(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)
        k_imP = np.abs(np.imag(kappa)) * P
        color = palette[idx % len(palette)]

        for b in range(2):
            if show_allowed:
                mask_b = (k_imP[:, b] <= tol_kP)
            else:
                mask_b = (k_imP[:, b] > tol_kP)

            idxs = np.flatnonzero(mask_b)[::max(1, stride)]
            if idxs.size == 0:
                continue

            x = omegas[idxs]
            y = np.full_like(x, order)

            ax.plot(x, y, '|', ms=3.0, color=color,
                    label=(f"n={order}" if (b == 0) else None))

    ax.set_title(f"{title_prefix}  (v={v})")
    ax.set_xlabel(r"Frequency $\omega$")
    ax.set_ylabel("Fibonacci order")
    ax.set_yticks(order_list)
    ax.grid(alpha=0.3)
    ax.legend(fontsize='small')
    plt.show()

def allowed_band(T: np.ndarray, tol_im: float = 1e-6) -> bool:
    detT = np.linalg.det(T)
    if not np.isfinite(detT) or abs(detT) < 1e-18:
        return False
    x = np.trace(T) / (2.0 * np.sqrt(detT))
    return np.isfinite(x.real) and np.isfinite(x.imag) and (abs(x.imag) < tol_im) and (-1.0 <= x.real <= 1.0)

def plot_allowed_multi_mapped(max_order, omega_min, omega_max, n_omega, v):
    omegas = np.linspace(omega_min, omega_max, n_omega)
    xs, ys = [], []
    for n in range(1, max_order + 1):
        for omega in omegas:
            try:
                _ = build_layers_ABBA(n, eps1, mu1, L1, eps2, mu2, L2, v)
                T = T_supercell_ABBA(n, omega, eps1, mu1, L1, eps2, mu2, L2, v)
                if allowed_band(T):
                    xs.append(omega); ys.append(n)
            except ZeroDivisionError:
                continue

    plt.figure(figsize=(10, 6))
    plt.scatter(xs, ys, s=4, marker='|')
    plt.title(f"AB/BA-mapped allowed bands (orders 1-{max_order}, v={v})")
    plt.xlabel(r"Frequency $\omega$")
    plt.ylabel("Order n")
    plt.yticks(range(1, max_order + 1))
    plt.grid(alpha=.3, axis='x')
    plt.tight_layout()
    plt.show()

