import numpy as np
import matplotlib.pyplot as plt
import itertools
from typing import Tuple
from collections import namedtuple
from matplotlib.collections import LineCollection
from scipy.linalg import inv
from .dispersion import *
from .transfer import *
from .layers import *
from .utils import *

v = .4
eps1, mu1 = 1.0, 1.0
eps2, mu2 = 2.0, 1.0
L1, L2 = .5, .5
P = L1 + L2
system = {
    'mu1': mu1,'mu2': mu2, 'eps1': eps1, 'eps2': eps2,
    'L1': L1, 'L2': L2, 'v': v
}

def colorline(x, y, z=None, cmap='viridis', norm=plt.Normalize(0.0, 1.0), linewidth=1.5):
    z = np.asarray(z) if z is not None else y
    points = np.array([x, y]).T.reshape(-1, 1, 2)
    segments = np.concatenate([points[:-1], points[1:]], axis=1)
    lc = LineCollection(segments, cmap=cmap, norm=norm)
    lc.set_array(z)
    lc.set_linewidth(linewidth)
    return lc


def plot_homogeneous_lambdas():
    mats = [
        (2.0, 1.0, r"$\varepsilon=2,\mu=1$"),
        (1.0, 1.0, r"$\varepsilon=1,\mu=1$"),
    ]

    omega = np.geomspace(1e-2, 5.0, 60000)
    fig, axs = plt.subplots(1, 2, figsize=(9, 4), sharex=True)

    for (eps, mu, lbl), clr in zip(mats, clrs):
        lam = lambdas_homogeneous(omega, eps, mu, v)
        k = -1j * lam
        axs[0].plot(k[0].real, omega, color=clr, label=lbl+ r"moving", alpha=.5)
        axs[0].plot(k[1].real, omega, color=clr, ls="--", label=lbl+ r"moving", alpha=.5)
        axs[1].plot(k[0].imag, omega, color=clr, alpha=.5)
        axs[1].plot(k[1].imag, omega, color=clr, ls="--", alpha=.5)      
    for (eps, mu, lbl), clr in zip(mats, clrs):
        lam = lambdas_homogeneous(omega, eps, mu, 0)
        k = -1j * lam
        axs[0].plot(k[0].real, omega - k[0].real * v, color=clr, label=lbl + r"static", ls=':')
        axs[0].plot(k[1].real, omega - k[1].real * v, color=clr, label=lbl+ r"static",ls=":")

    for ax, comp in zip(axs, ("Re", "Im")):
        ax.set_title(fr"{comp}[$k$]")
        ax.set_xlabel(r"$k$")
        ax.set_ylabel(r"Frequency $\omega$")
    axs[0].legend()
    plt.tight_layout()


def plot_homogeneous_lambdas_folded():
    """get lambdas in fold way(first BZ), also it is dispersion in space system"""
    mats = [
        (1.5, 1.0, r"$\varepsilon=2,\mu=1$"),
    ]
    omega = np.geomspace(1e-2, 5.0, 60000)
    fig, axs = plt.subplots(1, 2, figsize=(10, 4), sharex=True)

    for (eps, mu, lbl), clr in zip(mats, clrs):
        lam = lambdas_homogeneous(omega, eps, mu, v)
        kP = -1j * lam * P
        axs[0].scatter(
            np.remainder(kP[0].real + np.pi, 2 * np.pi) - np.pi,
            omega, color=clr, label=lbl, s=2
        )
        axs[0].scatter(
            np.remainder(kP[1].real + np.pi, 2 * np.pi) - np.pi,
            omega, color=clr, label=lbl, s=2
        )

    for ax, comp in zip(axs, ("Re", "Im")):
        ax.set_title(fr"{comp}[$kP$]")
        ax.set_xlabel(r"$k$")
        ax.set_ylabel(r"Frequency $\omega$")
    plt.tight_layout()


def plot_kappa_vs_velocity():
    """kappa vs velocity in space system"""
    eps1, mu1 = 2.0, 1.0
    eps2, mu2 = 1.0, 1.0
    L1 = L2 = 1.0
    omega0 = 1.0

    v_arr = np.linspace(0.01, 2, 200000)
    kappas = np.array([
        bloch_kappa(omega0, eps1, mu1, eps2, mu2, L1, L2, v1) for v1 in v_arr
    ])
    kappas = reorder_columns(kappas)

    fig = plt.figure(figsize=(15, 6))
    for b in range(kappas.shape[1]):
        plt.scatter(v_arr, kappas[:, b].real, label=f"Branch {b + 1}", s=2)
    plt.xlabel(r"$\tilde v$  modulation speed / $c$")
    plt.ylabel(r"Re[$\kappa$]")
    plt.title(fr"$\omega={omega0}$")
    plt.legend()
    plt.tight_layout()

def plot_fibonacci_combo_normal_wp_small(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                         omega_min=-10, omega_max=10, n_omega=2001,
                         zone_rep=6,
                         title_prefix='Subluminal'):
    """normal fibonacci KP vs WP in the small range"""
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, axs = plt.subplots(1,2,figsize=(12,5),tight_layout=True)
    palette = plt.cm.tab10.colors
    kmax_all = 0.0

    for idx, order in enumerate(order_list):
        color = palette[idx % len(palette)]
        kappa, P = kappa_and_mask(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)
        kmax_all = max(kmax_all, np.pi/P)

        for ax, comp, ttl in zip(axs, [np.real, np.imag], ["Re κP","Im κP"]):
            if idx == 0:
                ax.set_title(f"{ttl}  vs Bloch ωP  —  (v={v})")

            for b in range(2):
                base = comp(kappa[:,b])
                for zone in range(-zone_rep, zone_rep+1):
                    kz   = base + 2*np.pi*zone / P
                    ωlab = omegas +v*kz
                    #color = palette [(zone+zone_rep) % len(palette)]
                    ax.scatter(kz*P, ωlab*P, c=[color], s=2, marker='o',
                               alpha=0.35 if zone else 1.0,
                               label=f"n={order}" if (zone==0 and b==0) else None)

    for ax in axs:
        ax.set_xlabel("Bloch wavevector κ P")
        ax.set_ylabel("Bloch frequency ω ")
        ax.grid(alpha=.3)
    for ax in axs:
        ax.set_xlim(0, 3)
        ax.set_ylim(-2, -0.5)
    axs[0].legend(fontsize='small', ncols=2)
    plt.show()


def plot_fibonacci_combo_normal_wp_wide(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                         omega_min=-10, omega_max=10, n_omega=2001,
                         zone_rep=6,
                         title_prefix='Subluminal'):
    """normal fibonacci KP vs WP in the wide range"""
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, axs = plt.subplots(1,2,figsize=(12,5),tight_layout=True)
    palette = plt.cm.tab10.colors
    kmax_all = 0.0

    for idx, order in enumerate(order_list):
        color = palette[idx % len(palette)]
        kappa, P = kappa_and_mask(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)
        kmax_all = max(kmax_all, np.pi/P)

        for ax, comp, ttl in zip(axs, [np.real, np.imag], ["Re κP","Im κP"]):
            if idx == 0:
                ax.set_title(f"{ttl}  vs Bloch ωP  —  (v={v})")

            for b in range(2):
                base = comp(kappa[:,b])
                for zone in range(-zone_rep, zone_rep+1):
                    kz   = base + 2*np.pi*zone / P
                    ωlab = omegas +v*kz
                    #color = palette [(zone+zone_rep) % len(palette)]
                    ax.scatter(kz*P, ωlab*P, c=[color], s=2, marker='o',
                               alpha=0.35 if zone else 1.0,
                               label=f"n={order}" if (zone==0 and b==0) else None)

    for ax in axs:
        ax.set_xlabel("Bloch wavevector κ P")
        ax.set_ylabel("Bloch frequency ω ")
        ax.grid(alpha=.3)
    k_min, k_max = -np.pi, np.pi
    for ax in axs:
        ax.set_xlim(k_min, k_max)
        ax.set_ylim(k_min*v, k_max*v)
    axs[0].legend(fontsize='small', ncols=2)
    plt.show()


def plot_fibonacci_combo_normal_w(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                         omega_min=-10, omega_max=10, n_omega=20001,
                         zone_rep=6,
                         title_prefix='Subluminal'):
    """normal fibonacci KP vs W"""
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, axs = plt.subplots(1,2,figsize=(12,5),tight_layout=True)
    palette = plt.cm.tab10.colors
    kmax_all = 0.0

    for idx, order in enumerate(order_list):
        color = palette[idx % len(palette)]
        kappa, P = kappa_and_mask(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)
        kmax_all = max(kmax_all, np.pi/P)

        for ax, comp, ttl in zip(axs, [np.real, np.imag], ["Re κP","Im κP"]):
            if idx == 0:
                ax.set_title(f"{ttl}  vs Bloch ω —  (v={v})")

            for b in range(2):
                base = comp(kappa[:,b])
                for zone in range(-zone_rep, zone_rep+1):
                    kz   = base + 2*np.pi*zone / P
                    ωlab = omegas +v*kz
                    #color = palette [(zone+zone_rep) % len(palette)]
                    ax.scatter(kz*P, ωlab, c=[color], s=2, marker='o',
                               alpha=0.35 if zone else 1.0,
                               label=f"n={order}" if (zone==0 and b==0) else None)

    for ax in axs:
        ax.set_xlabel("Bloch wavevector κP")
        ax.set_ylabel("Bloch frequency ω")
        ax.grid(alpha=.3)
    k_min, k_max = -np.pi, np.pi
    for ax in axs:
        ax.set_xlim(k_min, k_max)
        ax.set_ylim(k_min*v, k_max*v)
    axs[0].legend(fontsize='small', ncols=2)
    plt.show()


def plot_fibonacci_combo_copy_wp_small(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                         omega_min=-10, omega_max=10, n_omega=20001,
                         zone_rep=6,
                         title_prefix='Subluminal'):
    """copy fibonacci KP vs WP in the small range"""
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, axs = plt.subplots(1,2,figsize=(12,5),tight_layout=True)
    palette = plt.cm.tab10.colors
    kmax_all = 0.0

    for idx, order in enumerate(order_list):
        color = palette[idx % len(palette)]
        kappa, P = kappa_and_mask_copy(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)
        kmax_all = max(kmax_all, np.pi/P)

        for ax, comp, ttl in zip(axs, [np.real, np.imag], ["Re κP","Im κP"]):
            if idx == 0:
                ax.set_title(f"{ttl}  vs Bloch ωP —  (v={v})-copy")

            for b in range(2):
                base = comp(kappa[:,b])
                for zone in range(-zone_rep, zone_rep+1):
                    kz   = base + 2*np.pi*zone / P
                    ωlab = omegas +v*kz
                    #color = palette [(zone+zone_rep) % len(palette)]
                    ax.scatter(kz*P, ωlab*P, c=[color], s=2, marker='o',
                               alpha=0.35 if zone else 1.0,
                               label=f"n={order}" if (zone==0 and b==0) else None)

    for ax in axs:
        ax.set_xlabel("Bloch wavevector κP")
        ax.set_ylabel("Bloch frequency ω")
        ax.grid(alpha=.3)
    for ax in axs:
        ax.set_xlim(0, 3)
        ax.set_ylim(-2, -0.5)
    axs[0].legend(fontsize='small', ncols=2)
    plt.show()


def plot_fibonacci_combo_copy_wp_wide(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                         omega_min=-10, omega_max=10, n_omega=20001,
                         zone_rep=6,
                         title_prefix='Subluminal'):
    """copy fibonacci KP vs WP in the wide range"""
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, axs = plt.subplots(1,2,figsize=(12,5),tight_layout=True)
    palette = plt.cm.tab10.colors
    kmax_all = 0.0

    for idx, order in enumerate(order_list):
        color = palette[idx % len(palette)]
        kappa, P = kappa_and_mask_copy(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)
        kmax_all = max(kmax_all, np.pi/P)

        for ax, comp, ttl in zip(axs, [np.real, np.imag], ["Re κP","Im κP"]):
            if idx == 0:
                ax.set_title(f"{ttl}  vs Bloch ωP —  (v={v})-copy")

            for b in range(2):
                base = comp(kappa[:,b])
                for zone in range(-zone_rep, zone_rep+1):
                    kz   = base + 2*np.pi*zone / P
                    ωlab = omegas +v*kz
                    #color = palette [(zone+zone_rep) % len(palette)]
                    ax.scatter(kz*P, ωlab*P, c=[color], s=2, marker='o',
                               alpha=0.35 if zone else 1.0,
                               label=f"n={order}" if (zone==0 and b==0) else None)

    for ax in axs:
        ax.set_xlabel("Bloch wavevector κP")
        ax.set_ylabel("Bloch frequency ω")
        ax.grid(alpha=.3)
    k_min, k_max = -np.pi, np.pi
    for ax in axs:
        ax.set_xlim(k_min, k_max)
        ax.set_ylim(k_min*v, k_max*v)
    axs[0].legend(fontsize='small', ncols=2)
    plt.show()


def plot_fibonacci_combo_copy_w(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                         omega_min=-10, omega_max=10, n_omega=20001,
                         zone_rep=6,
                         title_prefix='Subluminal'):
    """copy fibonacci KP vs W"""
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, axs = plt.subplots(1,2,figsize=(12,5),tight_layout=True)
    palette = plt.cm.tab10.colors
    kmax_all = 0.0

    for idx, order in enumerate(order_list):
        color = palette[idx % len(palette)]
        kappa, P = kappa_and_mask_copy(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)
        kmax_all = max(kmax_all, np.pi/P)

        for ax, comp, ttl in zip(axs, [np.real, np.imag], ["Re κP","Im κP"]):
            if idx == 0:
                ax.set_title(f"{ttl}  vs Bloch ω —  (v={v})-copy")

            for b in range(2):
                base = comp(kappa[:,b])
                for zone in range(-zone_rep, zone_rep+1):
                    kz   = base + 2*np.pi*zone / P
                    ωlab = omegas +v*kz
                    #color = palette [(zone+zone_rep) % len(palette)]
                    ax.scatter(kz*P, ωlab, c=[color], s=2, marker='o',
                               alpha=0.35 if zone else 1.0,
                               label=f"n={order}" if (zone==0 and b==0) else None)

    for ax in axs:
        ax.set_xlabel("Bloch wavevector κP")
        ax.set_ylabel("Bloch frequency ω")
        ax.grid(alpha=.3)
    k_min, k_max = -np.pi, np.pi
    for ax in axs:
        ax.set_xlim(k_min, k_max)
        ax.set_ylim(k_min*v, k_max*v)
    axs[0].legend(fontsize='small', ncols=2)
    plt.show()

def plot_fibonacci_gaps_copy_kp_omega(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                                      omega_min=-10, omega_max=10, n_omega=20001,
                                      zone_rep=6, tol_kP=1e-6, stride=3,
                                      title_prefix='Subluminal (gaps only) — κP vs ω'):

    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, ax = plt.subplots(1, 1, figsize=(8.8, 5.2), tight_layout=True)
    palette = plt.cm.tab10.colors

    for idx, order in enumerate(order_list):
        color = palette[idx % len(palette)]
        kappa, P = kappa_and_mask_copy(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)

        for b in range(2):
            k_re  = np.real(kappa[:, b])
            k_imP = np.abs(np.imag(kappa[:, b])) * P
            mask_gap = (k_imP > tol_kP)
            if not np.any(mask_gap):
                continue
            idxs = np.flatnonzero(mask_gap)[::max(1, stride)]
            if idxs.size == 0:
                continue

            for zone in range(-zone_rep, zone_rep + 1):
                kz = k_re + 2*np.pi*zone / P
                ωlab = omegas + v * kz

                x = (kz[idxs] * P)
                y = ωlab[idxs]

                ax.plot(x, y, '.', ms=2.2, color=color,
                        alpha=0.28 if zone else 1,
                        label=(f"n={order}" if (b == 0 and zone == 0) else None))

    ax.set_title(f"{title_prefix}  (v={v})")
    ax.set_xlabel(r"Bloch wavevector $\kappa P$")
    ax.set_ylabel(r"Bloch frequency $\omega$")
    ax.grid(alpha=0.3)
    ax.legend(fontsize='small', ncols=2)

    k_min, k_max = -np.pi, np.pi
    ax.set_xlim(k_min, k_max)
    ax.set_ylim(k_min * v, k_max * v)

    plt.show()

def plot_fibonacci_combo_ABBA_kp_vs_wp(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                         omega_min=-10, omega_max=10, n_omega=20001,
                         zone_rep=6,
                         title_prefix='Subluminal'):
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, axs = plt.subplots(1,2,figsize=(12,5),tight_layout=True)
    palette = plt.cm.tab10.colors

    for idx, order in enumerate(order_list):
        color = palette[idx % len(palette)]
        kappa, P = kappa_and_mask_ABBA(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)

        for ax, comp, ttl in zip(axs, [np.real, np.imag], ["Re κP","Im κP"]):
            if idx == 0:
                ax.set_title(f"{ttl}  vs Bloch ωP —  (v={v})-ABBA")

            for b in range(2):
                base = comp(kappa[:,b])
                for zone in range(-zone_rep, zone_rep+1):
                    kz   = base + 2*np.pi*zone / P
                    ωlab = omegas + v*kz
                    ax.scatter(kz*P, ωlab*P, c=[color], s=2, marker='o',
                               alpha=0.35 if zone else 1.0,
                               label=f"n={order}" if (zone==0 and b==0) else None)

    for ax in axs:
        ax.set_xlabel("Bloch wavevector κP")
        ax.set_ylabel("Bloch frequency ωP")
        ax.grid(alpha=.3)

    k_min, k_max = -np.pi, np.pi
    for ax in axs:
        ax.set_xlim(k_min, k_max)
        ax.set_ylim(k_min*v, k_max*v)

    axs[0].legend(fontsize='small', ncols=2)
    plt.show()

def plot_fibonacci_combo_ABBA_kp_vs_wp_small(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                         omega_min=-10, omega_max=10, n_omega=20001,
                         zone_rep=6,
                         title_prefix='Subluminal'):
    """copy fibonacci KP vs WP in the small range"""
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, axs = plt.subplots(1,2,figsize=(12,5),tight_layout=True)
    palette = plt.cm.tab10.colors
    kmax_all = 0.0

    for idx, order in enumerate(order_list):
        color = palette[idx % len(palette)]
        kappa, P = kappa_and_mask_ABBA(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)
        kmax_all = max(kmax_all, np.pi/P)

        for ax, comp, ttl in zip(axs, [np.real, np.imag], ["Re κP","Im κP"]):
            if idx == 0:
                ax.set_title(f"{ttl}  vs Bloch ωP —  (v={v})-ABBA")

            for b in range(2):
                base = comp(kappa[:,b])
                for zone in range(-zone_rep, zone_rep+1):
                    kz   = base + 2*np.pi*zone / P
                    ωlab = omegas +v*kz
                    #color = palette [(zone+zone_rep) % len(palette)]
                    ax.scatter(kz*P, ωlab*P, c=[color], s=2, marker='o',
                               alpha=0.35 if zone else 1.0,
                               label=f"n={order}" if (zone==0 and b==0) else None)

    for ax in axs:
        ax.set_xlabel("Bloch wavevector κP")
        ax.set_ylabel("Bloch frequency ωP")
        ax.grid(alpha=.3)
    for ax in axs:
        ax.set_xlim(0, 3)
        ax.set_ylim(-2, -0.5)
    axs[0].legend(fontsize='small', ncols=2)
    plt.show()

def plot_fibonacci_combo_ABBA_kp_vs_w(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                         omega_min=-10, omega_max=10, n_omega=20001,
                         zone_rep=6,
                         title_prefix='Subluminal'):
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, axs = plt.subplots(1,2,figsize=(12,5),tight_layout=True)
    palette = plt.cm.tab10.colors

    for idx, order in enumerate(order_list):
        color = palette[idx % len(palette)]
        kappa, P = kappa_and_mask_ABBA(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)

        for ax, comp, ttl in zip(axs, [np.real, np.imag], ["Re κP","Im κP"]):
            if idx == 0:
                ax.set_title(f"{ttl}  vs Bloch ω —  (v={v})-ABBA")

            for b in range(2):
                base = comp(kappa[:,b])
                for zone in range(-zone_rep, zone_rep+1):
                    kz   = base + 2*np.pi*zone / P
                    ωlab = omegas + v*kz
                    ax.scatter(kz*P, ωlab, c=[color], s=2, marker='o',
                               alpha=0.35 if zone else 1.0,
                               label=f"n={order}" if (zone==0 and b==0) else None)

    for ax in axs:
        ax.set_xlabel("Bloch wavevector κP")
        ax.set_ylabel("Bloch frequency ω")
        ax.grid(alpha=.3)

    k_min, k_max = -np.pi, np.pi
    for ax in axs:
        ax.set_xlim(k_min, k_max)
        ax.set_ylim(k_min*v, k_max*v)

    axs[0].legend(fontsize='small', ncols=2)
    plt.show()

def plot_gaps_only_ABBA_kp_vs_w(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                                omega_min=-10, omega_max=10, n_omega=20001,
                                zone_rep=6, tol_kP=1e-6, stride=3, ms=2.2,
                                title_prefix='Only gaps (κP vs ω)'):
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, ax = plt.subplots(1, 1, figsize=(8.6, 5.0), tight_layout=True)
    palette = plt.cm.tab10.colors

    for idx, order in enumerate(order_list):
        color = palette[idx % len(palette)]
        kappa, P = kappa_and_mask_ABBA(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)

        for b in range(2):
            imkP = np.abs(np.imag(kappa[:, b])) * P
            mask = (imkP > tol_kP)
            if not np.any(mask):
                continue

            idxs = np.flatnonzero(mask)[::max(1, stride)]
            if idxs.size == 0:
                continue

            k_re = np.real(kappa[:, b])

            for zone in range(-zone_rep, zone_rep + 1):
                kz   = k_re[idxs] + 2*np.pi*zone / P
                wlab = omegas[idxs] + v * kz
                ax.plot(kz * P, wlab, '.', ms=ms, color=color,
                        alpha=0.28 if zone else 0.9,
                        label=(f"n={order}" if (b == 0 and zone == 0) else None))

    ax.set_title(f"{title_prefix}  (v={v})")
    ax.set_xlabel(r"Bloch wavevector $\kappa P$")
    ax.set_ylabel(r"Bloch frequency $\omega$")
    ax.grid(alpha=0.3)
    ax.legend(fontsize='small', ncols=2)

    k_min, k_max = -np.pi, np.pi
    ax.set_xlim(k_min, k_max)
    ax.set_ylim(k_min * v, k_max * v)

    plt.show()
