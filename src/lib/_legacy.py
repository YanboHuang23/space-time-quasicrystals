import numpy as np
import matplotlib.pyplot as plt
import itertools
from typing import Tuple
from collections import namedtuple
from matplotlib.collections import LineCollection
from scipy.linalg import inv

clrs = plt.rcParams["axes.prop_cycle"].by_key()["color"]

v = .4
eps1, mu1 = 1.0, 1.0
eps2, mu2 = 2.0, 1.0
L1, L2 = .5, .5
P = L1 + L2
system = {
    'mu1': mu1,'mu2': mu2, 'eps1': eps1, 'eps2': eps2,
    'L1': L1, 'L2': L2, 'v': v
}

Layer = namedtuple("Layer", ["eps", "mu", "L", "v", "tag"])
Layer = namedtuple("Layer", ["eps","mu","L","v"])

def reorder_columns(arr):
    for i in range(1, len(arr)):
        arr[i] = arr[i][list(
            min(
                itertools.permutations(range(arr.shape[1])),
                key=lambda p: np.sum(np.abs(arr[i][list(p)] - arr[i - 1]) ** 2)
            )
        )]
    return arr


def get_AMatrix(eps, mu, v):
    denom = v**2 * mu * eps - 1
    A = eps * v * mu / denom
    B = eps / denom
    D = mu / denom
    return A, B, D


def get_eigen(eps, mu, omega,v):
    A, B, D = get_AMatrix(eps, mu,v)
    lam_plus = -1j * omega * (A + np.sqrt(B * D))
    lam_minus = -1j * omega * (A - np.sqrt(B * D))
    v_plus = np.array([B, np.sqrt(B * D)])
    v_minus = np.array([B, -np.sqrt(B * D)])
    return lam_plus, lam_minus, v_plus, v_minus


def lambdas_homogeneous(omega, eps, mu, v):
    A, B, D = get_AMatrix(eps, mu, v)
    sqrtBD = np.sqrt(B * D)
    lam_plus = -1j * omega * (A + sqrtBD)
    lam_minus = -1j * omega * (A - sqrtBD)
    return np.vstack([lam_plus, lam_minus])


def M_region(eps, mu, omega, v):
    A, B, D = get_AMatrix(eps, mu,v)
    sqrtBD = np.sqrt(B * D)
    MR = np.array([
        [B - v * eps * sqrtBD, B + v * eps * sqrtBD],
        [sqrtBD - v * mu * B, -sqrtBD - v * mu * B]
    ])
    return MR.astype(complex)


def M_region_1(eps, mu, omega, v):
    omega = np.atleast_1d(omega)
    A, B, D = get_AMatrix(eps, mu, v)
    sqrtBD = np.sqrt(B * D)
    ones = np.ones_like(omega)
    MR = np.empty((len(omega), 2, 2), dtype=complex)
    MR[:, 0, 0] = B - v * eps * sqrtBD
    MR[:, 0, 1] = B + v * eps * sqrtBD
    MR[:, 1, 0] = sqrtBD - v * mu * B
    MR[:, 1, 1] = -sqrtBD - v * mu * B
    return MR


def M_propagation(lam1, lam2, L):
    val1 = np.exp(lam1 * L)
    val2 = np.exp(lam2 * L)

    if isinstance(val1, np.ndarray):
        val1 = val1.flatten()[0]
    if isinstance(val2, np.ndarray):
        val2 = val2.flatten()[0]

    return np.diag([val1, val2])


def M_propagation_1(lam1, lam2, L):
    exp1 = np.exp(lam1 * L)
    exp2 = np.exp(lam2 * L)
    M = np.zeros((len(exp1), 2, 2), dtype=complex)
    M[:, 0, 0] = exp1
    M[:, 1, 1] = exp2
    return M


def colorline(x, y, z=None, cmap='viridis', norm=plt.Normalize(0.0, 1.0), linewidth=1.5):
    z = np.asarray(z) if z is not None else y
    points = np.array([x, y]).T.reshape(-1, 1, 2)
    segments = np.concatenate([points[:-1], points[1:]], axis=1)
    lc = LineCollection(segments, cmap=cmap, norm=norm)
    lc.set_array(z)
    lc.set_linewidth(linewidth)
    return lc


def transfer_matrix(omega,eps1,mu1,eps2,mu2,L1,L2,v):
    lam1_1, lam1_2, *_ = lambdas_homogeneous(np.array([omega]),eps1, mu1, v)[:, 0]
    lam2_1, lam2_2, *_ = lambdas_homogeneous(np.array([omega]),eps2, mu2, v)[:, 0]
    MR1 = M_region(eps1, mu1, omega,v)
    MR2 = M_region(eps2, mu2, omega,v)
    MP1 = M_propagation(lam1_1, lam1_2, L1)
    MP2 = M_propagation(lam2_1, lam2_2, L2)

    return np.linalg.inv(MR1) @ MR2 @ MP2 @ np.linalg.inv(MR2) @ MR1 @ MP1 


def transfer_matrix_1(omega, eps1, mu1, eps2, mu2, L1, L2, v):
    lam1_1, lam1_2, *_ = lambdas_homogeneous(omega, eps1, mu1, v)  # shape = (2, N)
    lam2_1, lam2_2, *_ = lambdas_homogeneous(omega, eps2, mu2, v)

    MR1 = M_region_1(eps1, mu1, omega, v)  # shape = (N, 2, 2)
    MR2 = M_region_1(eps2, mu2, omega, v)
    MP1 = M_propagation_1(lam1_1, lam1_2, L1)
    MP2 = M_propagation_1(lam2_1, lam2_2, L2)

    inv_MR1 = np.linalg.inv(MR1)
    inv_MR2 = np.linalg.inv(MR2)

    # Batch matrix multiplication
    step1 = MR1 @ MP1
    step2 = step1 @ inv_MR1
    step3 = step2 @ MR2
    step4 = step3 @ MP2
    result = step4 @ inv_MR2

    return result

def bloch_kappa(omega, eps1, mu1, eps2, mu2, L1, L2, v):
    M = transfer_matrix(omega, eps1, mu1, eps2, mu2, L1, L2, v)
    eigvals = np.linalg.eigvals(M)
    return 1j * np.log(eigvals) / (L1 + L2)


def bloch_kappa_1(omega, eps1, mu1, eps2, mu2, L1, L2, v):
    M = transfer_matrix_1(omega, eps1, mu1, eps2, mu2, L1, L2, v)
    eigvals = np.linalg.eigvals(M)
    return eigvals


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

def get_AMatrix_time(eps, mu, v):
    denom = v**2 * mu * eps - 1
    A = v / denom
    B = v**2 * eps / denom
    D = v**2 * mu / denom
    return A, B, D


def get_eigen_time(eps, mu, kappa, v):
    A, B, D = get_AMatrix_time(eps, mu, v)
    sqrtBD = np.sqrt(B * D)
    lam_p = -1j * kappa * (A + sqrtBD)
    lam_m = -1j * kappa * (A - sqrtBD)
    v_p = np.array([B,  sqrtBD])
    v_m = np.array([B, -sqrtBD])
    return lam_p, lam_m, v_p, v_m


def lambdas_homogeneous_time(kappa, eps, mu, v):
    A, B, D = get_AMatrix_time(eps, mu, v)
    sqrtBD = np.sqrt(B * D)
    lam_p = -1j * kappa * (A + sqrtBD)
    lam_m = -1j * kappa * (A - sqrtBD)
    return np.vstack([lam_p, lam_m])


def M_region_time(eps, mu, kappa, v):
    A, B, D = get_AMatrix_time(eps, mu, v)
    sqrtBD = np.sqrt(B * D)
    MR = np.array([
        [B - v*eps*sqrtBD, B + v*eps*sqrtBD],
        [sqrtBD - v*mu*B, - sqrtBD - v*mu*B]
    ], dtype=complex)
    return MR


def M_propagation_time(lam1, lam2, t):
    return np.diag([np.exp(lam1 * t), np.exp(lam2 * t)])


def transfer_matrix_time(kappa, eps1, mu1, eps2, mu2, t1, t2, v):
    lam1_p, lam1_m = lambdas_homogeneous_time(kappa, eps1, mu1, v)[:,0]
    lam2_p, lam2_m = lambdas_homogeneous_time(kappa, eps2, mu2, v)[:,0]
    MR1 = M_region_time(eps1, mu1, kappa, v)
    MR2 = M_region_time(eps2, mu2, kappa, v)
    MP1 = M_propagation_time(lam1_p, lam1_m, t1)
    MP2 = M_propagation_time(lam2_p, lam2_m, t2)
    return np.linalg.inv(MR1) @ MR2 @ MP2 @ np.linalg.inv(MR2) @ MR1 @ MP1 


def bloch_Omega_time(kappa_list, eps1, mu1, eps2, mu2, t1, t2, v):
    P = t1 + t2
    Ω = np.zeros((len(kappa_list), 2), dtype=complex)
    for i, κ in enumerate(kappa_list):
        Mtot   = transfer_matrix_time(κ, eps1, mu1, eps2, mu2, t1, t2, v)
        vals   = np.linalg.eigvals(Mtot)
        Ω[i,:] = 1j * np.log(vals) / P
    return Ω


def get_AMatrix_rot(eps, mu, v):
    denom = 1- v**2 * mu * eps
    A2 = (v + v*mu*eps) / denom
    B2 = eps * (1 + v**2)  / denom
    D2 = mu  * (1 + v**2)  / denom
    return A2, B2, D2


def get_eigen_rot(eps, mu, Omega, v):
    A2, B2, D2 = get_AMatrix_rot(eps, mu, v)
    sqrtBD = np.sqrt(B2 * D2)
    lam_p  = -1j * Omega * (A2 + sqrtBD)
    lam_m  = -1j * Omega * (A2 - sqrtBD)
    return lam_p, lam_m


def M_region_rot(eps, mu, Omega, v):
    A2, B2, D2 = get_AMatrix_rot(eps, mu, v)
    sqrtBD = np.sqrt(B2 * D2)
    MR = np.array([
        [ B2 - v*eps*sqrtBD,    B2 + v*eps*sqrtBD],
        [ sqrtBD - v*mu*B2,  - (sqrtBD + v*mu*B2)]
    ], dtype=complex)
    return MR


def M_propagation_rot(lam1, lam2, alpha):
    return np.diag([np.exp(lam1*alpha), np.exp(lam2*alpha)])


def transfer_matrix_rot(Omega, eps1, mu1, eps2, mu2, alpha1, alpha2, v):
    lam1_p, lam1_m = get_eigen_rot(eps1, mu1, Omega, v)
    lam2_p, lam2_m = get_eigen_rot(eps2, mu2, Omega, v)
    MR1 = M_region_rot(eps1, mu1, Omega, v)
    MR2 = M_region_rot(eps2, mu2, Omega, v)
    MP1 = M_propagation_rot(lam1_p, lam1_m, alpha1)
    MP2 = M_propagation_rot(lam2_p, lam2_m, alpha2)
    return np.linalg.inv(MR1) @ MR2 @ MP2 @ np.linalg.inv(MR2) @ MR1 @ MP1


def fib_string(n):
    s0, s1 = 'B','A'
    if n==0: return s0
    if n==1: return s1
    for _ in range(2, n+1): s0, s1 = s1, s1+s0
    return s1


def MR(eps, mu, v):
    _, B, D = get_AMatrix(eps, mu, v)
    s = np.sqrt(B*D)
    return np.array([[B - v*eps*s,  B + v*eps*s],
                     [s - v*mu *B, -s - v*mu *B]], dtype=complex)


def P_layer(omega, lay: Layer):
    lam_p, lam_m = lambdas_homogeneous(np.array([omega]), lay.eps, lay.mu, lay.v)[:,0]
    M = MR(lay.eps, lay.mu, lay.v)
    return M @ np.diag(np.exp([lam_p*lay.L, lam_m*lay.L])) @ np.linalg.inv(M)


def build_layers(order, eps1, mu1, L1, eps2, mu2, L2, v):
    A = Layer(eps1, mu1, L1, v);  B = Layer(eps2, mu2, L2, v)
    raw = [A if ch=='A' else B for ch in fib_string(order)]
    merged = [raw[0]]
    for nxt in raw[1:]:
        cur = merged[-1]
        if (cur.eps,cur.mu,cur.v)==(nxt.eps,nxt.mu,nxt.v):
            merged[-1] = cur._replace(L=cur.L + nxt.L)
        else:
            merged.append(nxt)
    return merged


def monodromy_cell(omega, layers):
    M = np.eye(2, dtype=complex); N = len(layers)
    for j in range(N):
        lj, ln = layers[j], layers[(j+1)%N]
        M = (P_layer(omega, lj) @ M)
    return M


def kappa_and_mask(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v, tol_im=1e-6):
    layers = build_layers(order, eps1, mu1, L1, eps2, mu2, L2, v)
    P = sum(l.L for l in layers)

    eigs = []
    chi  = []
    for w in omegas:
        T = monodromy_cell(w, layers)
        eigs.append(np.linalg.eigvals(T))
        chi.append(0.5*np.trace(T)/np.sqrt(np.linalg.det(T)))  # for allowed mask
    eigs = np.array(eigs)
    chi  = np.array(chi)

    for i in range(1, len(eigs)):
        perm = min(itertools.permutations([0,1]),
                   key=lambda p: np.sum(np.abs(eigs[i,list(p)] - eigs[i-1])**2))
        eigs[i] = eigs[i, list(perm)]

    kappa = np.zeros_like(eigs, dtype=complex)
    kappa = -1j * np.log(eigs) / P
    return kappa,P


def plot_fibonacci_combo1(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                         omega_min=-10, omega_max=10, n_omega=2001,
                         zone_rep=6,
                         title_prefix='Subluminal'):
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


def plot_fibonacci_combo2(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                         omega_min=-10, omega_max=10, n_omega=2001,
                         zone_rep=6,
                         title_prefix='Subluminal'):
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
    k_min, k_max = -2*np.pi, 2*np.pi
    for ax in axs:
        ax.set_xlim(k_min, k_max)
        ax.set_ylim(k_min*v, k_max*v)
    axs[0].legend(fontsize='small', ncols=2)
    plt.show()


def plot_fibonacci_combo3(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                         omega_min=-10, omega_max=10, n_omega=2001,
                         zone_rep=6,
                         title_prefix='Subluminal'):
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
    k_min, k_max = -2*np.pi, 2*np.pi
    for ax in axs:
        ax.set_xlim(k_min, k_max)
        ax.set_ylim(k_min*v, k_max*v)
    axs[0].legend(fontsize='small', ncols=2)
    plt.show()


def build_layers_copy(order, eps1, mu1, L1, eps2, mu2, L2, v):
    A = Layer(eps1, mu1, L1, v);  B = Layer(eps2, mu2, L2, v)
    raw = [A if ch=='A' else B for ch in fib_string(order)]
    raw += [B if ch=='A' else A for ch in fib_string(order)]
    merged = [raw[0]]
    for nxt in raw[1:]:
        cur = merged[-1]
        if (cur.eps,cur.mu,cur.v)==(nxt.eps,nxt.mu,nxt.v):
            merged[-1] = cur._replace(L=cur.L + nxt.L)
        else:
            merged.append(nxt)
    return merged


def monodromy_cell1(omega, layers):
    M = np.eye(2, dtype=complex); N = len(layers)
    for j in range(N):
        lj = layers[j]
        M = (P_layer(omega, lj) @ M)
    return M

def kappa_and_mask1(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v, tol_im=1e-6):
    layers = build_layers_copy(order, eps1, mu1, L1, eps2, mu2, L2, v)
    P = sum(l.L for l in layers)
    eigs = []
    chi  = []
    for w in omegas:
        T = monodromy_cell1(w, layers)
        eigs.append(np.linalg.eigvals(T))
        chi.append(0.5*np.trace(T)/np.sqrt(np.linalg.det(T)))  # for allowed mask
    eigs = np.array(eigs)
    chi  = np.array(chi)
    for i in range(1, len(eigs)):
        perm = min(itertools.permutations([0,1]),
                   key=lambda p: np.sum(np.abs(eigs[i,list(p)] - eigs[i-1])**2))
        eigs[i] = eigs[i, list(perm)]

    kappa = np.zeros_like(eigs, dtype=complex)
    kappa = -1j * np.log(eigs) / P
    return kappa,P

def plot_fibonacci_combo4(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                         omega_min=-10, omega_max=10, n_omega=20001,
                         zone_rep=6,
                         title_prefix='Subluminal'):
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, axs = plt.subplots(1,2,figsize=(12,5),tight_layout=True)
    palette = plt.cm.tab10.colors
    kmax_all = 0.0

    for idx, order in enumerate(order_list):
        color = palette[idx % len(palette)]
        kappa, P = kappa_and_mask1(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)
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


def plot_fibonacci_combo5(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                         omega_min=-10, omega_max=10, n_omega=20001,
                         zone_rep=6,
                         title_prefix='Subluminal'):
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, axs = plt.subplots(1,2,figsize=(12,5),tight_layout=True)
    palette = plt.cm.tab10.colors
    kmax_all = 0.0

    for idx, order in enumerate(order_list):
        color = palette[idx % len(palette)]
        kappa, P = kappa_and_mask1(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)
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
    k_min, k_max = -2*np.pi, 2*np.pi
    for ax in axs:
        ax.set_xlim(k_min, k_max)
        ax.set_ylim(k_min*v, k_max*v)
    axs[0].legend(fontsize='small', ncols=2)
    plt.show()


def plot_fibonacci_combo6(order_list, v, eps1, mu1, L1, eps2, mu2, L2,
                         omega_min=-10, omega_max=10, n_omega=2001,
                         zone_rep=6,
                         title_prefix='Subluminal'):
    omegas = np.linspace(omega_min, omega_max, n_omega)
    fig, axs = plt.subplots(1,2,figsize=(12,5),tight_layout=True)
    palette = plt.cm.tab10.colors
    kmax_all = 0.0

    for idx, order in enumerate(order_list):
        color = palette[idx % len(palette)]
        kappa, P = kappa_and_mask1(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v)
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
    k_min, k_max = -2*np.pi, 2*np.pi
    for ax in axs:
        ax.set_xlim(k_min, k_max)
        ax.set_ylim(k_min*v, k_max*v)
    axs[0].legend(fontsize='small', ncols=2)
    plt.show()
