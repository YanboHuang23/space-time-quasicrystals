import numpy as np
import itertools
from typing import Tuple
from collections import namedtuple
from matplotlib.collections import LineCollection
from scipy.linalg import inv
from .layers import *
from .utils import *
from .dispersion import *

v = .4
eps1, mu1 = 1.0, 1.0
eps2, mu2 = 2.0, 1.0
L1, L2 = .5, .5
P = L1 + L2
system = {
    'mu1': mu1,'mu2': mu2, 'eps1': eps1, 'eps2': eps2,
    'L1': L1, 'L2': L2, 'v': v
}

def reorder_columns(arr):
    """Re-order columns so that adjacent ω points follow the same branch."""
    for i in range(1, len(arr)):
        arr[i] = arr[i][list(
            min(
                itertools.permutations(range(arr.shape[1])),
                key=lambda p: np.sum(np.abs(arr[i][list(p)] - arr[i - 1]) ** 2)
            )
        )]
    return arr


def M_region(eps, mu, omega, v):
    """write rigion matrix as complex"""
    A, B, D = get_AMatrix(eps, mu,v)
    sqrtBD = np.sqrt(B * D)
    MR = np.array([
        [B - v * eps * sqrtBD, B + v * eps * sqrtBD],
        [sqrtBD - v * mu * B, -sqrtBD - v * mu * B]
    ])
    return MR.astype(complex)


def M_region_1(eps, mu, omega, v):
    """write rigion matrix"""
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
    """propagation matrix"""
    val1 = np.exp(lam1 * L)
    val2 = np.exp(lam2 * L)

    if isinstance(val1, np.ndarray):
        val1 = val1.flatten()[0]
    if isinstance(val2, np.ndarray):
        val2 = val2.flatten()[0]

    return np.diag([val1, val2])


def transfer_matrix(omega,eps1,mu1,eps2,mu2,L1,L2,v):
    """transfer matrix"""
    lam1_1, lam1_2, *_ = lambdas_homogeneous(np.array([omega]),eps1, mu1, v)[:, 0]
    lam2_1, lam2_2, *_ = lambdas_homogeneous(np.array([omega]),eps2, mu2, v)[:, 0]
    MR1 = M_region(eps1, mu1, omega,v)
    MR2 = M_region(eps2, mu2, omega,v)
    MP1 = M_propagation(lam1_1, lam1_2, L1)
    MP2 = M_propagation(lam2_1, lam2_2, L2)

    return np.linalg.inv(MR1) @ MR2 @ MP2 @ np.linalg.inv(MR2) @ MR1 @ MP1 


def transfer_matrix_1(omega, eps1, mu1, eps2, mu2, L1, L2, v):
    """transfer matrix in shape (2,N)"""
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


def M_region_time(eps, mu, kappa, v):
    """write rigion matrix in time system"""
    A, B, D = get_AMatrix_time(eps, mu, v)
    sqrtBD = np.sqrt(B * D)
    MR = np.array([
        [B - v*eps*sqrtBD, B + v*eps*sqrtBD],
        [sqrtBD - v*mu*B, - sqrtBD - v*mu*B]
    ], dtype=complex)
    return MR


def M_propagation_time(lam1, lam2, t):
    """propagation matrix in time system"""
    return np.diag([np.exp(lam1 * t), np.exp(lam2 * t)])


def transfer_matrix_time(kappa, eps1, mu1, eps2, mu2, t1, t2, v):
    """transfer matrix in time system"""
    lam1_p, lam1_m = lambdas_homogeneous_time(kappa, eps1, mu1, v)[:,0]
    lam2_p, lam2_m = lambdas_homogeneous_time(kappa, eps2, mu2, v)[:,0]
    MR1 = M_region_time(eps1, mu1, kappa, v)
    MR2 = M_region_time(eps2, mu2, kappa, v)
    MP1 = M_propagation_time(lam1_p, lam1_m, t1)
    MP2 = M_propagation_time(lam2_p, lam2_m, t2)
    return np.linalg.inv(MR1) @ MR2 @ MP2 @ np.linalg.inv(MR2) @ MR1 @ MP1 


def M_region_rot(eps, mu, Omega, v):
    """write rigion matrix in rotated system"""
    A2, B2, D2 = get_AMatrix_rot(eps, mu, v)
    sqrtBD = np.sqrt(B2 * D2)
    MR = np.array([
        [ B2 - v*eps*sqrtBD,    B2 + v*eps*sqrtBD],
        [ sqrtBD - v*mu*B2,  - (sqrtBD + v*mu*B2)]
    ], dtype=complex)
    return MR


def M_propagation_rot(lam1, lam2, alpha):
    """propagation matrix in rotated system"""
    return np.diag([np.exp(lam1*alpha), np.exp(lam2*alpha)])


def P_layer(omega, lay: Layer):
    lam_p, lam_m = lambdas_homogeneous(np.array([omega]), lay.eps, lay.mu, lay.v)[:,0]
    M = MR(lay.eps, lay.mu, lay.v)
    return M @ np.diag(np.exp([lam_p*lay.L, lam_m*lay.L])) @ np.linalg.inv(M)

def mapped_string_ABBA(n):
    base = fib_string(n)
    return "".join(("AB" if ch == "A" else "BA") for ch in base)

def build_layers_ABBA(order, eps1, mu1, L1, eps2, mu2, L2, v):
    A = Layer(eps1, mu1, L1, v)
    B = Layer(eps2, mu2, L2, v)
    seq = mapped_string_ABBA(order)
    raw = [A if ch=='A' else B for ch in seq]
    merged = [raw[0]]
    for nxt in raw[1:]:
        cur = merged[-1]
        if (cur.eps,cur.mu,cur.v)==(nxt.eps,nxt.mu,nxt.v):
            merged[-1] = cur._replace(L=cur.L + nxt.L)
        else:
            merged.append(nxt)
    return merged

def T_supercell_ABBA(n, omega, eps1, mu1, L1, eps2, mu2, L2, v,):
    layers = build_layers_ABBA(n,eps1, mu1, L1, eps2, mu2, L2, v)
    if not layers:
        return np.eye(2, dtype=complex)
    T = np.eye(2, dtype=complex)
    for lay in layers:
        T = P_layer(omega, lay) @ T
    return T

def kappa_and_mask_ABBA(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v, tol_im=1e-6):
    layers = build_layers_ABBA(order, eps1, mu1, L1, eps2, mu2, L2, v)
    P = sum(l.L for l in layers)

    eigs = []
    chi  = []
    for w in omegas:
        T = monodromy_cell(w, layers)
        eigs.append(np.linalg.eigvals(T))
        chi.append(0.5*np.trace(T)/np.sqrt(np.linalg.det(T)))
    eigs = np.array(eigs)
    chi  = np.array(chi)

    for i in range(1, len(eigs)):
        perm = min(itertools.permutations([0,1]),
                   key=lambda p: np.sum(np.abs(eigs[i,list(p)] - eigs[i-1])**2))
        eigs[i] = eigs[i, list(perm)]

    kappa = -1j * np.log(eigs) / P
    return kappa, P
