import numpy as np
import matplotlib.pyplot as plt
import itertools
from typing import Tuple
from collections import namedtuple
from matplotlib.collections import LineCollection
from tqdm import tqdm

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
    if toprint:
        print(A, B, D, sqrtBD)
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

def transfer_matrix(omega, eps1, mu1, eps2, mu2, L1, L2, v):
    lam1_1, lam1_2, *_ = lambdas_homogeneous(np.array([omega]), eps1, mu1, v)[:, 0]
    lam2_1, lam2_2, *_ = lambdas_homogeneous(np.array([omega]), eps2, mu2, v)[:, 0]
    MR1 = M_region(eps1, mu1, omega, v)
    MR2 = M_region(eps2, mu2, omega, v)
    MP1 = M_propagation(lam1_1, lam1_2, L1)
    MP2 = M_propagation(lam2_1, lam2_2, L2)

    return MR2 @ MP2 @ np.linalg.inv(MR2) @ MR1 @ MP1 @ np.linalg.inv(MR1)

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