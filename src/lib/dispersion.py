import numpy as np
import sympy as sp
import matplotlib.pyplot as plt
import itertools
from typing import Tuple
from collections import namedtuple
from matplotlib.collections import LineCollection
from scipy.linalg import inv
from ._legacy import *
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

def get_eigen(eps, mu, omega,v):
    """get eigenvector"""
    A, B, D = get_AMatrix(eps, mu,v)
    lam_plus = -1j * omega * (A + np.sqrt(B * D))
    lam_minus = -1j * omega * (A - np.sqrt(B * D))
    v_plus = np.array([B, np.sqrt(B * D)])
    v_minus = np.array([B, -np.sqrt(B * D)])
    return lam_plus, lam_minus, v_plus, v_minus


def lambdas_homogeneous(omega, eps, mu, v):
    """get lambdas"""
    A, B, D = get_AMatrix(eps, mu, v)
    sqrtBD = np.sqrt(B * D)
    lam_plus = -1j * omega * (A + sqrtBD)
    lam_minus = -1j * omega * (A - sqrtBD)
    return np.vstack([lam_plus, lam_minus])


def bloch_kappa(omega, eps1, mu1, eps2, mu2, L1, L2, v):
    M = transfer_matrix(omega, eps1, mu1, eps2, mu2, L1, L2, v)
    eigvals = np.linalg.eigvals(M)
    return 1j * np.log(eigvals) / (L1 + L2) # Is actually k


def bloch_kappa_1(omega, eps1, mu1, eps2, mu2, L1, L2, v):
    M = transfer_matrix_1(omega, eps1, mu1, eps2, mu2, L1, L2, v)
    eigvals = np.linalg.eigvals(M)
    return eigvals # just eigvals

def get_eigen_time(eps, mu, kappa, v):
    """get eigenvector for time system"""
    A, B, D = get_AMatrix_time(eps, mu, v)
    sqrtBD = np.sqrt(B * D)
    lam_p = -1j * kappa * (A + sqrtBD)
    lam_m = -1j * kappa * (A - sqrtBD)
    v_p = np.array([B,  sqrtBD])
    v_m = np.array([B, -sqrtBD])
    return lam_p, lam_m, v_p, v_m


def lambdas_homogeneous_time(kappa, eps, mu, v):
    """get lambdas for time system"""
    A, B, D = get_AMatrix_time(eps, mu, v)
    sqrtBD = np.sqrt(B * D)
    lam_p = -1j * kappa * (A + sqrtBD)
    lam_m = -1j * kappa * (A - sqrtBD)
    return np.vstack([lam_p, lam_m])


def bloch_Omega_time(kappa_list, eps1, mu1, eps2, mu2, t1, t2, v):
    P = t1 + t2
    Ω = np.zeros((len(kappa_list), 2), dtype=complex)
    for i, κ in enumerate(kappa_list):
        Mtot   = transfer_matrix_time(κ, eps1, mu1, eps2, mu2, t1, t2, v)
        vals   = np.linalg.eigvals(Mtot)
        Ω[i,:] = 1j * np.log(vals) / P
    return Ω


def get_eigen_rot(eps, mu, Omega, v):
    """get eigenvector for rotate system"""
    A2, B2, D2 = get_AMatrix_rot(eps, mu, v)
    sqrtBD = np.sqrt(B2 * D2)
    lam_p  = -1j * Omega * (A2 + sqrtBD)
    lam_m  = -1j * Omega * (A2 - sqrtBD)
    return lam_p, lam_m


def transfer_matrix_rot(Omega, eps1, mu1, eps2, mu2, alpha1, alpha2, v):
    lam1_p, lam1_m = get_eigen_rot(eps1, mu1, Omega, v)
    lam2_p, lam2_m = get_eigen_rot(eps2, mu2, Omega, v)
    MR1 = M_region_rot(eps1, mu1, Omega, v)
    MR2 = M_region_rot(eps2, mu2, Omega, v)
    MP1 = M_propagation_rot(lam1_p, lam1_m, alpha1)
    MP2 = M_propagation_rot(lam2_p, lam2_m, alpha2)
    return np.linalg.inv(MR1) @ MR2 @ MP2 @ np.linalg.inv(MR2) @ MR1 @ MP1


def kappa_and_mask(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v, tol_im=1e-6):
    """For normal fibonacci"""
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
    kappa = -1j * np.log(eigs) / P # kappa is actually k
    return kappa,P

def kappa_and_mask_copy(order, omegas, eps1, mu1, L1, eps2, mu2, L2, v, tol_im=1e-6):
    """For copy fibonacci, also will be symmertry"""
    layers = build_layers_copy(order, eps1, mu1, L1, eps2, mu2, L2, v)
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
    kappa = -1j * np.log(eigs) / P # kappa is actually k
    return kappa,P
