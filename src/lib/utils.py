import numpy as np
import sympy as sp
import matplotlib.pyplot as plt
import itertools
from typing import Tuple
from collections import namedtuple
from matplotlib.collections import LineCollection
from scipy.linalg import inv

v = .4
eps1, mu1 = 1.0, 1.0
eps2, mu2 = 2.0, 1.0
L1, L2 = .5, .5
P = L1 + L2
system = {
    'mu1': mu1,'mu2': mu2, 'eps1': eps1, 'eps2': eps2,
    'L1': L1, 'L2': L2, 'v': v
}

def get_AMatrix(eps, mu, v):
    """According to the calculation on my overleaf, write ABD"""
    denom = v**2 * mu * eps - 1
    A = eps * v * mu / denom
    B = eps / denom
    D = mu / denom
    return A, B, D


def M_propagation_1(lam1, lam2, L):
    """propagation matrix"""
    exp1 = np.exp(lam1 * L)
    exp2 = np.exp(lam2 * L)
    M = np.zeros((len(exp1), 2, 2), dtype=complex)
    M[:, 0, 0] = exp1
    M[:, 1, 1] = exp2
    return M


def get_AMatrix_time(eps, mu, v):
    """write ABD in time model"""
    denom = v**2 * mu * eps - 1
    A = v / denom
    B = v**2 * eps / denom
    D = v**2 * mu / denom
    return A, B, D


def get_AMatrix_rot(eps, mu, v):
    """write ABD in rotate model"""
    denom = 1- v**2 * mu * eps
    A2 = (v + v*mu*eps) / denom
    B2 = eps * (1 + v**2)  / denom
    D2 = mu  * (1 + v**2)  / denom
    return A2, B2, D2


def MR(eps, mu, v):
    """write rigion matrix"""
    _, B, D = get_AMatrix(eps, mu, v)
    s = np.sqrt(B*D)
    return np.array([[B - v*eps*s,  B + v*eps*s],
                     [s - v*mu *B, -s - v*mu *B]], dtype=complex)
