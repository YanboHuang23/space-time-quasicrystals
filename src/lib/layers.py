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

v = .4
eps1, mu1 = 1.0, 1.0
eps2, mu2 = 2.0, 1.0
L1, L2 = .5, .5
P = L1 + L2
system = {
    'mu1': mu1,'mu2': mu2, 'eps1': eps1, 'eps2': eps2,
    'L1': L1, 'L2': L2, 'v': v
}

def fib_string(n):
    """fibonacci sequence string"""
    s0, s1 = 'B','A'
    if n==0: return s0
    if n==1: return s1
    for _ in range(2, n+1): s0, s1 = s1, s1+s0
    return s1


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
        lj = layers[j]
        M = (P_layer(omega, lj) @ M)
    return M


def build_layers_copy(order, eps1, mu1, L1, eps2, mu2, L2, v):
    """build layer use the copy way"""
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


