"""Entanglement-based QKD circuits: E91/CHSH Bell-test round (with optional intercept-resend Eve)
and a three-party GHZ (Mermin) test circuit."""
import math
import numpy as np
from qc import *


def chsh_circuit(eve=False):
    labels = ['$r_{a}$', '$A$', '$B$', '$r_{b}$'] + (['$E$'] if eve else [])
    c = Circuit(labels)
    ra, A, B, rb = 0, 1, 2, 3
    E = 4
    c.h(ra); c.h(rb)                     # QRNG setting bits
    c.h(A); c.cx(A, B)                   # |Phi+>
    if eve:
        c.begin_group('', 'below')
        c.cx(B, E)
        c.end_group(wires=(2, 4))
    c.barrier()
    c.ry(A, math.pi / 2, 'R_{y}(\\pi/2)^{\\dagger}', ctrls=[ra])
    c.ops[-1].mat = RY_(-math.pi / 2)     # a=1: measure along theta=pi/2 -> apply RY(-pi/2)
    c.ry(B, -math.pi / 4, 'R_{y}(\\pi/4)^{\\dagger}')
    c.ops[-1].mat = RY_(-math.pi / 4)
    c.ry(B, math.pi / 2, 'R_{y}(\\pi/2)', ctrls=[rb])
    c.barrier()
    for q in (ra, A, B, rb):
        c.meas(q)
    return c


def verify_chsh(c, eve=False):
    n = c.n
    st = c.simulate()
    p = probs_on(st, [0, 3, 1, 2])           # index = a b A B
    p = p.reshape(2, 2, 2, 2)
    E = {}
    for a in (0, 1):
        for b in (0, 1):
            pab = p[a, b].sum()
            E[(a, b)] = float(sum(((-1) ** (A ^ B)) * p[a, b, A, B] for A in (0, 1) for B in (0, 1)) / pab)
    S = E[(0, 0)] + E[(0, 1)] + E[(1, 0)] - E[(1, 1)]
    return {'E': {'%d%d' % k: round(v, 6) for k, v in E.items()}, 'S': float(S),
            'S_tsirelson': 2 * math.sqrt(2), 'S_Eve_bound_sqrt2': math.sqrt(2)}


def ghz_mermin_circuit():
    labels = ['$s_{1}$', '$G_{1}$', '$s_{2}$', '$G_{2}$', '$s_{3}$', '$G_{3}$']
    c = Circuit(labels)
    s = [0, 2, 4]; g = [1, 3, 5]
    for q in s:
        c.h(q)
    c.h(g[0]); c.cx(g[0], g[1]); c.cx(g[0], g[2])
    c.barrier()
    for i in range(3):
        c.add(Op('U', [g[i]], [s[i]], 'S^{\\dagger}', S_.conj().T))
        c.h(g[i])
    c.barrier()
    for q in range(6):
        c.meas(q)
    return c


def verify_mermin(c):
    st = c.simulate()
    p = probs_on(st, [0, 2, 4, 1, 3, 5]).reshape(2, 2, 2, 2, 2, 2)
    def corr(s1, s2, s3):
        sub = p[s1, s2, s3]
        tot = sub.sum()
        return float(sum(((-1) ** (a ^ b ^ cc)) * sub[a, b, cc] for a in (0, 1) for b in (0, 1) for cc in (0, 1)) / tot)
    xxx, xyy, yxy, yyx = corr(0, 0, 0), corr(0, 1, 1), corr(1, 0, 1), corr(1, 1, 0)
    M = xxx - xyy - yxy - yyx
    return {'XXX': round(xxx, 6), 'XYY': round(xyy, 6), 'YXY': round(yxy, 6), 'YYX': round(yyx, 6),
            'Mermin': round(M, 6), 'classical_bound': 2}


if __name__ == '__main__':
    c = chsh_circuit(False); print(c.counts(), verify_chsh(c))
    c = chsh_circuit(True); print(c.counts(), verify_chsh(c, True))
    m = ghz_mermin_circuit(); print(m.counts(), verify_mermin(m))
