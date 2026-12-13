"""Grover circuits: (i) key search against a 2-round toy SPN (GF(16) S-box),
(ii) Grover for a multivariate-quadratic (MQ) system over F2."""
import itertools, math, random
import numpy as np
from qc import *


# ---------------------------------------------------------------------------------------
# GF(16) arithmetic (x^4 + x + 1) and the inversion S-box
# ---------------------------------------------------------------------------------------
def gf16_mul(a, b):
    r = 0
    for i in range(4):
        if (b >> i) & 1:
            r ^= a << i
    for i in range(7, 3, -1):
        if (r >> i) & 1:
            r ^= 0b10011 << (i - 4)
    return r


SBOX = [0] * 16
for _x in range(1, 16):
    for _y in range(1, 16):
        if gf16_mul(_x, _y) == 1:
            SBOX[_x] = _y


def anf(truth, nbits):
    a = list(truth)
    for i in range(nbits):
        for x in range(1 << nbits):
            if (x >> i) & 1:
                a[x] ^= a[x ^ (1 << i)]
    return a


SBOX_ANF = [anf([(SBOX[x] >> j) & 1 for x in range(16)], 4) for j in range(4)]


def rotl4(k):
    return ((k << 1) | (k >> 3)) & 15


def cipher(p, k):
    s = SBOX[p ^ k]
    s ^= rotl4(k)
    v = SBOX[s]
    return v ^ k


def pick_instance():
    for p in range(1, 16):
        for k in (0b1011, 0b0110, 0b1101, 0b0011, 0b1110, 0b0101, 0b1001, 0b0111, 0b1010, 0b1100, 0b0100, 0b0010, 0b0001, 0b1000, 0b1111, 0):
            c = cipher(p, k)
            if sum(1 for kk in range(16) if cipher(p, kk) == c) == 1:
                return p, k, c
    raise RuntimeError


def sbox_ops(c, src, dst):
    """out-of-place S(src)->dst by ANF: monomial of degree d -> d-controlled X into dst bit j."""
    for j in range(4):
        for m in range(16):
            if SBOX_ANF[j][m]:
                ctr = [src[i] for i in range(4) if (m >> i) & 1]
                c.x(dst[j], ctr)


# ---------------------------------------------------------------------------------------
def grover_key_circuit(p, c_target):
    labels = ['$k_{%d}$' % i for i in range(4)] + ['$u_{%d}$' % i for i in range(4)] + \
             ['$s_{%d}$' % i for i in range(4)] + ['$v_{%d}$' % i for i in range(4)]
    return Circuit(labels)


def build_key_search(p, ctext, iters, draw_oracle_only=False):
    K = [0, 1, 2, 3]; U = [4, 5, 6, 7]; S = [8, 9, 10, 11]; V = [12, 13, 14, 15]
    # ---- compute block ----
    comp = Circuit(['$k_{%d}$:' % i + '' for i in range(4)] + ['$u_{%d}$' % i for i in range(4)] +
                   ['$s_{%d}$' % i for i in range(4)] + ['$v_{%d}$' % i for i in range(4)])
    for i in range(4):
        comp.cx(K[i], U[i])
        if (p >> i) & 1:
            comp.x(U[i])
    comp.barrier()
    sbox_ops(comp, U, S)
    comp.barrier()
    for i in range(4):
        comp.cx(K[(i - 1) % 4], S[i])
    comp.barrier()
    sbox_ops(comp, S, V)
    comp.barrier()
    for i in range(4):
        comp.cx(K[i], V[i])
    compute_ops = list(comp.ops)
    # ---- full circuit with iterations ----
    full = Circuit(list(comp.labels))
    for q in K:
        full.h(q)

    def mark(circ):
        for i in range(4):
            if not (ctext >> i) & 1:
                circ.x(V[i])
        circ.z(V[3], [V[0], V[1], V[2]])
        for i in range(4):
            if not (ctext >> i) & 1:
                circ.x(V[i])

    def diffuser(circ):
        for q in K: circ.h(q)
        for q in K: circ.x(q)
        circ.z(K[3], [K[0], K[1], K[2]])
        for q in K: circ.x(q)
        for q in K: circ.h(q)

    for _ in range(iters):
        full.ops += [Op(o.kind, o.tgts, o.ctrls, o.label, o.mat) for o in compute_ops]
        mark(full)
        full.ops += [Op(o.kind, o.tgts, o.ctrls, o.label, o.mat) for o in reversed(compute_ops)]
        diffuser(full)
    return comp, full


def verify_key_search(full, p, ctext, kstar, iters):
    st = full.simulate()
    pk = probs_on(st, [3, 2, 1, 0])     # index = k3 k2 k1 k0 = key value
    anc = probs_on(st, list(range(4, 16)))
    th = math.asin(1 / 4)
    return {'P_marked_key': float(pk[kstar]), 'P_theory': math.sin((2 * iters + 1) * th) ** 2,
            'ancilla_clean': float(anc[0]), 'argmax_key': int(np.argmax(pk)), 'kstar': kstar}


def sbox_circuit():
    c = Circuit(['$x_{%d}$' % i for i in range(4)] + ['$S(x)_{%d}$' % i for i in range(4)])
    sbox_ops(c, [0, 1, 2, 3], [4, 5, 6, 7])
    return c


def key_block_drawing(p):
    c = Circuit(['$k_{%d}$' % i for i in range(4)] + ['$u_{%d}$' % i for i in range(4)] +
                ['$s_{%d}$' % i for i in range(4)] + ['$v_{%d}$' % i for i in range(4)])
    K = [0, 1, 2, 3]; U = [4, 5, 6, 7]; S = [8, 9, 10, 11]; V = [12, 13, 14, 15]
    for i in range(4):
        c.cx(K[i], U[i])
        if (p >> i) & 1:
            c.x(U[i])
    c.barrier()
    c.box(U + S, np.eye(1), '\\mathrm{S}')
    c.barrier()
    for i in range(4):
        c.cx(K[(i - 1) % 4], S[i])
    c.barrier()
    c.box(S + V, np.eye(1), '\\mathrm{S}')
    c.barrier()
    for i in range(4):
        c.cx(K[i], V[i])
    return c


def key_iteration_drawing(iters):
    """block-level drawing of one Grover iteration (boxes are labels only)."""
    labels = ['$k_{%d}$' % i for i in range(4)] + ['$\\mathrm{anc}$']
    c = Circuit(labels)
    c.bundles = {4: 12}
    for q in range(4):
        c.h(q)
    c.gap()
    c.begin_group('Grover iteration $G$ (repeat $\\times %d$)' % iters, 'above')
    c.box([0, 1, 2, 3, 4], np.eye(1), 'U_{E}')
    c.box([4], np.eye(1), '\\mathrm{Z}_{c}')
    c.box([0, 1, 2, 3, 4], np.eye(1), 'U_{E}^{\\dagger}')
    c.barrier()
    for q in range(4): c.h(q)
    for q in range(4): c.x(q)
    c.z(3, [0, 1, 2])
    for q in range(4): c.x(q)
    for q in range(4): c.h(q)
    c.end_group(wires=(0, 4))
    c.gap()
    for q in range(4):
        c.meas(q)
    return c


# =======================================================================================
# MQ system over F2
# =======================================================================================
def random_mq(n, m, seed):
    rnd = random.Random(seed)
    polys = []
    for _ in range(m):
        quad = [(a, b) for a in range(n) for b in range(a + 1, n) if rnd.random() < 0.38]
        lin = [a for a in range(n) if rnd.random() < 0.5]
        const = rnd.randint(0, 1)
        polys.append((quad, lin, const))
    return polys


def eval_poly(poly, x):
    quad, lin, const = poly
    v = const
    for a, b in quad:
        v ^= ((x >> a) & 1) & ((x >> b) & 1)
    for a in lin:
        v ^= (x >> a) & 1
    return v


def pick_mq(n=5, m=5):
    for seed in range(1, 5000):
        polys = random_mq(n, m, seed)
        sols = [x for x in range(2 ** n) if all(eval_poly(P, x) == 0 for P in polys)]
        nq = sum(len(P[0]) for P in polys)
        if len(sols) == 1 and 8 <= nq <= 14 and all(len(P[0]) >= 1 for P in polys):
            return seed, polys, sols[0]
    raise RuntimeError


def poly_str(P, names):
    quad, lin, const = P
    t = ['%s%s' % (names[a], names[b]) for a, b in quad] + [names[a] for a in lin] + (['1'] if const else [])
    return ' + '.join(t) if t else '0'


def build_mq(polys, n, m, iters):
    X = list(range(n)); Y = list(range(n, n + m))
    labels = ['$x_{%d}$' % i for i in range(n)] + ['$y_{%d}$' % j for j in range(m)]
    comp = Circuit(labels)
    for j, (quad, lin, const) in enumerate(polys):
        for a, b in quad:
            comp.ccx(X[a], X[b], Y[j])
        for a in lin:
            comp.cx(X[a], Y[j])
        if const:
            comp.x(Y[j])
        comp.barrier()
    compute_ops = list(comp.ops)
    full = Circuit(list(labels))
    for q in X:
        full.h(q)

    def mark(circ):
        for q in Y: circ.x(q)
        circ.z(Y[-1], Y[:-1])
        for q in Y: circ.x(q)

    def diffuser(circ):
        for q in X: circ.h(q)
        for q in X: circ.x(q)
        circ.z(X[-1], X[:-1])
        for q in X: circ.x(q)
        for q in X: circ.h(q)

    for _ in range(iters):
        full.ops += [Op(o.kind, o.tgts, o.ctrls, o.label, o.mat) for o in compute_ops]
        mark(full)
        full.ops += [Op(o.kind, o.tgts, o.ctrls, o.label, o.mat) for o in reversed(compute_ops)]
        diffuser(full)
    return comp, full


def verify_mq(full, n, m, sol, iters):
    st = full.simulate()
    px = probs_on(st, list(range(n - 1, -1, -1)))      # index = x_{n-1}..x_0
    anc = probs_on(st, list(range(n, n + m)))
    th = math.asin(1 / math.sqrt(2 ** n))
    return {'P_solution': float(px[sol]), 'P_theory': math.sin((2 * iters + 1) * th) ** 2,
            'ancilla_clean': float(anc[0]), 'argmax': int(np.argmax(px)), 'solution': sol}


def mq_iteration_drawing(n, m, iters):
    labels = ['$x_{%d}$' % i for i in range(n)] + ['$y_{%d}$' % j for j in range(m)]
    c = Circuit(['$x_{%d}$' % i for i in range(n)] + ['$\\mathrm{anc}$'])
    c.bundles = {n: m}
    for q in range(n): c.h(q)
    c.gap()
    c.begin_group('Grover iteration $G$ (repeat $\\times %d$)' % iters, 'above')
    c.box(list(range(n + 1)), np.eye(1), 'U_{P}')
    c.box([n], np.eye(1), '\\mathrm{Z}_{0}')
    c.box(list(range(n + 1)), np.eye(1), 'U_{P}^{\\dagger}')
    c.barrier()
    for q in range(n): c.h(q)
    for q in range(n): c.x(q)
    c.z(n - 1, list(range(n - 1)))
    for q in range(n): c.x(q)
    for q in range(n): c.h(q)
    c.end_group(wires=(0, n))
    c.gap()
    for q in range(n): c.meas(q)
    return c


if __name__ == '__main__':
    p, k, ct = pick_instance()
    print('instance p,k*,c', p, k, ct, 'SBOX', SBOX)
    comp, full = build_key_search(p, ct, 3)
    print(full.counts(), comp.counts(), comp.depth())
    print(verify_key_search(full, p, ct, k, 3))
    seed, polys, sol = pick_mq()
    print('mq seed', seed, 'sol', sol, [poly_str(P, ['x0', 'x1', 'x2', 'x3', 'x4']) for P in polys])
    comp, full = build_mq(polys, 5, 5, 4)
    print(comp.counts(), full.counts())
    print(verify_mq(full, 5, 5, sol, 4))
