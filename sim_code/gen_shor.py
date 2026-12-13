"""Shor-family circuits: N=15 compiled order finding, Cuccaro adder + Clifford+T Toffoli,
Beauregard QFT modular adder / controlled multiplier, Shor discrete-log over Z_17^*."""
import math
import numpy as np
from qc import *


def ket(s):
    return '$\\ket{%s}$' % s


# ======================================================================================
# 1. Shor order finding for N = 15, a = 7: fully compiled, Fredkin + CNOT + QFT^dagger
# ======================================================================================
def shor15():
    N, a = 15, 7
    labels = ['$c_{%d}:\\ket{0}$' % j for j in range(4)] + \
             ['$w_{0}:\\ket{1}$'] + ['$w_{%d}:\\ket{0}$' % j for j in range(1, 4)]
    c = Circuit(labels)
    C = [0, 1, 2, 3]
    W = [4, 5, 6, 7]
    for q in C:
        c.h(q)
    c.gap()
    # controlled-U_7 : x -> 7x mod 15  =  complement( rotate-left-by-3 ) on the 4-bit work register
    c.begin_group('$\\Lambda_{c_0}(U_{7})$', 'above')
    c.swap(W[0], W[1], [C[0]]); c.swap(W[1], W[2], [C[0]]); c.swap(W[2], W[3], [C[0]])
    for q in W:
        c.cx(C[0], q)
    c.end_group(wires=(0, 7))
    c.gap(); c.gap()
    # controlled-U_7^2 = U_4 : x -> 4x mod 15 = rotate-left-by-2
    c.begin_group('$\\Lambda_{c_1}(U_{4})$', 'below')
    c.swap(W[0], W[2], [C[1]]); c.swap(W[1], W[3], [C[1]])
    c.end_group(wires=(1, 7))
    c.gap(); c.gap()
    c.begin_group('$\\QFT_{16}^{\\dagger}$', 'above')
    qft_ops(c, [3, 2, 1, 0], inverse=True)
    c.end_group(wires=(0, 3))
    c.barrier()
    for q in C:
        c.meas(q)
    return c


def verify_shor15(c):
    st = c.simulate([0, 0, 0, 0, 1, 0, 0, 0])
    p = probs_on(st, [3, 2, 1, 0])
    # also check the work register stays in the orbit {1,7,4,13}
    pw = probs_on(st, [7, 6, 5, 4])
    orb = {int(i): float(v) for i, v in enumerate(pw) if v > 1e-9}
    # exhaustive check of U_7 semantics on all x in 1..14 (build circuit with c0 = 1, c1 = 1 separately)
    ok = True
    for x in range(1, 15):
        for (c0, c1, mult) in [(1, 0, 7), (0, 1, 4), (1, 1, 28), (0, 0, 1)]:
            cc = Circuit(c.labels)
            for op in c.ops:
                if op.kind == 'MEAS' or (op.name == 'H') or op.label.startswith('R_') or op.kind == 'SWAP' and not op.ctrls:
                    pass
            # only the arithmetic part: ops that touch the work register
            arith = [op for op in c.ops if any(w >= 4 for w in op.wires())]
            init = [c0, c1, 0, 0] + [(x >> k) & 1 for k in range(4)]
            st2 = c.simulate(init, ops=arith)
            idx = np.argwhere(abs(st2) > 0.5)[0]
            res = sum(int(idx[4 + k]) << k for k in range(4))
            ok &= (res == (x * mult) % 15)
    return {'prob_y': {int(i): round(float(v), 6) for i, v in enumerate(p) if v > 1e-9},
            'work_orbit': orb, 'arith_ok': bool(ok)}


# ======================================================================================
# 2. Cuccaro ripple-carry adder and Clifford+T Toffoli
# ======================================================================================
def maj(c, cc, b, a):
    c.cx(a, b); c.cx(a, cc); c.ccx(cc, b, a)


def uma(c, cc, b, a):
    c.ccx(cc, b, a); c.cx(a, cc); c.cx(cc, b)


def maj_uma_gadgets():
    m = Circuit(['$c$', '$b$', '$a$'])
    maj(m, 0, 1, 2)
    u = Circuit(['$c$', '$b$', '$a$'])
    uma(u, 0, 1, 2)
    return m, u


def cuccaro4():
    labels = ['$c_{0}$']
    for i in range(4):
        labels += ['$b_{%d}$' % i, '$a_{%d}$' % i]
    labels += ['$z$']
    c = Circuit(labels)
    cw = [0] + [2 + 2 * i for i in range(4)]          # carry wires: c0, a0, a1, a2, a3 -> positions of a_i
    bw = [1 + 2 * i for i in range(4)]
    aw = [2 + 2 * i for i in range(4)]
    z = 9
    prev = 0
    for i in range(4):
        maj(c, prev, bw[i], aw[i]); prev = aw[i]
    c.cx(aw[3], z)
    for i in range(3, -1, -1):
        prev = 0 if i == 0 else aw[i - 1]
        uma(c, prev, bw[i], aw[i])
    return c


def verify_cuccaro(c):
    bad = 0
    for cin in (0, 1):
        for a in range(16):
            for b in range(16):
                init = [cin]
                for i in range(4):
                    init += [(b >> i) & 1, (a >> i) & 1]
                init += [0]
                st = c.simulate(init)
                idx = np.argwhere(abs(st) > .5)[0]
                bo = sum(int(idx[1 + 2 * i]) << i for i in range(4))
                ao = sum(int(idx[2 + 2 * i]) << i for i in range(4))
                zo = int(idx[9]); co = int(idx[0])
                tot = a + b + cin
                if not (bo == tot % 16 and zo == tot // 16 and ao == a and co == cin):
                    bad += 1
    return {'cases': 2 * 256, 'failures': bad}


def toffoli_clifford_t():
    c = Circuit(['$a$', '$b$', '$t$'])
    A, B, T = 0, 1, 2
    c.h(T); c.cx(B, T); c.tdg(T); c.cx(A, T); c.t(T); c.cx(B, T); c.tdg(T); c.cx(A, T)
    c.t(B); c.t(T); c.h(T); c.cx(A, B); c.t(A); c.tdg(B); c.cx(A, B)
    return c


def verify_toffoli(c):
    U = np.zeros((8, 8), complex)
    for x in range(8):
        init = [(x >> 2) & 1, (x >> 1) & 1, x & 1]
        U[:, x] = c.simulate(init).reshape(-1)
    ref = np.eye(8, dtype=complex)
    ref[[6, 7]] = ref[[7, 6]]
    return {'matches_CCX_up_to_global_phase': bool(abs(abs(np.trace(ref.conj().T @ U)) - 8) < 1e-9),
            'T_count': c.counts()['T']}


# ======================================================================================
# 3. Beauregard QFT modular adder and controlled modular multiplier (N = 15)
# ======================================================================================
def qft_matrix(nq):
    Nn = 2 ** nq
    return np.array([[np.exp(2j * np.pi * x * y / Nn) for x in range(Nn)] for y in range(Nn)]) / math.sqrt(Nn)


def phi_add_matrix(a, nq):
    Nn = 2 ** nq
    return np.diag([np.exp(2j * np.pi * a * y / Nn) for y in range(Nn)])


def modadd_ops(c, a, N, ctrls, b, anc, primitive, dagger=False, tag=None):
    """Beauregard's (doubly) controlled modular adder in the Fourier basis.
       b = list of wires msb-first (n+1 qubits), anc = flag wire. Operates on QFT|b>."""
    nb = len(b)
    msb = b[0]

    def padd(val, cs, sign=+1):
        if primitive:
            for i, w in enumerate(b):
                th = sign * 2 * math.pi * val * 2 ** (nb - 1 - i) / 2 ** nb
                c.p(w, th, 'P', ctrls=cs)
        else:
            lab = '\\phi\\mathrm{ADD}%s(%s)' % ('^{\\dagger}' if sign < 0 else '', val)
            c.box(b, phi_add_matrix(sign * val, nb), lab, ctrls=cs)

    def qft(inv):
        if primitive:
            qft_ops(c, b, inverse=inv)
        else:
            M = qft_matrix(nb)
            c.box(b, M.conj().T if inv else M, '\\QFT^{\\dagger}' if inv else '\\QFT')

    steps = []
    padd(a, ctrls, +1)           # 1
    padd(N, [], -1)              # 2
    qft(True)                    # 3
    c.cx(msb, anc)               # 4
    qft(False)                   # 5
    padd(N, [anc], +1)           # 6
    padd(a, ctrls, -1)           # 7
    qft(True)                    # 8
    c.x(msb); c.cx(msb, anc); c.x(msb)   # 9
    qft(False)                   # 10
    padd(a, ctrls, +1)           # 11


def beauregard_adder_circuit(a, N, primitive, with_qft=True):
    nb = 5
    labels = ['$c_{1}$', '$c_{2}$'] + ['$b_{%d}$' % (nb - 1 - i) for i in range(nb)] + ['$\\mathrm{flag}$']
    c = Circuit(labels)
    b = list(range(2, 2 + nb))
    anc = 2 + nb
    if with_qft:
        if primitive:
            qft_ops(c, b)
        else:
            c.box(b, qft_matrix(nb), '\\QFT')
    c.begin_group('Fourier-space modular adder $\\mathrm{ADD}_{N}(a)$', 'above')
    modadd_ops(c, a, N, [0, 1], b, anc, primitive)
    c.end_group(wires=(0, anc))
    if with_qft:
        if primitive:
            qft_ops(c, b, inverse=True)
        else:
            c.box(b, qft_matrix(nb).conj().T, '\\QFT^{\\dagger}')
    return c


def verify_beauregard(N=15):
    nb = 5
    bad = 0
    tot = 0
    for primitive in (True, False):
        for a in range(N):
            c = beauregard_adder_circuit(a, N, primitive)
            for c1 in (0, 1):
                for c2 in (0, 1):
                    for b0 in range(N):
                        init = [c1, c2] + [(b0 >> (nb - 1 - i)) & 1 for i in range(nb)] + [0]
                        st = c.simulate(init)
                        idx = np.argwhere(abs(st) > 0.9)
                        tot += 1
                        if len(idx) != 1:
                            bad += 1; continue
                        idx = idx[0]
                        bo = sum(int(idx[2 + i]) << (nb - 1 - i) for i in range(nb))
                        exp = (b0 + a) % N if (c1 and c2) else b0
                        if not (bo == exp and idx[7] == 0 and idx[0] == c1 and idx[1] == c2):
                            bad += 1
    return {'cases': tot, 'failures': bad}


def zoom_phi_add(nb=5):
    c = Circuit(['$b_{%d}$' % (nb - 1 - i) for i in range(nb)])
    for i in range(nb):
        c.add(Op('U', [i], [], 'P(2\\pi a/2^{%d})' % (i + 1), P_(0)))
    return c


def zoom_qft5():
    c = Circuit(['$b_{%d}$' % (4 - i) for i in range(5)])
    qft_ops(c, list(range(5)))
    return c


def modadd_unitary(a, N):
    """64x64 unitary on (b[5 qubits], flag) of the controlled-on branch of ModAdd (controls = 1)."""
    nb = 5
    c = Circuit(['b%d' % i for i in range(nb)] + ['f'])
    modadd_ops(c, a, N, [], list(range(nb)), nb, primitive=True)
    U = np.zeros((64, 64), complex)
    for col in range(64):
        init = [(col >> (5 - k)) & 1 for k in range(6)]
        U[:, col] = c.simulate(init).reshape(-1)
    return U


def multiplier15(a=7, N=15):
    ainv = pow(a, -1, N)
    labels = ['$c$'] + ['$x_{%d}$' % (3 - i) for i in range(4)] + \
             ['$b_{%d}$' % (4 - i) for i in range(5)] + ['$\\mathrm{flag}$']
    c = Circuit(labels)
    X = {j: 4 - j for j in range(4)}                 # x_j row
    Bq = list(range(5, 10))                          # b4..b0 rows
    anc = 10
    bw = Bq + [anc]
    cache = {}

    def U(d):
        if d not in cache:
            cache[d] = modadd_unitary(d, N)
        return cache[d]

    def qftb(inv):
        M = qft_matrix(5)
        c.box(Bq, M.conj().T if inv else M, '\\QFT^{\\dagger}' if inv else '\\QFT')

    c.begin_group('$\\Lambda_{c}\\mathrm{CMULT}(a)$: $b\\leftarrow b+ax \\bmod N$', 'above')
    qftb(False)
    for j in range(4):
        d = (a * 2 ** j) % N
        c.box(bw, U(d), '+%d' % d, ctrls=[0, X[j]])
    qftb(True)
    c.end_group(wires=(0, anc))
    c.gap()
    c.begin_group('controlled swap $x\\leftrightarrow b_{3\\ldots0}$', 'above')
    for k in range(4):
        c.swap(X[k], Bq[4 - k], [0])
    c.end_group(wires=(0, 9))
    c.gap()
    c.begin_group('$\\Lambda_{c}\\mathrm{CMULT}(a^{-1})^{\\dagger}$: $b\\leftarrow b-a^{-1}x \\bmod N$', 'above')
    qftb(False)
    for j in range(3, -1, -1):
        d = (ainv * 2 ** j) % N
        c.box(bw, U(d).conj().T, '-%d' % d, ctrls=[0, X[j]])
    qftb(True)
    c.end_group(wires=(0, anc))
    return c


def verify_multiplier(c, a=7, N=15):
    bad = 0
    tot = 0
    for cc in (0, 1):
        for x in range(0, 15):
            init = [cc] + [(x >> (3 - i)) & 1 for i in range(4)] + [0] * 5 + [0]
            st = c.simulate(init)
            idx = np.argwhere(abs(st) > 0.9)
            tot += 1
            if len(idx) != 1:
                bad += 1; continue
            idx = idx[0]
            xo = sum(int(idx[1 + i]) << (3 - i) for i in range(4))
            bo = sum(int(idx[5 + i]) << (4 - i) for i in range(5))
            exp = (a * x) % N if cc else x
            if not (xo == exp and bo == 0 and idx[10] == 0):
                bad += 1
    return {'cases': tot, 'failures': bad}


# ======================================================================================
# 4. Shor for the discrete logarithm over Z_17^*   (toy for ECDLP: group law = modular product)
# ======================================================================================
def mult_perm(m, p, nq):
    Nn = 2 ** nq
    M = np.zeros((Nn, Nn))
    for v in range(Nn):
        w = (v * m) % p if 1 <= v < p else v
        M[w, v] = 1
    return M


def dlp17(g=3, s=11, p=17):
    h = pow(g, s, p)
    labels = ['$x_{%d}:\\ket{0}$' % (3 - i) for i in range(4)] + ['$y_{%d}:\\ket{0}$' % (3 - i) for i in range(4)] + \
             ['$\\gamma_{4}:\\ket{0}$', '$\\gamma_{3}:\\ket{0}$', '$\\gamma_{2}:\\ket{0}$', '$\\gamma_{1}:\\ket{0}$',
              '$\\gamma_{0}:\\ket{1}$']
    c = Circuit(labels)
    G = list(range(8, 13))
    for q in range(8):
        c.h(q)
    c.gap()
    c.begin_group('$\\ket{x,y,1}\\mapsto\\ket{x,y,g^{x}h^{y}}$', 'above')
    for j in range(4):
        m = pow(g, 2 ** j, p)
        c.box(G, mult_perm(m, p, 5), '\\times %d' % m, ctrls=[3 - j])
    for j in range(4):
        m = pow(h, 2 ** j, p)
        c.box(G, mult_perm(m, p, 5), '\\times %d' % m, ctrls=[7 - j])
    c.end_group(wires=(0, 12))
    c.gap()
    F = qft_matrix(4).conj().T
    c.box([0, 1, 2, 3], F, '\\QFT^{\\dagger}_{16}')
    c.box([4, 5, 6, 7], F, '\\QFT^{\\dagger}_{16}')
    c.barrier()
    for q in range(8):
        c.meas(q)
    return c, h


def verify_dlp(c, g=3, s=11, p=17):
    init = [0] * 12 + [1]
    st = c.simulate(init)
    pu = probs_on(st, [0, 1, 2, 3, 4, 5, 6, 7])      # index = u*16 + v
    support = {(int(i) // 16, int(i) % 16): float(v) for i, v in enumerate(pu) if v > 1e-9}
    ok = all((v - s * u) % 16 == 0 for (u, v) in support)
    rec = set()
    for (u, v) in support:
        if u % 2 == 1:
            rec.add((v * pow(u, -1, 16)) % 16)
    return {'n_outcomes': len(support), 'min_p': min(support.values()), 'max_p': max(support.values()),
            'relation_v_eq_s_u_mod16': bool(ok), 'recovered_s_from_odd_u': sorted(rec)}


def zoom_qft4_inv():
    c = Circuit(['$x_{%d}$' % (3 - i) for i in range(4)])
    qft_ops(c, [0, 1, 2, 3], inverse=True)
    return c


if __name__ == '__main__':
    c = shor15(); print(verify_shor15(c), c.counts(), c.depth())
    c = cuccaro4(); print(verify_cuccaro(c), c.counts())
    t = toffoli_clifford_t(); print(verify_toffoli(t), t.counts())
    print(verify_beauregard())
    m = multiplier15(); print(verify_multiplier(m), m.counts())
    d, h = dlp17(); print(h, verify_dlp(d), d.counts())
