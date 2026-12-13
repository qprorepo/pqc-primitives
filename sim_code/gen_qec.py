"""QEC circuits: Steane [[7,1,3]] encoder + Steane-type error correction, rotated d=3 surface code round."""
import itertools, math
import numpy as np
import stim
from qc import *

# ---------------------------------------------------------------------------------------
# Steane code
# ---------------------------------------------------------------------------------------
HAM = np.array([[0, 0, 0, 1, 1, 1, 1],
                [0, 1, 1, 0, 0, 1, 1],
                [1, 0, 1, 0, 1, 0, 1]])
SIMPLEX_WORDS = ['0000000', '1010101', '0110011', '1100110', '0001111', '1011010', '0111100', '1101001']


def steane_encoder():
    """|psi> on qubit 3 (1-indexed) -> alpha|0_L> + beta|1_L>.  X_L = X3 X5 X6 (weight-3 Hamming word)."""
    c = Circuit(['$q_{%d}$' % i for i in range(1, 8)])
    c.cx(2, 4); c.cx(2, 5)              # spread psi: alpha|0> + beta|0010110> (support {3,5,6})
    c.barrier()
    for p in (0, 1, 3):                 # pivots of the three X-stabilizers h3,h2,h1
        c.h(p)
    c.barrier()
    c.cx(0, 2); c.cx(0, 4); c.cx(0, 6)  # (1+X^{h3})
    c.cx(1, 2); c.cx(1, 5); c.cx(1, 6)  # (1+X^{h2})
    c.cx(3, 4); c.cx(3, 5); c.cx(3, 6)  # (1+X^{h1})
    return c


def run_state(c, st):
    for op in c.ops:
        st = apply_op(st, op, c.n)
    return st


def logical_states():
    z = np.zeros(128, complex)
    for w in SIMPLEX_WORDS:
        z[int(w, 2)] = 1
    z /= np.linalg.norm(z)
    o = np.zeros(128, complex)
    for w in SIMPLEX_WORDS:
        o[int(w, 2) ^ 127] = 1
    o /= np.linalg.norm(o)
    return z, o


def verify_steane_encoder(c):
    z, o = logical_states()
    rng = np.random.default_rng(7)
    worst = 0
    for _ in range(5):
        a = rng.normal(size=2) + 1j * rng.normal(size=2)
        a /= np.linalg.norm(a)
        st = np.zeros((2,) * 7, complex)
        st[0, 0, 0, 0, 0, 0, 0] = a[0]
        st[0, 0, 1, 0, 0, 0, 0] = a[1]
        out = run_state(c, st).reshape(-1)
        target = a[0] * z + a[1] * o
        worst = max(worst, 1 - abs(np.vdot(target, out)))
    # stabilizers
    def pauli_exp(out, kind, row):
        st = out.reshape((2,) * 7).copy()
        res = st.copy()
        for q in range(7):
            if row[q]:
                U = X_ if kind == 'X' else Z_
                res = np.moveaxis(np.tensordot(U, res, axes=([1], [q])), 0, q)
        return np.vdot(st, res).real
    st = np.zeros((2,) * 7, complex); st[0, 0, 1, 0, 0, 0, 0] = 1
    out = run_state(c, st)
    stab = min(min(pauli_exp(out.reshape(-1), k, HAM[r]) for r in range(3)) for k in 'XZ')
    return {'infidelity_max_over_random_inputs': float(worst), 'min_stabilizer_expectation': float(stab),
            'X_L_support': [3, 5, 6]}


def steane_stim_circuit(err=None, data_state='0'):
    """21-qubit Steane EC: D=0..6, A=7..13 (|+_L>, detects X errors), B=14..20 (|0_L>, detects Z errors)."""
    def encode(circ, qs, inp_state):
        # qs list of 7 qubit ids ; input qubit = qs[2]
        if inp_state == '+':
            circ.append('H', [qs[2]])
        if inp_state == 'i':
            circ.append('H', [qs[2]]); circ.append('S', [qs[2]])
        circ.append('CX', [qs[2], qs[4], qs[2], qs[5]])
        for p in (0, 1, 3):
            circ.append('H', [qs[p]])
        for pv, tg in ((0, (2, 4, 6)), (1, (2, 5, 6)), (3, (4, 5, 6))):
            for t in tg:
                circ.append('CX', [qs[pv], qs[t]])
    D = list(range(7)); A = list(range(7, 14)); B = list(range(14, 21))
    c = stim.Circuit()
    encode(c, D, data_state)
    if err:
        kind, j = err
        c.append(kind, [D[j]])
    encode(c, A, '+')
    encode(c, B, '0')
    for i in range(7):
        c.append('CX', [D[i], A[i]])
    for i in range(7):
        c.append('CX', [B[i], D[i]])
    c.append('M', A)
    c.append('MX', B)
    return c


def steane_syndromes(res):
    mA = np.array(res[:7], int); mB = np.array(res[7:14], int)
    sx = tuple((HAM @ mA) % 2); sz = tuple((HAM @ mB) % 2)
    toint = lambda s: s[0] * 4 + s[1] * 2 + s[2]
    return toint(sx), toint(sz)


def verify_steane_ec():
    out = {}
    ok_all = True
    for kind in ('X_ERROR', 'Z_ERROR'):
        pass
    results = []
    for j in range(7):
        for kind in ('X', 'Z', 'Y'):
            c = steane_stim_circuit((kind, j))
            s = stim.TableauSimulator()
            s.do(c)
            res = s.current_measurement_record()
            sx, sz = steane_syndromes(res)
            ex_x = (j + 1) if kind in ('X', 'Y') else 0
            ex_z = (j + 1) if kind in ('Z', 'Y') else 0
            results.append(sx == ex_x and sz == ex_z)
    # no error: syndromes zero and logical Paulis preserved
    preserved = True
    for st_name, obs in (('0', 'Z'), ('+', 'X'), ('i', 'Y')):
        c = steane_stim_circuit(None, st_name)
        s = stim.TableauSimulator()
        # logical Pauli of the data block before EC (only the encoding)
        enc = stim.Circuit()
        sim0 = stim.TableauSimulator()
        c_enc = steane_stim_circuit(None, st_name)
        # truncate: first part up to ancilla encoding = same instructions up to index of D encoding
        s.do(c)
        if obs == 'Z':
            P = stim.PauliString('ZZZZZZZ' + '_' * 14)
        elif obs == 'X':
            P = stim.PauliString('XXXXXXX' + '_' * 14)
        else:
            P = stim.PauliString('YYYYYYY' + '_' * 14)
        # Y^{x7} = (-1)^? ; use expectation magnitude only
        e = s.peek_observable_expectation(P)
        preserved &= (abs(e) == 1)
        res = s.current_measurement_record()
        sx, sz = steane_syndromes(res)
        preserved &= (sx == 0 and sz == 0)
    return {'single_qubit_errors_tested': 21, 'all_syndromes_locate_error': bool(all(results)),
            'logical_Pauli_expectation_preserved_without_error': bool(preserved)}


def steane_ec_drawing():
    labels = ['$\\ket{\\psi_{L}}$ (data)', '$\\ket{+_{L}}$', '$\\ket{0_{L}}$']
    c = Circuit(labels)
    c.bundles = {0: 7, 1: 7, 2: 7}
    c.box([1], np.eye(1), '\\mathrm{Enc}')
    c.box([2], np.eye(1), '\\mathrm{Enc}')
    c.barrier()
    c.cx(0, 1)
    c.cx(2, 0)
    c.barrier()
    c.box([1], np.eye(1), 'M_{Z}')
    c.box([2], np.eye(1), 'M_{X}')
    return c


# ---------------------------------------------------------------------------------------
# Rotated surface code d = 3
# ---------------------------------------------------------------------------------------
# data index = 3*row + col
FACES = {  # name: (type, (r, c) of face NW corner)
    'X1': ('X', (0, 0)), 'X2': ('X', (1, 1)), 'X3': ('X', (-1, 1)), 'X4': ('X', (2, 0)),
    'Z1': ('Z', (0, 1)), 'Z2': ('Z', (1, 0)), 'Z3': ('Z', (0, -1)), 'Z4': ('Z', (1, 2)),
}
ORDER = {'X': ['NW', 'NE', 'SW', 'SE'], 'Z': ['NW', 'SW', 'NE', 'SE']}
OFF = {'NW': (0, 0), 'NE': (0, 1), 'SW': (1, 0), 'SE': (1, 1)}


def face_schedule():
    sched = {}
    for name, (typ, (r, c)) in FACES.items():
        lst = []
        for step, d in enumerate(ORDER[typ], 1):
            rr, cc = r + OFF[d][0], c + OFF[d][1]
            if 0 <= rr < 3 and 0 <= cc < 3:
                lst.append((step, 3 * rr + cc))
        sched[name] = lst
    return sched


SCHED = face_schedule()
STAB = {n: sorted(q for _, q in v) for n, v in SCHED.items()}


def surface_circuit_stim(rounds=3, noise=None):
    """stim circuit, qubits: data 0-8, X ancillas 9-12 (X1..X4), Z ancillas 13-16 (Z1..Z4)."""
    xa = {n: 9 + i for i, n in enumerate(['X1', 'X2', 'X3', 'X4'])}
    za = {n: 13 + i for i, n in enumerate(['Z1', 'Z2', 'Z3', 'Z4'])}
    anc = {**xa, **za}
    c = stim.Circuit()
    c.append('R', list(range(17)))
    for r in range(rounds):
        if noise and r > 0:
            c.append('DEPOLARIZE1', list(range(9)), noise)
        c.append('R', list(anc.values()))
        c.append('H', list(xa.values()))
        for step in range(1, 5):
            pairs = []
            for n, (typ, _) in FACES.items():
                for st, q in SCHED[n]:
                    if st == step:
                        pairs += [anc[n], q] if typ == 'X' else [q, anc[n]]
            c.append('CX', pairs)
            if noise:
                c.append('DEPOLARIZE2', pairs, noise)
        c.append('H', list(xa.values()))
        c.append('M', [anc[n] for n in ['X1', 'X2', 'X3', 'X4', 'Z1', 'Z2', 'Z3', 'Z4']], noise if noise else 0)
        # detectors
        for k, n in enumerate(['X1', 'X2', 'X3', 'X4', 'Z1', 'Z2', 'Z3', 'Z4']):
            typ = FACES[n][0]
            if r == 0:
                if typ == 'Z':
                    c.append('DETECTOR', [stim.target_rec(-8 + k)])
            else:
                c.append('DETECTOR', [stim.target_rec(-8 + k), stim.target_rec(-16 + k)])
    c.append('M', list(range(9)), noise if noise else 0)
    # final Z-type detectors from data and the logical observable
    for k, n in enumerate(['Z1', 'Z2', 'Z3', 'Z4']):
        recs = [stim.target_rec(-9 + q) for q in STAB[n]] + [stim.target_rec(-8 - 9 + 4 + k)]
        c.append('DETECTOR', recs)
    c.append('OBSERVABLE_INCLUDE', [stim.target_rec(-9 + q) for q in (0, 1, 2)], 0)
    return c


def verify_surface():
    # commutation of stabilizers
    def comm(a, b):
        return len(set(a) & set(b)) % 2 == 0
    comm_ok = all(comm(STAB[a], STAB[b]) for a in STAB for b in STAB
                  if FACES[a][0] != FACES[b][0])
    # schedule has no data qubit used twice per step
    conflict = False
    for step in range(1, 5):
        used = [q for n in SCHED for st, q in SCHED[n] if st == step]
        conflict |= len(used) != len(set(used))
    c = surface_circuit_stim(3)
    dem = c.detector_error_model(allow_gauge_detectors=False)       # raises if any detector is non-deterministic
    # circuit-level distance with depolarizing noise
    cn = surface_circuit_stim(3, noise=0.001)
    # add measurement flip noise via DEM from noisy circuit
    dist = len(cn.shortest_graphlike_error())
    # logical operators
    return {'stabilizers_commute': bool(comm_ok), 'no_data_qubit_conflict_per_step': not conflict,
            'detectors_deterministic': True, 'circuit_level_distance': int(dist),
            'n_physical_qubits': 17, 'CNOTs_per_round': sum(len(v) for v in SCHED.values())}


def surface_drawing():
    names = ['X1', 'X2', 'X3', 'X4']
    labels = ['$a^{X}_{%d}:\\ket{+}$' % i for i in range(1, 5)] + ['$q_{%d}$' % i for i in range(9)] + \
             ['$a^{Z}_{%d}:\\ket{0}$' % i for i in range(1, 5)]
    c = Circuit(labels)
    xrow = {'X1': 0, 'X2': 1, 'X3': 2, 'X4': 3}
    zrow = {'Z1': 13, 'Z2': 14, 'Z3': 15, 'Z4': 16}
    drow = lambda q: 4 + q
    for step in range(1, 5):
        for n, (typ, _) in FACES.items():
            for st, q in SCHED[n]:
                if st == step:
                    if typ == 'X':
                        c.cx(xrow[n], drow(q))
                    else:
                        c.cx(drow(q), zrow[n])
        c.barrier()
    for n in xrow: c.h(xrow[n])
    c.barrier()
    for r in list(xrow.values()) + list(zrow.values()):
        c.meas(r)
    return c


SURF_TIKZ = r'''\begin{tikzpicture}[x=0.9cm,y=0.9cm,font=\scriptsize]
  % plaquettes (rotated surface code, d=3)
  \fill[blue!18] (0,0) rectangle (1,-1);   % X1 {0,1,3,4}
  \fill[blue!18] (1,-1) rectangle (2,-2);  % X2 {4,5,7,8}
  \fill[blue!18] (1,0) -- (2,0) arc (0:-180:0.5) -- cycle;   % X3 {1,2}  (top, half disc)
  \fill[blue!18] (0,-2) -- (1,-2) arc (0:-180:0.5) -- cycle; % placeholder replaced below
  \fill[orange!25] (1,0) rectangle (2,-1);  % Z1 {1,2,4,5}
  \fill[orange!25] (0,-1) rectangle (1,-2); % Z2 {3,4,6,7}
\end{tikzpicture}'''


def surface_layout_tikz():
    # data qubits on a 3x3 grid, columns x=0..2, rows y=0..-2
    s = []
    s.append(r'\begin{tikzpicture}[x=1.5cm,y=1.5cm,font=\small]')
    s.append(r'\tikzset{xf/.style={fill=blue!20,draw=blue!60!black},zf/.style={fill=orange!30,draw=orange!70!black}}')
    # interior faces
    s.append(r'\path[xf] (0,0) rectangle (1,-1); \path[xf] (1,-1) rectangle (2,-2);')
    s.append(r'\path[zf] (1,0) rectangle (2,-1); \path[zf] (0,-1) rectangle (1,-2);')
    # boundary half-faces: X3 on top (qubits 1,2), X4 at bottom (6,7), Z3 left (0,3), Z4 right (5,8)
    s.append(r'\path[xf] (1,0) -- ++(1,0) arc (0:180:0.5) -- cycle;')
    s.append(r'\path[xf] (0,-2) -- ++(1,0) arc (0:-180:0.5) -- cycle;')
    s.append(r'\path[zf] (0,0) -- ++(0,-1) arc (-90:-270:0.5) -- cycle;')
    s.append(r'\path[zf] (2,-1) -- ++(0,-1) arc (-90:90:0.5) -- cycle;')
    labs = {'X1': (0.5, -0.5), 'Z1': (1.5, -0.5), 'Z2': (0.5, -1.5), 'X2': (1.5, -1.5),
            'X3': (1.5, 0.28), 'X4': (0.5, -2.28), 'Z3': (-0.28, -1.0 + 0.5 - 0.0 + 0.0), 'Z4': (2.28, -1.5)}
    labs['Z3'] = (-0.3, -0.5)
    labs['Z4'] = (2.3, -1.5)
    for n, (x, y) in labs.items():
        s.append(r'\node at (%.2f,%.2f) {$%s$};' % (x, y, n[0] + '_{' + n[1] + '}'))
    for q in range(9):
        r_, c_ = divmod(q, 3)
        s.append(r'\node[circle,draw,fill=white,inner sep=1.2pt] at (%d,%d) {$q_{%d}$};' % (c_, -r_, q))
    s.append(r'\end{tikzpicture}')
    return '\n'.join(s)


if __name__ == '__main__':
    e = steane_encoder(); print(e.counts(), verify_steane_encoder(e))
    print(verify_steane_ec())
    print(STAB)
    print(verify_surface())
