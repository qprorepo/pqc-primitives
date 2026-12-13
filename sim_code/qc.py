"""
qc.py -- tiny circuit toolkit used for the new circuit figures.

One gate list drives THREE things, so a figure can never disagree with what was verified:
  1. a state-vector simulator (numpy) used to check the circuit numerically,
  2. gate / depth counters (resource table),
  3. a quantikz (LaTeX) emitter.
"""
import math
import numpy as np

I2 = np.eye(2, dtype=complex)
H_ = np.array([[1, 1], [1, -1]], dtype=complex) / math.sqrt(2)
X_ = np.array([[0, 1], [1, 0]], dtype=complex)
Y_ = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z_ = np.array([[1, 0], [0, -1]], dtype=complex)
S_ = np.diag([1, 1j]).astype(complex)
T_ = np.diag([1, np.exp(1j * math.pi / 4)]).astype(complex)


def P_(th):
    return np.diag([1, np.exp(1j * th)]).astype(complex)


def RY_(th):
    c, s = math.cos(th / 2), math.sin(th / 2)
    return np.array([[c, -s], [s, c]], dtype=complex)


class Op:
    def __init__(self, kind, tgts, ctrls=(), label=None, mat=None, tag=None, extra=None):
        self.kind = kind            # 'U' single-qubit, 'SWAP', 'BOX', 'MEAS'
        self.tgts = list(tgts)
        self.ctrls = list(ctrls)
        self.label = label          # LaTeX label for drawing
        self.mat = mat              # 2x2 for 'U', 2^k x 2^k for 'BOX'
        self.tag = tag
        self.extra = extra or {}
        self.name = self.extra.get('name', label)

    def wires(self):
        return self.ctrls + self.tgts


class Circuit:
    def __init__(self, labels):
        """labels: list of LaTeX strings for the left of each wire (also defines n)."""
        self.labels = list(labels)
        self.n = len(labels)
        self.ops = []
        self.groups = []            # (start_op_index, end_op_index, label, wires or None, pos)
        self.barriers = []          # op index before which a barrier is inserted
        self.gaps = []              # op index before which an empty column is inserted
        self.bundles = {}           # wire -> bundle size (drawn with \qwbundle)
        self.rstick = {}

    # ---------- construction helpers -------------------------------------------------
    def add(self, op):
        self.ops.append(op)
        return op

    def h(self, q, ctrls=()):
        return self.add(Op('U', [q], ctrls, 'H', H_))

    def x(self, q, ctrls=(), tag=None):
        return self.add(Op('U', [q], ctrls, 'X', X_, tag=tag))

    def cx(self, c, t):
        return self.x(t, [c])

    def ccx(self, c1, c2, t):
        return self.x(t, [c1, c2])

    def z(self, q, ctrls=()):
        return self.add(Op('U', [q], ctrls, 'Z', Z_))

    def s(self, q, ctrls=()):
        return self.add(Op('U', [q], ctrls, 'S', S_))

    def sdg(self, q):
        return self.add(Op('U', [q], (), 'S^{\\dagger}', S_.conj().T))

    def t(self, q):
        return self.add(Op('U', [q], (), 'T', T_))

    def tdg(self, q):
        return self.add(Op('U', [q], (), 'T^{\\dagger}', T_.conj().T))

    def p(self, q, th, label, ctrls=()):
        return self.add(Op('U', [q], ctrls, label, P_(th)))

    def ry(self, q, th, label, ctrls=()):
        return self.add(Op('U', [q], ctrls, label, RY_(th)))

    def swap(self, a, b, ctrls=()):
        return self.add(Op('SWAP', [a, b], ctrls, 'SWAP'))

    def box(self, tgts, mat, label, ctrls=(), name=None):
        return self.add(Op('BOX', tgts, ctrls, label, mat, extra={'name': name or label}))

    def meas(self, q):
        return self.add(Op('MEAS', [q], (), 'M'))

    def barrier(self):
        self.barriers.append(len(self.ops))

    def gap(self):
        self.barriers.append(len(self.ops))
        self.gaps.append(len(self.ops))

    def begin_group(self, label, pos='above'):
        self._g = (len(self.ops), label, pos)

    def end_group(self, wires=None):
        s, label, pos = self._g
        self.groups.append((s, len(self.ops) - 1, label, wires, pos))

    # ---------- simulation -----------------------------------------------------------
    def simulate(self, init=None, ops=None):
        n = self.n
        st = np.zeros((2,) * n, dtype=complex)
        if init is None:
            st[(0,) * n] = 1
        else:
            st[tuple(init)] = 1
        for op in (self.ops if ops is None else ops):
            st = apply_op(st, op, n)
        return st

    def counts(self):
        c = {'qubits': self.n, 'gates': 0, 'H': 0, 'T': 0, 'CNOT': 0, 'Toffoli': 0, 'MCX(>=3)': 0,
             'SWAP': 0, 'Fredkin': 0, 'CPhase': 0, 'Clifford1q': 0, 'box': 0, 'meas': 0}
        for op in self.ops:
            if op.kind == 'MEAS':
                c['meas'] += 1
                continue
            c['gates'] += 1
            nc = len(op.ctrls)
            if op.kind == 'SWAP':
                c['Fredkin' if nc else 'SWAP'] += 1
            elif op.kind == 'BOX':
                c['box'] += 1
            else:
                nm = op.name
                if nm == 'X':
                    if nc == 1: c['CNOT'] += 1
                    elif nc == 2: c['Toffoli'] += 1
                    elif nc >= 3: c['MCX(>=3)'] += 1
                    else: c['Clifford1q'] += 1
                elif nm == 'Z' and nc >= 1:
                    if nc == 1: c['CNOT'] += 1      # CZ ~ CNOT up to Hadamards
                    elif nc == 2: c['Toffoli'] += 1  # CCZ ~ Toffoli
                    else: c['MCX(>=3)'] += 1
                elif nm == 'H':
                    c['H'] += 1
                elif nm in ('T', 'T^{\\dagger}'):
                    c['T'] += 1
                elif nc >= 1:
                    c['CPhase'] += 1
                else:
                    c['Clifford1q'] += 1
        return c

    def depth(self):
        free = [0] * self.n
        for i, op in enumerate(self.ops):
            if i in self.barriers:
                m = max(free)
                free = [m] * self.n
            w = op.wires()
            l = max(free[q] for q in w) + 1
            for q in w:
                free[q] = l
        return max(free)

    # ---------- LaTeX ----------------------------------------------------------------
    def layers(self):
        """Greedy ASAP placement; a gate occupies the whole vertical span of its wires."""
        free = [0] * self.n
        layer_of = []
        bar = set(self.barriers)
        from collections import Counter
        gp = Counter(self.gaps)
        for i, op in enumerate(self.ops):
            if i in bar:
                m = max(free) + gp.get(i, 0)
                free = [m] * self.n
            w = op.wires()
            lo, hi = min(w), max(w)
            if op.kind == 'BOX':
                lo, hi = min(lo, min(op.tgts)), max(hi, max(op.tgts))
            l = max(free[q] for q in range(lo, hi + 1))
            layer_of.append(l)
            for q in range(lo, hi + 1):
                free[q] = l + 1
        return layer_of, (max(layer_of) + 1 if layer_of else 0)

    def to_quantikz(self, row_sep=None, col_sep='0.28cm', slice_labels=None, meas_end=True):
        layer_of, L = self.layers()
        n = self.n
        if row_sep is None:
            row_sep = '0.70cm' if n <= 4 else ('0.58cm' if n <= 7 else ('0.50cm' if n <= 12 else '0.46cm'))
        extra_col = 1 if self.bundles else 0
        cells = [[None] * (L + extra_col) for _ in range(n)]
        for q, b in self.bundles.items():
            cells[q][0] = '\\qwbundle{%d}' % b
        for i, op in enumerate(self.ops):
            l = layer_of[i] + extra_col
            self._emit(op, l, cells)
        # groups
        for (s, e, label, wires, pos) in self.groups:
            ls = min(layer_of[s:e + 1]) + extra_col
            le = max(layer_of[s:e + 1]) + extra_col
            if wires is None:
                ws = [w for op in self.ops[s:e + 1] for w in op.wires()]
                for op in self.ops[s:e + 1]:
                    if op.kind == 'BOX':
                        ws += op.tgts
                top, bot = min(ws), max(ws)
            else:
                top, bot = wires
            style = ('style={dashed,rounded corners,inner xsep=1.5pt,inner ysep=1.5pt,draw=red!70!black},'
                     'label style={label position=%s,anchor=%s,yshift=%s}' %
                     (('above', 'south', '0.05cm') if pos == 'above' else ('below', 'north', '-0.05cm')))
            gg = '\\gategroup[wires=%d,steps=%d,%s]{\\scriptsize %s}' % (bot - top + 1, le - ls + 1, style, label)
            cell = cells[top][ls]
            cells[top][ls] = (cell if cell is not None else '\\qw') + gg
        # measured wires end after the meter
        last_meas = {}
        for i, op in enumerate(self.ops):
            if op.kind == 'MEAS':
                last_meas[op.tgts[0]] = layer_of[i] + extra_col
        rows = []
        for q in range(n):
            parts = []
            for l in range(L + extra_col):
                c = cells[q][l]
                if c is None:
                    if q in last_meas and l > last_meas[q]:
                        c = ''
                    else:
                        c = '\\qw'
                parts.append(c)
            # final wire stub
            if q not in last_meas:
                if q in self.rstick:
                    parts.append('\\rstick{%s}' % self.rstick[q])
                else:
                    parts.append('\\qw')
            lab = self.labels[q]
            rows.append('\\lstick{%s} & ' % lab + ' & '.join(parts))
        body = ' \\\\\n'.join(rows)
        return ('\\begin{quantikz}[row sep={%s,between origins},column sep=%s]\n%s\n\\end{quantikz}'
                % (row_sep, col_sep, body))

    def _emit(self, op, l, cells):
        def put(q, s):
            assert cells[q][l] is None, ('cell clash', q, l, op.label, op.tgts, op.ctrls)
            cells[q][l] = s

        if op.kind == 'MEAS':
            put(op.tgts[0], '\\meter{}')
            return
        if op.kind == 'SWAP':
            a, b = sorted(op.tgts)
            rows = sorted(op.ctrls + [a, b])
            put(a, '\\swap{%d}' % (b - a))
            put(b, '\\targX{}')
            for c in op.ctrls:
                # connect toward the nearest swap leg
                tgt = a if c < a else b
                if c < a:
                    put(c, '\\ctrl{%d}' % (a - c))
                elif c > b:
                    put(c, '\\ctrl{%d}' % (b - c))
                else:
                    put(c, '\\ctrl{%d}' % (a - c))
            return
        if op.kind == 'U':
            t = op.tgts[0]
            nm = op.name
            if nm == 'Z' and op.ctrls:
                rows = sorted(op.ctrls + [t])
                for k, r in enumerate(rows):
                    if k < len(rows) - 1:
                        put(r, '\\ctrl{%d}' % (rows[k + 1] - r))
                    else:
                        put(r, '\\control{}')
                return
            if nm == 'X':
                put(t, '\\targ{}')
            else:
                put(t, '\\gate{%s}' % op.label)
            self._ctrl_lines(op.ctrls, [t], put)
            return
        if op.kind == 'BOX':
            tg = sorted(op.tgts)
            assert tg == list(range(tg[0], tg[-1] + 1)), 'box wires must be contiguous'
            k = len(tg)
            put(tg[0], '\\gate[%d]{%s}' % (k, op.label) if k > 1 else '\\gate{%s}' % op.label)
            for r in tg[1:]:
                put(r, '')
            self._ctrl_lines(op.ctrls, tg, put)
            return
        raise ValueError(op.kind)

    @staticmethod
    def _ctrl_lines(ctrls, tgts, put):
        """controls connect to the farthest target on their side; chain beyond the first control."""
        top, bot = min(tgts), max(tgts)
        above = sorted([c for c in ctrls if c < top])
        below = sorted([c for c in ctrls if c > bot], reverse=True)
        between = [c for c in ctrls if top < c < bot]
        for lst, anchor in ((above, top), (below, bot)):
            prev = anchor
            for c in sorted(lst, key=lambda r: abs(r - anchor)):
                put(c, '\\ctrl{%d}' % (prev - c))
                prev = c
        for c in between:
            put(c, '\\ctrl{%d}' % (top - c))


# =======================================================================================
# simulator internals
# =======================================================================================
def _sub(st, ctrls, n):
    idx = tuple(1 if ax in ctrls else slice(None) for ax in range(n))
    rem = [ax for ax in range(n) if ax not in ctrls]
    return idx, rem


def apply_op(st, op, n):
    if op.kind == 'MEAS':
        return st
    idx, rem = _sub(st, set(op.ctrls), n)
    sub = st[idx]
    if op.kind == 'U':
        p = rem.index(op.tgts[0])
        new = np.tensordot(op.mat, sub, axes=([1], [p]))
        new = np.moveaxis(new, 0, p)
    elif op.kind == 'SWAP':
        pa, pb = rem.index(op.tgts[0]), rem.index(op.tgts[1])
        new = np.swapaxes(sub, pa, pb)
    elif op.kind == 'BOX':
        ps = [rem.index(t) for t in op.tgts]
        k = len(ps)
        moved = np.moveaxis(sub, ps, list(range(k)))
        shp = moved.shape
        flat = moved.reshape(2 ** k, -1)
        flat = op.mat @ flat
        new = np.moveaxis(flat.reshape(shp), list(range(k)), ps)
    st = st.copy()
    st[idx] = new
    return st


def basis_index(bits):
    return tuple(int(b) for b in bits)


def probs_on(st, wires):
    """marginal probability distribution over `wires` (first wire = MSB of the returned index)."""
    n = st.ndim
    p = np.abs(st) ** 2
    other = tuple(ax for ax in range(n) if ax not in wires)
    p = p.sum(axis=other) if other else p
    # axes of p are the kept wires in increasing order; reorder to the requested order
    kept = sorted(wires)
    perm = [kept.index(w) for w in wires]
    p = np.transpose(p, perm)
    return p.reshape(-1)


# ---------- QFT helpers (textbook circuit, msb-first list) ------------------------------
def qft_ops(c, qs, inverse=False, labelfmt=True):
    """append the textbook QFT (or inverse) acting on qubits qs=[msb,...,lsb] incl. final swaps."""
    n = len(qs)
    seq = []
    for j in range(n):
        seq.append(('H', qs[j], None, None))
        for k in range(j + 1, n):
            seq.append(('CP', qs[j], qs[k], k - j + 1))
    for j in range(n // 2):
        seq.append(('SW', qs[j], qs[n - 1 - j], None))
    if inverse:
        seq = seq[::-1]
    for kind, a, b, m in seq:
        if kind == 'H':
            c.h(a)
        elif kind == 'SW':
            c.swap(a, b)
        else:
            th = 2 * math.pi / 2 ** m * (-1 if inverse else 1)
            lab = 'R_{%d}^{\\dagger}' % m if inverse else 'R_{%d}' % m
            c.p(a, th, lab, ctrls=[b])
