"""Build all new circuit figures: simulate/verify -> write circuits/*.tex + circuits/verification_report.json,
then splice into main_with_new_circuits.tex."""
import json, math, os, re, sys
import numpy as np
import emit
import gen_shor as S, gen_grover as G, gen_qec as Q, gen_qkd as K
from qc import Op

# Regenerated files go to build/circuits by default so that the hand-edited, manuscript-ready
# files in circuits/ are never overwritten. Override with PQC_CIRCUITS_OUT.
OUT = os.environ.get('PQC_CIRCUITS_OUT') or os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'build', 'circuits')
os.makedirs(OUT, exist_ok=True)
REP = {}
ROWS = []


def multi(c):
    return sum(1 for o in c.ops if o.kind != 'MEAS' and (o.ctrls or o.kind in ('SWAP', 'BOX')))


def row(fig, name, c, check):
    cn = c.counts()
    ROWS.append((fig, name, cn['qubits'], cn['gates'], multi(c), c.depth(), check))


def w(name, s):
    open(os.path.join(OUT, name), 'w').write(s)


def fmt(x, n=4):
    return ('%.' + str(n) + 'f') % x


# =========================== SHOR FAMILY ===========================================
def shor_tex():
    t = ''
    # ---- adder / Toffoli -----------------------------------------------------------
    maj, uma = S.maj_uma_gadgets()
    cuc = S.cuccaro4(); tof = S.toffoli_clifford_t()
    rc = S.verify_cuccaro(cuc); rt = S.verify_toffoli(tof)
    REP['cuccaro'] = rc; REP['toffoli_clifford_t'] = rt
    row('fig:nc_adder', 'Cuccaro 4-bit ripple-carry adder', cuc, '%d/%d input cases correct' % (rc['cases'] - rc['failures'], rc['cases']))
    row('fig:nc_adder', 'Toffoli in Clifford+T', tof, 'equals CCX; T-count %d' % rt['T_count'])
    t += r'''
\begin{redblock}
\noindent\textit{Reversible arithmetic and Clifford+T cost.} Every oracle used below (the modular exponentiation of Shor's algorithm, the cipher and polynomial oracles of Grover's algorithm) is a network of Toffoli, CNOT and X gates. The smallest realistic building block is the ripple-carry adder of Cuccaro et al.~\cite{r149}, which computes $\ket{a}\ket{b}\ket{0}\mapsto\ket{a}\ket{a+b \bmod 2^{n}}\ket{\text{carry}}$ with one ancilla using $2n$ Toffoli gates (the \textsc{MAJ} and \textsc{UMA} gadgets of Figure~\ref{fig:nc_adder}a,b). On a fault-tolerant machine each Toffoli is compiled into the Clifford+T circuit of Figure~\ref{fig:nc_adder}d~\cite{r45,r154}, so that
\begin{equation}\label{eq:nc_tcount}
T_{\mathrm{adder}}(n)=7\cdot 2n=14\,n,\qquad T_{\mathrm{adder}}(4)=%d,
\end{equation}
which is the quantity that dominates the resource estimates of Equation~(\ref{eq:shorres}) once $n$ is of cryptographic size.
\end{redblock}

''' % (rt['T_count'] * cuc.counts()['Toffoli'])
    t += emit.figure([('a', maj.to_quantikz()), ('b', uma.to_quantikz()), ('c', cuc.to_quantikz()), ('d', tof.to_quantikz())],
        '(\\textbf{a},\\textbf{b}) \\textsc{MAJ} and \\textsc{UMA} gadgets of the Cuccaro adder. (\\textbf{c}) Complete 4-bit adder on 10 qubits ($c_{0}$, interleaved $b_{i},a_{i}$, carry-out $z$): $b\\leftarrow a+b \\bmod 16$, $z\\leftarrow$ carry; $%d$ Toffoli and $%d$ CNOT gates. (\\textbf{d}) Toffoli gate in Clifford+T ($7$ T gates, $%d$ CNOTs, $2$ Hadamards). Verification: all $%d$ inputs $(c_{0},a,b)$ of (c) give the correct sum, carry and restored $c_{0},a$; the unitary of (d) equals CCX up to a global phase.' %
        (cuc.counts()['Toffoli'], cuc.counts()['CNOT'], tof.counts()['CNOT'], rc['cases']), 'fig:nc_adder')

    # ---- Shor N = 15 ---------------------------------------------------------------
    c = S.shor15(); r = S.verify_shor15(c); REP['shor15'] = r
    row('fig:nc_shor15', 'Shor order finding N=15, a=7', c, 'P(y)=1/4 for y in {0,4,8,12}')
    t += r'''
\begin{redblock}
\noindent\textit{A complete compiled order-finding circuit ($N=15$, $a=7$).} Figure~\ref{fig:qpecircuit} shows the controlled modular multiplications as black boxes. For $N=15$ they can be written out exactly: since $8\equiv-7 \pmod{15}$ and multiplication by $2$ is a cyclic left shift of a 4-bit register,
\begin{equation}\label{eq:nc_u7}
\begin{gathered}7x \bmod 15=\overline{\mathrm{ROL}_{3}(x)}\ (1\le x\le14),\\ U_{7}^{2}=U_{4}:\ x\mapsto \mathrm{ROL}_{2}(x),\qquad U_{7}^{4}=U_{7}^{8}=\mathbb{I},\end{gathered}
\end{equation}
where the overline is the bitwise complement ($15-x$). The controlled-$U_{7}$ is therefore three Fredkin gates and four CNOTs, the controlled-$U_{4}$ two Fredkin gates, and the controls $c_{2},c_{3}$ need no gate at all (the period is $r=4$). Simulating the 8-qubit circuit gives the exact distribution $P(y)=1/4$ for $y\in\{0,4,8,12\}$ (all other outcomes have probability $0$), i.e. $y/2^{4}=s/r$ with $s\in\{0,1,2,3\}$ as predicted by the Fej\'er analysis of Section~\ref{sec:shor}; the work register visits only the orbit $\{1,7,4,13\}$. For $s=1,3$ the continued-fraction step returns $r=4$, and $\gcd(7^{2}\pm1,15)=\{3,5\}$ factors $N$.
\end{redblock}

'''
    t += emit.figure([('', c.to_quantikz())],
        'Compiled order-finding circuit for $N=15$, $a=7$ (8 qubits): Hadamards on the control register, controlled-$U_{7}$ (three Fredkin and four CNOT gates), controlled-$U_{4}=U_{7}^{2}$ (two Fredkin gates), and the textbook $\\QFT^{\\dagger}_{16}$ (swaps, Hadamards and controlled phase gates $R_{k}^{\\dagger}$) with measurement of $c_{0},\\ldots,c_{3}$. State-vector simulation of this exact gate list gives $P(y=0,4,8,12)=0.25$ each.', 'fig:nc_shor15')

    # ---- Beauregard adder -------------------------------------------------------------
    ba = S.beauregard_adder_circuit(7, 15, False)
    bp = S.beauregard_adder_circuit(7, 15, True)
    rb = S.verify_beauregard(15); REP['beauregard_adder'] = rb
    row('fig:nc_beau', 'Beauregard modular adder (primitive gates, N=15)', bp, '%d/%d cases correct (all a,b<N)' % (rb['cases'] - rb['failures'], rb['cases']))
    zp = S.zoom_phi_add(); zq = S.zoom_qft5()
    t += r'''
\begin{redblock}
\noindent\textit{Beauregard's QFT-based modular adder.} The adder of Figure~\ref{fig:nc_adder} needs $2n$ Toffoli gates and one ancilla per addition but performs no modular reduction. The $2n+3$-qubit construction of Beauregard~\cite{r93} (the sub-circuit \textsc{CCModAdd} of Algorithm~\ref{alg:beauregard}) instead adds in the Fourier basis~\cite{r148}: with $\phi\mathrm{ADD}(a)=\bigotimes_{j}P(2\pi a/2^{j})$,
\begin{equation}\label{eq:nc_draper}
\begin{gathered}\phi\mathrm{ADD}(a)\,\QFT\ket{b}=\QFT\ket{b+a},\\
\mathrm{ADD}_{N}(a)\,\QFT\ket{b}\ket{0}=\QFT\ket{(a+b)\bmod N}\ket{0}\quad(0\le a,b<N),\end{gathered}
\end{equation}
where the second identity is the eleven-step doubly controlled circuit of Figure~\ref{fig:nc_beau}a: add $a$, subtract $N$, read the sign (overflow) bit of the $(n+1)$-qubit register into the flag with a CNOT, undo the subtraction by a flag-controlled $\phi\mathrm{ADD}(N)$, then uncompute the flag by subtracting $a$, flipping the sign bit and re-adding $a$. Expanded to primitive gates for $N=15$ ($n+1=5$ register qubits) it contains %d gates in depth %d (%d two-qubit or larger gates). Exhaustive simulation over all $15\cdot15\cdot4$ values of $(a,b,c_{1},c_{2})$, both with the boxes and with all boxes expanded to primitive gates, returns $b\mapsto a+b \bmod 15$ when $c_{1}=c_{2}=1$, the identity otherwise, and always a clean flag qubit ($%d$ runs, $%d$ failures).
\end{redblock}

''' % (bp.counts()['gates'], bp.depth(), multi(bp), rb['cases'], rb['failures'])
    t += emit.figure([('a', ba.to_quantikz()), ('b', zp.to_quantikz()), ('c', zq.to_quantikz())],
        '(\\textbf{a}) Doubly controlled modular adder $\\mathrm{ADD}_{N}(a)$ of Beauregard in the Fourier basis (registers: controls $c_{1},c_{2}$, 5-qubit register $b$ with overflow bit $b_{4}$, and a flag qubit). (\\textbf{b}) $\\phi\\mathrm{ADD}(a)$ is a column of single-qubit phase gates. (\\textbf{c}) The 5-qubit $\\QFT$ box in primitive gates (5 Hadamards, 10 controlled phase gates $R_{k}$, 2 swaps). Verified exhaustively for $N=15$.', 'fig:nc_beau')

    # ---- multiplier ------------------------------------------------------------------
    m = S.multiplier15(); rm = S.verify_multiplier(m); REP['multiplier15'] = rm
    row('fig:nc_mult', 'Controlled U_7 (Beauregard CMULT, 11 qubits)', m, '%d/%d inputs correct' % (rm['cases'] - rm['failures'], rm['cases']))
    t += r'''
\begin{redblock}
\noindent\textit{The controlled multiplier behind every $U_{a^{2^{j}}}$ box.} Chaining $n$ modular adders gives the controlled multiply--accumulate $\mathrm{CMULT}(a):\ket{x}\ket{b}\mapsto\ket{x}\ket{(b+ax)\bmod N}$ and, with a controlled register swap and the inverse multiplier for $a^{-1}\bmod N$, the in-place gate
\begin{equation}\label{eq:nc_cu}
\begin{gathered}\Lambda_{c}(U_{a}):\ \ket{c}\ket{x}\ket{0}\ket{0}\ \mapsto\ \ket{c}\ket{a^{c}x \bmod N}\ket{0}\ket{0},\\
U_{a}=\mathrm{CMULT}(a^{-1})^{\dagger}\,\mathrm{SWAP}_{x\leftrightarrow b}\,\mathrm{CMULT}(a),\end{gathered}
\end{equation}
which uses $2n$ calls to $\mathrm{ADD}_{N}$ per control qubit of Figure~\ref{fig:qpecircuit}. For $a=7$, $N=15$ the added constants are $7\cdot2^{j}\bmod15=7,14,13,11$ and, for $a^{-1}=13$, $13,11,7,14$ (Figure~\ref{fig:nc_mult}). The 11-qubit circuit was simulated for all $x\in\{0,\ldots,14\}$ and $c\in\{0,1\}$: it maps $x\mapsto7x \bmod 15$ for $c=1$, leaves $x$ unchanged for $c=0$, and returns the $b$ and flag registers to $\ket{0}$ in all $%d$ cases.
\end{redblock}

''' % rm['cases']
    t += emit.figure([('', m.to_quantikz())],
        'Controlled in-place modular multiplier $\\Lambda_{c}(U_{7})$ for $N=15$ on 11 qubits (control $c$, $x_{3\\ldots0}$, $b_{4\\ldots0}$, flag). Each box ``$+d$\'\' / ``$-d$\'\' is the doubly controlled Fourier-space modular adder $\\mathrm{ADD}_{15}(d)$ (or its inverse) of Figure~\\ref{fig:nc_beau}a, controlled by $c$ and $x_{j}$.', 'fig:nc_mult')

    # ---- DLP -----------------------------------------------------------------------
    d, h = S.dlp17(); rd = S.verify_dlp(d); REP['dlp17'] = rd
    row('fig:nc_dlp', 'Shor discrete log in Z_17^* (13 qubits)', d, '16 outcomes, p=1/16, v=11u mod 16')
    t += r'''
\begin{redblock}
\noindent\textit{Shor's algorithm for discrete logarithms (the ECDLP case).} Breaking Diffie--Hellman or ECDSA needs the two-register variant of period finding~\cite{r1}: given a group element $g$ of order $r$ and $h=g^{s}$, the circuit prepares $\sum_{x,y}\ket{x}\ket{y}\ket{g^{x}h^{y}}$ and applies $\QFT^{\dagger}$ to both exponent registers. If $r\mid Q=2^{m}$ the measured pair $(u,v)$ satisfies exactly
\begin{equation}\label{eq:nc_dlp}
\begin{gathered}\Pr[u,v]=\begin{cases}1/Q\ &\text{if } u\in(Q/r)\mathbb{Z}\ \text{and}\ v\equiv s\,u \pmod{Q},\\ 0&\text{otherwise,}\end{cases}\\ \Rightarrow\ s\equiv v\,u^{-1}\ (\mathrm{mod}\ r)\ \text{for } \gcd(u,r)=1 .\end{gathered}
\end{equation}
Figure~\ref{fig:nc_dlp} instantiates this for the group $\mathbb{Z}_{17}^{*}$ ($g=3$ of order $r=16$, $s=11$, $h=%d$) with $m=4$ qubits per exponent register and a 5-qubit group register; every ``$\times k$'' box is a controlled multiplication by the precomputed constant $g^{2^{j}}$ or $h^{2^{j}}$, exactly the role played by the controlled point additions $[2^{j}]P$ and $[2^{j}]Q$ on an elliptic curve (the best published full ECDLP circuit for an $n$-bit curve needs $O(n^{3}\log n)$ Toffoli gates). Simulation of the 13-qubit circuit yields the $16$ outcomes $\{(u,\,11u \bmod 16)\}$, each with probability $1/16$, and $s=11$ is recovered from every outcome with odd $u$.
\end{redblock}

''' % h
    t += emit.figure([('a', d.to_quantikz()), ('b', S.zoom_qft4_inv().to_quantikz())],
        '(\\textbf{a}) Shor\'s discrete-logarithm circuit for $g=3$, $h=3^{11}=7$ in $\\mathbb{Z}_{17}^{*}$ (13 qubits): Hadamards on the exponent registers $x,y$, controlled multiplications of the group register $\\gamma$ (initially $\\ket{1}$) by $3^{2^{j}}=3,9,13,16$ and $7^{2^{j}}=7,15,4,16$, then $\\QFT^{\\dagger}_{16}$ on each exponent register. (\\textbf{b}) Primitive-gate form of the $\\QFT^{\\dagger}_{16}$ box. Simulation: $v\\equiv 11\\,u \\pmod{16}$ for all $16$ equiprobable outcomes.', 'fig:nc_dlp')
    return t


# =========================== GROVER ===========================================
def grover_tex():
    t = ''
    p, kst, ct = G.pick_instance()
    iters = 3
    comp, full = G.build_key_search(p, ct, iters)
    rk = G.verify_key_search(full, p, ct, kst, iters); REP['grover_key_search'] = dict(rk, p=p, c=ct, kstar=kst)
    cc = comp.counts()
    row('fig:nc_gkey', 'Grover key search, 2-round SPN (16 qubits, 3 iterations)', full, 'P(k*)=%s (theory %s)' % (fmt(rk['P_marked_key']), fmt(rk['P_theory'])))
    sbox_str = ','.join('%X' % v for v in G.SBOX)
    t += r'''
\begin{redblock}
\noindent\textit{Grover key search against a two-round cipher.} To make the oracle of Algorithm~\ref{alg:grover} concrete, consider the toy substitution--permutation cipher
\begin{equation}\label{eq:nc_toycipher}
E_{k}(p)=S\big(S(p\oplus k)\oplus\mathrm{ROL}_{1}(k)\big)\oplus k,\qquad S(x)=x^{-1}\ \text{in}\ \mathrm{GF}(2^{4})\ (x^{4}+x+1),\ S(0)=0,
\end{equation}
with a 4-bit key; $S$ is the nonlinear core of the AES S-box, with algebraic degree $3$. For the known pair $(p,c)=(\mathtt{%X},\mathtt{%X})$ exactly one key, $k^{\star}=\mathtt{%X}$, satisfies $E_{k}(p)=c$ (checked by exhaustive search). The oracle $\mathcal{O}_{f}=U_{E}^{\dagger}\,\mathrm{Z}_{c}\,U_{E}$ (Figure~\ref{fig:nc_gkey}) computes $E_{k}(p)$ into fresh registers, flips the phase if the output equals $c$, and uncomputes. Each S-box is evaluated out of place from its algebraic normal form (every monomial of degree $d$ becomes a $d$-controlled NOT), giving in total
\begin{equation}\label{eq:nc_gcost}
\begin{gathered}|U_{E}|=%d\ \text{gates}\ (%d\ \text{CNOT},\ %d\ \text{Toffoli},\ %d\ \text{C}^{3}\text{X}),\\ k_{\mathrm{opt}}=\Big\lfloor\tfrac{\pi}{4}\sqrt{16}\Big\rfloor=3,\qquad P_{\mathrm{succ}}=\sin^{2}\!\big(7\arcsin\tfrac14\big)=%s .\end{gathered}
\end{equation}
State-vector simulation of the complete 16-qubit circuit ($%d$ gates, three iterations) returns $k^{\star}$ with probability $%s$, identical to the theoretical value (also quoted for $N=16$ in Figure~\ref{fig:1}c), and leaves all $12$ work qubits in $\ket{0}$ with probability $%s$. For AES-128 the same construction needs a reversible S-box and key-schedule oracle of a few thousand qubits and about $2^{64}$ iterations~\cite{r147}; the circuit here shows exactly which parts (S-box ANF, key addition, compare, uncompute) scale.
\end{redblock}

''' % (p, ct, kst, cc['gates'], cc['CNOT'], cc['Toffoli'], cc['MCX(>=3)'], fmt(rk['P_theory']), full.counts()['gates'], fmt(rk['P_marked_key']), fmt(rk['ancilla_clean'], 4))
    sb = G.sbox_circuit(); scn = sb.counts()
    t += emit.figure([('a', sb.to_quantikz()), ('b', G.key_block_drawing(p).to_quantikz()), ('c', G.key_iteration_drawing(iters).to_quantikz())],
        '(\\textbf{a}) Out-of-place S-box $\\ket{x}\\ket{0}\\mapsto\\ket{x}\\ket{S(x)}$ from the algebraic normal form of GF$(2^{4})$ inversion (%d CNOT, %d Toffoli, %d C$^{3}$X). (\\textbf{b}) Compute block $U_{E}$ of the key-search oracle on 16 qubits ($%d$ gates once the two S-boxes of (a) are expanded): $u=p\\oplus k$, $s=S(u)\\oplus\\mathrm{ROL}_{1}(k)$, $v=S(s)\\oplus k=E_{k}(p)$. (\\textbf{c}) One Grover iteration $G=\\mathcal{D}\\,U_{E}^{\\dagger}\\mathrm{Z}_{c}U_{E}$: $\\mathrm{Z}_{c}$ flips the phase when $v=c$ (X gates on the zero bits of $c$ around a C$^{3}$Z), followed by the diffusion operator on the key register; $G$ is repeated 3 times. Simulation: $P(k^{\\star})=%s$.' % (scn['CNOT'], scn['Toffoli'], scn['MCX(>=3)'], cc['gates'], fmt(rk['P_marked_key'])), 'fig:nc_gkey')

    # ---- MQ -----------------------------------------------------------------------
    n = m = 5
    seed, polys, sol = G.pick_mq(n, m)
    iters = 4
    comp, full = G.build_mq(polys, n, m, iters)
    rq = G.verify_mq(full, n, m, sol, iters); REP['grover_mq'] = dict(rq, seed=seed)
    cc = comp.counts()
    row('fig:nc_gmq', 'Grover for MQ system (n=m=5, 4 iterations, 10 qubits)', full, 'P(sol)=%s (theory %s)' % (fmt(rq['P_solution']), fmt(rq['P_theory'])))
    names = ['x_{%d}' % i for i in range(n)]
    eqs = ' \\\\\n'.join('p_{%d}&=%s' % (j + 1, G.poly_str(P, [nm for nm in ['x_{0}', 'x_{1}', 'x_{2}', 'x_{3}', 'x_{4}']]).replace('x_{0}x_{', 'x_{0}x_{').replace(' + ', '+') or '0') + '\\\\' for j, P in enumerate(polys))
    eqs = '\\\\\n'.join('p_{%d}&=%s' % (j + 1, G.poly_str(P, ['x_{0}', 'x_{1}', 'x_{2}', 'x_{3}', 'x_{4}']).replace(' + ', '+')) for j, P in enumerate(polys))
    solbits = ''.join(str((sol >> i) & 1) for i in range(n))
    t += r'''
\begin{redblock}
\noindent\textit{Grover search for a multivariate quadratic system.} The security of UOV, HFE and Rainbow (Section~\ref{sec:mpkc}) rests on the hardness of solving $\mathcal{P}(\vect{x})=\vect{0}$ for $m$ quadratic polynomials in $n$ variables over $\F_{2}$; the generic quantum attack is Grover search over $\vect{x}$ with the polynomial system as oracle. For the random instance
\begin{equation}\label{eq:nc_mq}
\begin{aligned}
%s
\end{aligned}
\end{equation}
(all products and sums over $\F_{2}$; unique zero $\vect{x}^{\star}=(x_{0},\ldots,x_{4})=(%s)$, found by enumeration), the oracle of Figure~\ref{fig:nc_gmq} writes $y_{j}=p_{j}(\vect{x})$ with one Toffoli per quadratic monomial, one CNOT per linear term and one X per constant ($%d$ Toffoli, $%d$ CNOT in $U_{P}$), marks $\vect{y}=\vect{0}$ with a C$^{4}$Z conjugated by X gates, and uncomputes. With $N=2^{5}$, $M=1$ the optimal number of iterations is $k=\lfloor\frac{\pi}{4}\sqrt{32}\rfloor=4$ and
\begin{equation}\label{eq:nc_mqp}
P_{\mathrm{succ}}=\sin^{2}\!\big(9\arcsin\tfrac{1}{\sqrt{32}}\big)=%s .
\end{equation}
The simulated 10-qubit circuit ($%d$ gates) gives $P(\vect{x}^{\star})=%s$ and a clean work register ($%s$). A Toffoli count of $2\cdot(\#\text{quadratic terms})\cdot k_{\mathrm{opt}}$ per run shows why the cost of this attack, $O(2^{n/2}\,m\,n^{2})$ gates, enters the comparison with the Gr\"obner-basis cost in Figure~\ref{fig:5}c.
\end{redblock}

''' % (eqs, ','.join(str((sol >> i) & 1) for i in range(n)), cc['Toffoli'], cc['CNOT'], fmt(rq['P_theory'], 5), full.counts()['gates'], fmt(rq['P_solution'], 5), fmt(rq['ancilla_clean'], 4))
    t += emit.figure([('a', comp.to_quantikz()), ('b', G.mq_iteration_drawing(n, m, iters).to_quantikz())],
        '(\\textbf{a}) Compute block $U_{P}$ evaluating the five quadratic polynomials of Equation~(\\ref{eq:nc_mq}) into $y_{1..5}$ ($%d$ Toffoli, $%d$ CNOT, $%d$ X). (\\textbf{b}) Grover iteration with oracle $U_{P}^{\\dagger}\\mathrm{Z}_{0}U_{P}$ ($\\mathrm{Z}_{0}$: phase flip when $\\vect{y}=\\vect{0}$) and diffusion on $x_{0..4}$, repeated 4 times. Simulation: $P(\\vect{x}^{\\star})=%s$.' % (cc['Toffoli'], cc['CNOT'], cc['Clifford1q'], fmt(rq['P_solution'], 5)), 'fig:nc_gmq')
    return t


# =========================== QEC ===========================================
def qec_tex():
    t = ''
    enc = Q.steane_encoder(); re_ = Q.verify_steane_encoder(enc); REP['steane_encoder'] = re_
    rec = Q.verify_steane_ec(); REP['steane_ec'] = rec
    drw = Q.steane_ec_drawing()
    row('fig:nc_steane', 'Steane [[7,1,3]] encoder', enc, 'fidelity 1-%.0e; stabilizers +1' % max(re_['infidelity_max_over_random_inputs'], 1e-16))
    t += r'''
\begin{redblock}
\noindent\textit{Encoder and Steane-type error correction for the $[[7,1,3]]$ code.} Writing the logical zero state of Equation~(\ref{eq:steane}) as $\ket{0_{L}}\propto\prod_{i=1}^{3}(\mathbb{I}+X^{h_{i}})\ket{0}^{\otimes7}$ and choosing the weight-three Hamming word $\bar{X}=X_{3}X_{5}X_{6}$ as logical $X$ yields the 14-gate encoder of Figure~\ref{fig:nc_steane}a: two CNOTs copy the input qubit $\ket{\psi}=\alpha\ket{0}+\beta\ket{1}$ onto the support of $\bar{X}$, and Hadamards on the pivot qubits $q_{1},q_{2},q_{4}$ followed by nine CNOTs realize the three projectors. For random input states the output overlaps with $\alpha\ket{0_{L}}+\beta\ket{1_{L}}$ to machine precision and all six stabilizers of Equation~(\ref{eq:steanestab}) have expectation $+1$. Syndrome extraction by Steane's method~\cite{r150,r151} uses two further encoded ancilla blocks: transversal CNOTs from the data to $\ket{+_{L}}$ and from $\ket{0_{L}}$ to the data, followed by $Z$- and $X$-basis readout. The measured 7-bit strings $m_{x},m_{z}$ give the syndromes
\begin{equation}\label{eq:nc_steanesyn}
\begin{gathered}\sigma_{x}=H_{\mathrm{Ham}}\,m_{x}^{\mathsf T},\quad\sigma_{z}=H_{\mathrm{Ham}}\,m_{z}^{\mathsf T}\ \in\ \F_{2}^{3},\\
\sigma_{x}=\mathrm{bin}(j)\ \Leftrightarrow\ X_{j}\ \text{error},\quad \sigma_{z}=\mathrm{bin}(j)\ \Leftrightarrow\ Z_{j}\ \text{error},\end{gathered}
\end{equation}
so that any single-qubit error is located and corrected by a classical Hamming decoder, without ever measuring the logical information. The full 21-qubit Clifford circuit was simulated exactly for all $21$ single-qubit errors $X_{j},Y_{j},Z_{j}$ ($j=1,\ldots,7$): every syndrome pair equals the binary expansion of the faulty position, and, without errors, the logical $Z_{L},X_{L},Y_{L}$ eigenvalues of $\ket{0_{L}},\ket{+_{L}},\ket{+i_{L}}$ are unchanged.
\end{redblock}

'''
    t += emit.figure([('a', enc.to_quantikz()), ('b', drw.to_quantikz())],
        '(\\textbf{a}) Encoder of the Steane code ($\\ket{\\psi}$ enters on $q_{3}$; 3 Hadamards and 11 CNOTs). (\\textbf{b}) Steane-type error-correction block: each wire is a 7-qubit block; ``Enc\'\' denotes the encoder of (a) applied to $\\ket{+}$ or $\\ket{0}$, the two CNOTs are transversal (seven parallel CNOTs), and $M_{Z}$, $M_{X}$ measure all seven qubits, giving $m_{x}$ and $m_{z}$ of Equation~(\\ref{eq:nc_steanesyn}). Verified at gate level (21 qubits) for all 21 single-qubit errors.', 'fig:nc_steane')

    # surface code
    rs = Q.verify_surface(); REP['surface_d3'] = rs
    sd = Q.surface_drawing()
    row('fig:nc_surface', 'Rotated surface code d=3, one syndrome round (17 qubits)', sd, 'detectors deterministic; circuit distance %d' % rs['circuit_level_distance'])
    t += r'''
\begin{redblock}
\noindent\textit{One syndrome-extraction round of the distance-3 surface code.} Equation~(\ref{eq:logicalerr}) counts $2d^{2}-1=17$ physical qubits for $d=3$. Figure~\ref{fig:nc_surface} gives the complete circuit: nine data qubits, four $X$-type ancillas (measuring $X_{0}X_{1}X_{3}X_{4}$, $X_{4}X_{5}X_{7}X_{8}$, $X_{1}X_{2}$, $X_{6}X_{7}$) and four $Z$-type ancillas ($Z_{1}Z_{2}Z_{4}Z_{5}$, $Z_{3}Z_{4}Z_{6}Z_{7}$, $Z_{0}Z_{3}$, $Z_{5}Z_{8}$). The CNOTs are scheduled in four layers, with the order NW--NE--SW--SE for $X$ plaquettes and NW--SW--NE--SE for $Z$ plaquettes, which keeps the two stabilizer types commuting and prevents ancilla ``hook'' errors from reducing the distance~\cite{r155}. With logical operators $\bar{Z}=Z_{0}Z_{1}Z_{2}$ and $\bar{X}=X_{0}X_{3}X_{6}$ the circuit has $%d$ CNOTs per round. Using the stabilizer simulator on three rounds, all detectors (round-to-round comparisons of the ancilla outcomes) are deterministic, and the minimum number of circuit-level faults (depolarizing noise after each gate and on idle data qubits, plus measurement flips) that flips $\bar{Z}$ without triggering a detector is $%d=d$. Below the threshold this is the origin of the exponent $\lfloor(d+1)/2\rfloor=2$ in Equation~(\ref{eq:logicalerr}).
\end{redblock}

''' % (rs['CNOTs_per_round'], rs['circuit_level_distance'])
    t += emit.figure([('a', Q.surface_layout_tikz()), ('b', sd.to_quantikz())],
        '(\\textbf{a}) Layout of the rotated $d=3$ surface code: data qubits $q_{0}$--$q_{8}$ on a $3\\times3$ grid, $X$ plaquettes (blue) and $Z$ plaquettes (orange). (\\textbf{b}) One round of syndrome extraction on 17 qubits: $X$-ancillas prepared in $\\ket{+}$ act as CNOT controls and are read out after a Hadamard, $Z$-ancillas prepared in $\\ket{0}$ act as CNOT targets. Verified with a stabilizer simulation (deterministic detectors, circuit-level distance %d).' % rs['circuit_level_distance'], 'fig:nc_surface')
    return t


# =========================== QKD ===========================================
def qkd_tex():
    t = ''
    c0 = K.chsh_circuit(False); c1 = K.chsh_circuit(True)
    r0 = K.verify_chsh(c0); r1 = K.verify_chsh(c1, True); REP['chsh'] = r0; REP['chsh_eve'] = r1
    gm = K.ghz_mermin_circuit(); rg = K.verify_mermin(gm); REP['mermin'] = rg
    row('fig:nc_chsh', 'E91/CHSH Bell-test round', c0, 'S=%s (Tsirelson 2.8284)' % fmt(r0['S']))
    row('fig:nc_chsh', 'E91/CHSH round with intercept-resend Eve', c1, 'S=%s' % fmt(r1['S']))
    row('fig:nc_chsh', 'GHZ Mermin test (3 parties)', gm, 'M=%s (bound 2)' % fmt(rg['Mermin'], 2))
    t += r'''
\begin{redblock}
\noindent\textit{Entanglement-based QKD: the Bell-test circuit.} In the protocol of Ekert~\cite{r152} the security check is a CHSH test~\cite{r153} on a shared pair $\ket{\Phi^{+}}=(\ket{00}+\ket{11})/\sqrt{2}$. Alice and Bob each draw a setting bit $a,b$ from a quantum random number generator ($H$ on an ancilla), rotate their qubit by $R_{y}(-\theta_{a})$ or $R_{y}(-\theta_{b})$ through a controlled rotation, and measure in the computational basis (Figure~\ref{fig:nc_chsh}a). With $\theta_{a}\in\{0,\pi/2\}$ and $\theta_{b}\in\{\pi/4,-\pi/4\}$ the correlators are $E(\theta_{a},\theta_{b})=\cos(\theta_{a}-\theta_{b})$ and
\begin{equation}\label{eq:nc_chsh}
\begin{gathered}S=E_{00}+E_{01}+E_{10}-E_{11}=%s\ \to\ 2\sqrt{2}\quad\text{(no eavesdropper)},\\ S=%s=\sqrt{2}\quad(Z\text{-basis intercept--resend}),\end{gathered}
\end{equation}
as obtained by simulating both circuits; any value $S>2$ certifies that the shared state is entangled and bounds the information Eve can hold, and the drop to $\sqrt{2}<2$ in the second circuit, where Eve's CNOT copies the $Z$-basis value of Bob's qubit, exposes the attack. The three-party generalization (Figure~\ref{fig:nc_chsh}c) prepares a GHZ state, lets each party choose $X$ or $Y$ through a controlled $S^{\dagger}$ followed by $H$, and evaluates the Mermin operator~\cite{r156}
\begin{equation}\label{eq:nc_mermin}
\mathcal{M}=\langle XXX\rangle-\langle XYY\rangle-\langle YXY\rangle-\langle YYX\rangle=%s\ \ (\text{local bound }2),
\end{equation}
which underlies conference key agreement and quantum secret sharing.
\end{redblock}

''' % (fmt(r0['S']), fmt(r1['S']), fmt(rg['Mermin'], 1))
    t += emit.figure([('a', c0.to_quantikz()), ('b', c1.to_quantikz()), ('c', gm.to_quantikz())],
        '(\\textbf{a}) One round of the E91 Bell test: QRNG setting bits $r_{a},r_{b}$, Bell-pair preparation, setting-controlled rotations and measurement; simulation gives $E_{00}=E_{01}=E_{10}=-E_{11}=0.7071$ and $S=%s$. (\\textbf{b}) The same round with an intercept--resend eavesdropper $E$ (CNOT from Bob\'s qubit; dashed box): $S=%s$. (\\textbf{c}) Three-party GHZ/Mermin circuit: $\\langle XXX\\rangle=1$, $\\langle XYY\\rangle=\\langle YXY\\rangle=\\langle YYX\\rangle=-1$, $\\mathcal{M}=%s$.' % (fmt(r0['S']), fmt(r1['S']), fmt(rg['Mermin'], 1)), 'fig:nc_chsh')
    return t


def table_tex():
    lines = []
    for fig, name, q, g, mg, dp, chk in ROWS:
        lines.append('\\ref{%s} & %s & %d & %d & %d & %d & %s \\\\' % (fig, name.replace('_', '\\_').replace('^*', '$^{*}$').replace('Z_17', '$\\mathbb{Z}_{17}$'), q, g, mg, dp, chk.replace('_', '\\_').replace('%', '\\%')))
    body = '\n'.join(lines)
    return r'''
\begin{table}[!htbp]
\caption{\rev{Resources and numerical verification of the circuits of Figures~\ref{fig:nc_adder}--\ref{fig:nc_chsh}. Gates exclude measurements; ``multi-qubit'' counts every gate with at least one control, every swap, and every multi-qubit box; depth is the wire-parallel circuit depth of the exact gate list that was simulated (for the key-search and MQ circuits the complete circuit with all Grover iterations).}\label{tab:nc_circuits}}
\begingroup\color{red}\scriptsize
\setlength{\tabcolsep}{3pt}
\resizebox{\textwidth}{!}{%
\begin{tabular}{lp{5.6cm}rrrrp{5cm}}
\toprule
Fig. & Circuit & Qubits & Gates & Multi-qubit & Depth & Numerical check\\
\midrule
''' + body + r'''
\bottomrule
\end{tabular}}
\endgroup
\end{table}
'''


# =========================== main ===========================================
def main():
    w('preamble.tex', emit.PREAMBLE)
    w('shor.tex', shor_tex())
    w('grover.tex', grover_tex())
    w('qec.tex', qec_tex())
    w('qkd.tex', qkd_tex())
    w('table.tex', table_tex())
    json.dump(REP, open(os.path.join(OUT, 'verification_report.json'), 'w'), indent=1, default=float)
    print('rows', len(ROWS))


if __name__ == '__main__':
    main()
