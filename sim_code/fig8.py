from style import *
from mpl_toolkits.mplot3d import Axes3D
from scipy.linalg import eigvalsh, sqrtm
fig = plt.figure(figsize=(10, 12))
gs = fig.add_gridspec(3, 2, hspace=0.38, wspace=0.28)

# (a) Bloch sphere: pure-state trajectory under (T H)^k  + depolarised shrinking, Eq. (bloch)
ax = fig.add_subplot(gs[0,0], projection="3d")
u, v = np.mgrid[0:2*np.pi:40j, 0:np.pi:20j]
ax.plot_wireframe(np.cos(u)*np.sin(v), np.sin(u)*np.sin(v), np.cos(v), color="#999999", lw=0.3, alpha=0.5)
H = np.array([[1,1],[1,-1]])/np.sqrt(2); T = np.diag([1, np.exp(1j*np.pi/4)])
Xp = np.array([[0,1],[1,0]]); Yp = np.array([[0,-1j],[1j,0]]); Zp = np.diag([1,-1])
def bloch(psi): return np.real([np.vdot(psi, P@psi) for P in (Xp,Yp,Zp)])
psi = np.array([1,0], complex); pts=[bloch(psi)]
W = T@H
for k in range(40):
    psi = W@psi; pts.append(bloch(psi))
pts = np.array(pts)
ax.plot(pts[:,0], pts[:,1], pts[:,2], "-o", color=C[0], ms=2.5, lw=0.7, label=r"$(TH)^k|0\rangle$, $k=0..40$")
# depolarised copy: r -> (1-p)^k r  (mixed state, ||r||<1)
rs = np.array([pts[k]*(0.97**k) for k in range(41)])
ax.plot(rs[:,0], rs[:,1], rs[:,2], "-", color=C[1], lw=1.2, label=r"$\|\mathbf{r}\|=0.97^{k}$ (depolarising)")
ax.scatter(*pts[0], color="k", s=30); ax.text(*pts[0]*1.15, r"$|0\rangle$", fontsize=8)
ax.set_box_aspect((1,1,1)); ax.set_xlabel(r"$r_x$"); ax.set_ylabel(r"$r_y$"); ax.set_zlabel(r"$r_z$")
ax.set_title("Bloch-sphere dynamics, Eq. (Bloch)", pad=14); ax.legend(loc="upper left", fontsize=6, bbox_to_anchor=(-0.05,1.0))
ax.set_xlim(-1,1); ax.set_ylim(-1,1); ax.set_zlim(-1,1); ax.view_init(22, 35)
ax.text2D(-0.10, 1.02, "(a)", transform=ax.transAxes, fontsize=13, fontweight="bold")

# (b) Concurrence & entanglement entropy of alpha|00>+beta|11>, Eq. (concurrence)
ax = fig.add_subplot(gs[0,1])
a = np.linspace(0,1,801); b = np.sqrt(1-a**2)
Cc = 2*a*b
def h2(x):
    x = np.clip(x,1e-15,1-1e-15); return -x*np.log2(x)-(1-x)*np.log2(1-x)
S = h2((1+np.sqrt(1-Cc**2))/2)
S_direct = h2(a**2)         # Schmidt entropy, independent check
ax.plot(a, Cc, color=C[0], lw=2, label=r"$\mathcal{C}=2|\alpha\beta|$")
ax.plot(a, S, color=C[1], lw=2, label=r"$S_E=h_2\!\left(\frac{1+\sqrt{1-\mathcal{C}^2}}{2}\right)$")
ax.plot(a[::40], S_direct[::40], "k.", ms=4, label=r"$h_2(|\alpha|^2)$ (Schmidt check)")
ax.scatter([1/np.sqrt(2)],[1], s=60, color="k", zorder=5); ax.annotate(r"$|\Phi^{+}\rangle$", (0.707,1.0), (0.78,0.78), arrowprops=dict(arrowstyle="->"), fontsize=8)
ax.set_xlabel(r"$|\alpha|$"); ax.set_ylabel("entanglement measure"); ax.set_title("Pure two-qubit entanglement"); ax.legend(loc="lower center")
print("max |S_E - h2(a^2)| =", np.max(np.abs(S-S_direct)))
label(ax,"(b)")

# (c) Werner state: concurrence, negativity (numerical), CHSH
ax = fig.add_subplot(gs[1,0])
phi = np.array([1,0,0,1])/np.sqrt(2); Pphi = np.outer(phi,phi)
def ptranspose(r):
    return r.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
def concurrence(r):
    YY = np.kron(Yp,Yp); rt = YY@r.conj()@YY
    ev = np.sqrt(np.abs(np.sort(np.real(np.linalg.eigvals(r@rt)))[::-1]))
    return max(0, ev[0]-ev[1]-ev[2]-ev[3])
w = np.linspace(0,1,201); Cn=[]; Nn=[]
for wi in w:
    r = wi*Pphi + (1-wi)*np.eye(4)/4
    Cn.append(concurrence(r)); ev = eigvalsh(ptranspose(r)); Nn.append(-ev[ev<0].sum())
Cn=np.array(Cn); Nn=np.array(Nn)
print("Werner check conc:", np.max(np.abs(Cn-np.maximum(0,(3*w-1)/2))), " neg:", np.max(np.abs(Nn-np.maximum(0,(3*w-1)/4))))
ax.plot(w, Cn, color=C[0], lw=2, label=r"concurrence $\mathcal{C}$ (Wootters)")
ax.plot(w, Nn*2, color=C[1], lw=2, ls="--", label=r"$2\times$negativity (partial transpose)")
ax.plot(w, np.minimum(2*np.sqrt(2)*w,2.828)/2.828, color=C[2], lw=2, label=r"CHSH $S/(2\sqrt{2})=w$")
ax.axvline(1/3, color="k", ls=":", lw=1); ax.axvline(1/np.sqrt(2), color="k", ls="-.", lw=1)
ax.text(0.315, 0.55, r"$w=1/3$", rotation=90, fontsize=7, va="center")
ax.text(0.715, 0.9, r"local $\to$ nonlocal $w=\frac{1}{\sqrt{2}}$", rotation=90, fontsize=7, va="top")
ax.fill_between(w, 0, 1.02, where=(w>1/3)&(w<1/np.sqrt(2)), color=C[4], alpha=0.25, zorder=0)
ax.text(0.52,0.82,"entangled but\nno Bell violation", fontsize=7, ha="center")
ax.set_xlabel(r"Werner visibility $w$ in $\rho=w|\Phi^{+}\rangle\langle\Phi^{+}|+(1-w)\mathbb{I}/4$"); ax.set_ylabel("measure (normalised)")
ax.set_title("Entanglement vs. nonlocality under noise"); ax.legend(loc="lower right", fontsize=6.5); ax.set_ylim(0,1.02)
label(ax,"(c)")

# (d) QFT_8 matrix phases, Eq. (qft)
ax = fig.add_subplot(gs[1,1])
Nq=8; jj,kk=np.meshgrid(range(Nq),range(Nq),indexing="ij")
F = np.exp(2j*np.pi*jj*kk/Nq)/np.sqrt(Nq)
assert np.allclose(F@F.conj().T, np.eye(Nq))
im = ax.imshow(np.angle(F)/np.pi, cmap="twilight_shifted", vmin=-1, vmax=1)
for j in range(Nq):
    for k in range(Nq):
        ax.text(k,j,f"{(jj[j,k]*kk[j,k])%Nq}", ha="center", va="center", fontsize=7, color="k")
cb = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04); cb.set_label(r"$\arg F_{xk}/\pi$")
ax.set_xlabel("output $k$"); ax.set_ylabel("input $x$"); ax.grid(False)
ax.set_title(r"$\mathrm{QFT}_{8}$: $|F_{xk}|=1/\sqrt{8}$; labels $xk\ \mathrm{mod}\ 8$")
label(ax,"(d)")

# (e) Approximate QFT fidelity (exact via product formula, Eq. (qftproduct))
def aqft_fid(n, m):
    x = np.arange(2**n)
    bits = ((x[:,None] >> (n-1-np.arange(n))[None,:]) & 1)      # x_1..x_n  (MSB first)
    F = np.ones(2**n)
    for l in range(1, n+1):
        if l <= m: continue
        # delta_l = sum_{t=m+1}^{l} x_{n-l+t} 2^{-t}   (1-indexed bits)
        d = np.zeros(2**n)
        for t in range(m+1, l+1):
            d += bits[:, n-l+t-1] * 2.0**(-t)
        F *= np.cos(np.pi*d)**2
    return F.mean(), F.min()
ax = fig.add_subplot(gs[2,0])
for i,n in enumerate([6,8,10,12,14]):
    ms = np.arange(2, n+1)
    fid = [aqft_fid(n,m)[0] for m in ms]
    ax.semilogy(ms, 1-np.array(fid)+1e-16, "-o", ms=3, color=plt.cm.viridis(i/4.5), label=f"$n={n}$")
ax.axhline(0.01, color="k", ls=":", lw=1); ax.text(2.1, 0.012, "infidelity 1%", fontsize=7)
ax.set_xlabel("rotation cut-off $m$  (keep $R_k$ with $k\\leq m$)"); ax.set_ylabel(r"mean infidelity $1-\overline{F}$")
ax.set_title("Approximate QFT: error vs. cut-off"); ax.legend(ncol=2, loc="lower left"); ax.set_ylim(1e-9,2)
label(ax,"(e)")

# (f) gate counts
ax = fig.add_subplot(gs[2,1])
ns = np.arange(4, 129)
qft = ns*(ns+1)/2; fft = ns*2.0**ns
def aqft_gates(n,m):  # H gates + controlled rotations kept
    return n + sum(min(i, m-1) for i in range(n))
aq = np.array([aqft_gates(n, int(np.ceil(np.log2(n)))+3) for n in ns])
ax.semilogy(ns, fft, color=C[3], lw=2, label=r"classical FFT $n2^{n}$")
ax.semilogy(ns, qft, color=C[0], lw=2, label=r"exact QFT $n(n+1)/2$")
ax.semilogy(ns, aq, color=C[1], lw=2, label=r"AQFT, $m=\lceil\log_2 n\rceil+3$: $O(n\log n)$")
for nn in (2048,):
    pass
ax.set_xlim(4,128); ax.set_ylim(1,1e40)
ax.set_xlabel("register size $n$ (qubits)"); ax.set_ylabel("elementary operations")
ax.set_title("Fourier-transform cost on $2^{n}$ amplitudes"); ax.legend(loc="upper left")
ax.text(8, 1e12, r"$n=2048$:"+"\n"+r"QFT $\approx2.1\times10^{6}$ gates"+"\n"+r"FFT $\approx10^{620}$ operations", fontsize=7.5, bbox=dict(fc="white",ec="#bbbbbb"))
label(ax,"(f)")
save(fig,"fig8")
print("fig8 ok")
