from style import *
from fractions import Fraction
from math import gcd, log2, ceil
from sympy import totient
def order_dist(a, N, n):
    """exact first-register distribution of Shor's subroutine, Q=2^n"""
    Q = 2**n
    f = np.array([pow(a, x, N) for x in range(Q)]) if Q<=2**12 else None
    if f is None:
        # compute by period (a^x mod N is periodic with period r)
        r = 1; y = a % N
        while y != 1: y = (y*a) % N; r += 1
        f = np.array([pow(a, x % r, N) for x in range(Q)])
    P = np.zeros(Q)
    for y in np.unique(f):
        v = (f == y).astype(float)
        P += np.abs(np.fft.fft(v))**2
    return P/Q**2
def order(a,N):
    r=1;y=a%N
    while y!=1: y=(y*a)%N; r+=1
    return r
def cf_convergents(k, Q, maxden):
    fr = Fraction(k, Q); out=[]; a=[]
    num, den = fr.numerator, fr.denominator
    h0,h1,k0,k1 = 0,1,1,0
    while den:
        q = num//den; num, den = den, num-q*den
        h0,h1 = h1, q*h1+h0; k0,k1 = k1, q*k1+k0
        if k1 > maxden: break
        out.append((h1,k1))
    return out
def recovers(k, Q, a, N, r):
    if k == 0: return False
    cands = [q for (_,q) in cf_convergents(k, Q, N) if q>0 and pow(a,q,N)==1]
    return len(cands)>0 and min(cands)==r
def fejer(delta, Q):
    d = np.asarray(delta, float); out = np.ones_like(d)
    m = np.abs(np.sin(np.pi*d)) > 1e-12
    out[m] = np.sin(np.pi*Q*d[m])**2/(Q**2*np.sin(np.pi*d[m])**2)
    return out

fig = plt.figure(figsize=(10, 12)); gs = fig.add_gridspec(3,2,hspace=0.42,wspace=0.42)

# (a) N=15, a=7, n=8
ax = fig.add_subplot(gs[0,0]); n=8; Q=2**n; P = order_dist(7,15,n)
ax.vlines(np.arange(Q), 0, P, color=C[1], lw=1.0)
ax.plot(np.arange(Q)[P>1e-9], P[P>1e-9], "o", color=C[0], ms=5)
for k in np.arange(Q)[P>1e-9]: ax.text(k, P[k]+0.012, f"$k={k}$", ha="center", fontsize=7)
ax.set_ylim(0,0.32); ax.set_xlabel("measured control value $k$"); ax.set_ylabel(r"$\Pr[k]$")
ax.set_title(r"$N=15,\ a=7,\ r=4,\ n=8$: exact $\mathrm{QFT}^{\dagger}$ spectrum")
ax.text(128, 0.10, r"$k=2^{n}s/r$, $s=0,\ldots,3$; each peak $=1/r$"+"\n"+"(replaces the incorrect peaks $k=3,7,11$ of the original Fig. 2)", fontsize=7, ha="center", bbox=dict(fc="white",ec="#bbb"))
print("(a) sum P =", P.sum(), " peaks:", np.nonzero(P>1e-9)[0])
label(ax,"(a)")

# (b) N=21, a=2, n=10: exact FFT vs analytic Fejer mixture Eq. (fejer)
ax = fig.add_subplot(gs[0,1]); N=21; a_=2; r=order(a_,N); n=10; Q=2**n; P=order_dist(a_,N,n)
ks = np.arange(Q); Pan = np.zeros(Q)
for s in range(r): Pan += fejer(s/r - ks/Q, Q)/r
print("(b) r=",r," max|P-Pan|=",np.max(np.abs(P-Pan)))
ax.semilogy(ks, P+1e-12, color=C[1], lw=1.0, label="exact simulation")
ax.semilogy(ks[::7], Pan[::7]+1e-12, ".", color=C[0], ms=3, label="analytic Fejér mixture, Eq. (fejer)")
top = np.argsort(P)[::-1][:6]
for k in sorted(top):
    cv = cf_convergents(k,Q,N); 
    ax.annotate(f"{k}", (k,P[k]), (k,P[k]*2.2), fontsize=7, ha="center")
ax.set_ylim(1e-9, 2); ax.set_xlim(0,Q)
ax.set_xlabel("measured control value $k$"); ax.set_ylabel(r"$\Pr[k]$")
ax.set_title(r"$N=21,\ a=2,\ r=6,\ n=10$: off-grid peaks", pad=8); ax.legend(loc="lower left")
ax.text(512,1e-7, r"$k/2^{n}\approx s/6$; CF convergent $\Rightarrow r=6$", fontsize=7, ha="center", bbox=dict(fc="white",ec="#bbb"))
label(ax,"(b)")

# (c) Fejer kernel profile
ax = fig.add_subplot(gs[1,0]); u = np.linspace(-3,3,1201)
for nn,c in zip([2,3,4,6],[C[0],C[1],C[2],C[5]]):
    Qn=2**nn; ax.plot(u, fejer(u/Qn,Qn), color=c, lw=1.6, label=f"$n={nn}$")
ax.plot(u, np.sinc(u)**2, "k--", lw=1.4, label=r"$n\to\infty$: $\mathrm{sinc}^{2}u$")
ax.axhline(4/np.pi**2, color="k", ls=":"); ax.text(1.55, 4/np.pi**2+0.015, r"$4/\pi^{2}\approx0.405$", fontsize=8)
ax.axvspan(-0.5,0.5,color=C[4],alpha=0.3); ax.text(0,0.55,r"$|\delta_{s,k}|\leq 2^{-(n+1)}$", ha="center", fontsize=7.5)
ax.set_xlabel(r"$u=2^{n}\delta_{s,k}$"); ax.set_ylabel(r"$\Pr[k\,|\,s]$"); ax.set_title("Phase-estimation kernel, Eq. (fejer)"); ax.legend(loc="upper right",fontsize=7)
label(ax,"(c)")

# (d) success probability vs n
ax = fig.add_subplot(gs[1,1])
cases = [(15,7),(21,2),(35,2),(77,2),(143,2)]
for i,(N,a_) in enumerate(cases):
    r = order(a_,N); nN = ceil(log2(N)); ns = list(range(max(2,nN-1), 2*nN+4))
    ps=[]
    for n in ns:
        Q=2**n; P=order_dist(a_,N,n)
        ps.append(sum(P[k] for k in range(1,Q) if P[k]>1e-14 and recovers(k,Q,a_,N,r)))
    col = plt.cm.plasma(i/5.2)
    ax.plot(ns, ps, "-o", ms=3, color=col, label=f"$N={N}$, $r={r}$")
    bound = 4/np.pi**2*int(totient(r))/r
    ax.axhline(bound, color=col, ls=":", lw=1)
    print(N, "r",r, "final", ps[-1], "bound", bound)
    ax.axvline(2*nN, color=col, ls="--", lw=0.6, alpha=0.6)
ax.set_xlabel("control qubits $n$"); ax.set_ylabel(r"single-run $\Pr[\text{recover }r]$")
ax.set_title(r"Order recovery; dashed: $n=2n_N$, dotted: $\frac{4}{\pi^{2}}\frac{\varphi(r)}{r}$"); ax.legend(loc="lower right", fontsize=6.5); ax.set_ylim(0,1.02)
label(ax,"(d)")

# (e) resources, Eq. (shorres)
ax = fig.add_subplot(gs[2,0]); nN = np.arange(256, 8193, 16)
Tof = 0.3*nN**3 + 5e-4*nN**3*np.log2(nN); Lq = 2*nN+3
ax.loglog(nN, Tof, color=C[0], lw=2, label=r"$N_{\mathrm{Toff}}$ (left)")
ax.set_xlabel(r"modulus size $n_N$ (bits)"); ax.set_ylabel("Toffoli gates", color=C[0])
ax2 = ax.twinx(); ax2.loglog(nN, Lq, color=C[1], lw=2, label=r"$N_{\mathrm{logical}}=2n_N+3$ (right)"); ax2.set_ylabel("logical qubits", color=C[1]); ax2.grid(False)
for b in (1024,2048,3072,4096):
    t = 0.3*b**3+5e-4*b**3*np.log2(b); ax.plot([b],[t],"ko",ms=4); ax.annotate(f"RSA-{b}\n{t:.1e}", (b,t),(b*1.12,t*0.16), fontsize=6.5, arrowprops=dict(arrowstyle="-",lw=0.5))
h1,l1=ax.get_legend_handles_labels(); h2_,l2=ax2.get_legend_handles_labels(); ax.legend(h1+h2_, l1+l2, loc="lower right", fontsize=7)
ax.set_title("Logical resources of Shor's algorithm")
ax.set_ylim(1e6,1e12); ax2.set_ylim(1e2,1e5)
from matplotlib.ticker import FixedLocator, FixedFormatter
ax.xaxis.set_major_locator(FixedLocator([256,512,1024,2048,4096,8192])); ax.xaxis.set_major_formatter(FixedFormatter(["256","512","1024","2048","4096","8192"])); ax.minorticks_off(); ax2.minorticks_off()
label(ax,"(e)")

# (f) RSA vs ECC at equal classical security
ax = fig.add_subplot(gs[2,1])
lam=[112,128,192,256]; rsa=[2048,3072,7680,15360]; ecc=[224,256,384,512]
tr = [0.3*b**3+5e-4*b**3*np.log2(b) for b in rsa]
te = [(448*np.log2(b)+4090)*b**3 for b in ecc]
qr = [2*b+3 for b in rsa]; qe=[9*b+2*ceil(np.log2(b))+10 for b in ecc]
x = np.arange(4); w=0.38
ax.bar(x-w/2, tr, w, color=C[0], label="RSA"); ax.bar(x+w/2, te, w, color=C[1], label="ECC (prime curve)")
ax.set_yscale("log"); ax.set_ylim(1e8, 5e13)
for i in range(4):
    ax.text(x[i]-w/2, tr[i]*1.5, f"{qr[i]:,}", ha="center", fontsize=6.5); ax.text(x[i]+w/2, te[i]*1.5, f"{qe[i]:,}", ha="center", fontsize=6.5)
ax.set_xticks(x); ax.set_xticklabels([f"{l}-bit\nRSA-{b}\nECC-{e}" for l,b,e in zip(lam,rsa,ecc)], fontsize=7)
ax.set_ylabel("Toffoli gates"); ax.set_title("Quantum cost at equal classical security"); ax.legend(loc="upper left"); ax.text(0.99,0.02,"numbers above bars: logical qubits", transform=ax.transAxes, ha="right", fontsize=6.5)
print("ECC256 q,T:", qe[1], te[1])
label(ax,"(f)")
save(fig,"fig9"); print("fig9 ok")
