from style import *
from itertools import product
from math import ceil, log2
# ---------------- stabilizer-code machinery (binary symplectic form) ----------------
PAR = np.array([bin(i).count("1")&1 for i in range(2**9)], dtype=np.uint8)
def pauli_from_str(s):
    x=z=0
    for i,ch in enumerate(s):
        if ch in "XY": x |= 1<<i
        if ch in "ZY": z |= 1<<i
    return x,z
def sp(a,b):  # symplectic product of (x,z) pairs
    return int(PAR[(a[0]&b[1])] ^ PAR[(a[1]&b[0])])
def build(gens, LX, LZ, n):
    G=[pauli_from_str(g) for g in gens]; return G, pauli_from_str(LX), pauli_from_str(LZ), n
steane_H = ["0001111","0110011","1010101"]
st_gens = ["".join("X" if c=="1" else "I" for c in h) for h in steane_H] + ["".join("Z" if c=="1" else "I" for c in h) for h in steane_H]
steane = build(st_gens, "X"*7, "Z"*7, 7)
def shor_str(pos, P, n=9): return "".join(P if i in pos else "I" for i in range(n))
shor_gens = [shor_str({0,1},"Z"), shor_str({1,2},"Z"), shor_str({3,4},"Z"), shor_str({4,5},"Z"), shor_str({6,7},"Z"), shor_str({7,8},"Z"),
             shor_str(set(range(0,6)),"X"), shor_str(set(range(3,9)),"X")]
shor = build(shor_gens, "Z"*9, "X"*9, 9)    # Xbar=Z^{x9}, Zbar=X^{x9} for |0_L>=(|000>+|111>)^3
def all_errors(code):
    G,LX,LZ,n = code
    idx = np.arange(4**n, dtype=np.int64); x = (idx & (2**n-1)).astype(np.int64); z = (idx >> n).astype(np.int64)
    wt = np.array([bin(v).count("1") for v in range(2**n)])[(x|z)]
    syn = np.zeros(len(idx), dtype=np.int64)
    for j,g in enumerate(G):
        syn |= ((PAR[x & g[1]] ^ PAR[z & g[0]]).astype(np.int64) << j)
    cl = ((PAR[x & LZ[1]] ^ PAR[z & LZ[0]]).astype(np.int64)) | (((PAR[x & LX[1]] ^ PAR[z & LX[0]]).astype(np.int64))<<1)
    return wt, syn*4+cl, len(G)
def pL_curve(code, ps):
    wt,key,ng = all_errors(code); n=code[3]; out=[]
    for p in ps:
        pr = (p/3.0)**wt * (1-p)**(n-wt)
        Pk = np.bincount(key, weights=pr, minlength=4*2**ng).reshape(2**ng,4)
        out.append(1 - Pk.max(axis=1).sum())
    return np.array(out)

# sanity: stabilizer generators commute pairwise, logicals commute with stabilizers and anticommute with each other
for nm,code in (("Steane",steane),("Shor",shor)):
    G,LX,LZ,n=code
    assert all(sp(a,b)==0 for a in G for b in G); assert all(sp(a,LX)==0 and sp(a,LZ)==0 for a in G); assert sp(LX,LZ)==1
    print(nm,"stabilizer algebra OK")

fig = plt.figure(figsize=(10,12)); gs = fig.add_gridspec(3,2,hspace=0.45,wspace=0.55)

# (a) exact logical error rate with ML decoding
ax = fig.add_subplot(gs[0,0]); ps = np.logspace(-3, np.log10(0.5), 70)
res={}
for nm,code,c in (("Steane [[7,1,3]]",steane,C[0]),("Shor [[9,1,3]]",shor,C[1])):
    pl = pL_curve(code, ps); res[nm]=pl
    ax.loglog(ps, pl, color=c, lw=2, label=nm)
    # quadratic coefficient and pseudo-threshold
    i0 = 3; cq = pl[i0]/ps[i0]**2
    cross = np.where(pl>ps)[0]; pth = ps[cross[0]] if len(cross) else np.nan
    print(nm, "c(p^2)=%.1f"%cq, "pseudo-threshold ~ %.3f"%pth)
    ax.plot(ps, cq*ps**2, ":", color=c, lw=1)
    ax.plot([pth],[pth],"o",color=c,mec="k",ms=6,zorder=5); ax.annotate(f"$p^*\\approx{pth:.3f}$", (pth,pth), (pth*(0.12 if "Steane" in nm else 0.07), pth*(0.012 if "Steane" in nm else 0.003)), fontsize=7, color=c, arrowprops=dict(arrowstyle="-",color=c,lw=0.6))
ax.loglog(ps, ps, "k--", lw=1.2, label=r"unencoded qubit, $p_L=p$")
ax.set_xlabel("physical depolarising probability $p$"); ax.set_ylabel(r"logical error rate $p_L$")
ax.set_title("Exact ML-decoded logical error rate"); ax.legend(loc="lower right")
ax.text(1.3e-3, 0.08, r"dotted: $c\,p^{2}$ (distance 3)", fontsize=7); ax.set_ylim(1e-8,1)
label(ax,"(a)")

# (b) surface code, Eq. (logicalerr)
A, pth_ = 0.1, 1e-2
def pL_surf(p,d): return A*(p/pth_)**((d+1)//2)
ax = fig.add_subplot(gs[0,1]); ds = np.arange(3,61,2)
for p,c in zip([5e-4,1e-3,2e-3,5e-3],[C[5],C[1],C[2],C[0]]):
    ax.semilogy(ds, pL_surf(p,ds), "-", color=c, lw=1.8, label=f"$p={p:g}$")
for tgt,nm,ls in ((9.0e-14,"RSA-2048 ($9\\times10^{-14}$)","--"),(3.0e-15,"ECC-256 ($3\\times10^{-15}$)","-."),(6e-43,"AES-256 ($6\\times10^{-43}$)",":")):
    ax.axhline(tgt, color="k", ls=ls, lw=1); ax.text(59, tgt*(30 if "RSA" in nm else (0.002 if "ECC" in nm else 2.5)), nm, ha="right", fontsize=7)
ax.set_ylim(1e-50,1); ax.set_xlabel("code distance $d$"); ax.set_ylabel(r"logical error rate $p_L(d)$")
ax.set_title("Surface-code suppression vs. targets"); ax.legend(loc="lower left", ncol=2, fontsize=6.5)
label(ax,"(b)")

# (c) minimal distance vs p
def dmin(p, tgt):
    for d in range(3,400,2):
        if pL_surf(p,d) <= tgt: return d
    return np.nan
ax = fig.add_subplot(gs[1,0]); pp = np.logspace(-4, np.log10(6e-3), 60)
def Dshor(nb): return 0.3*nb**3+5e-4*nb**3*np.log2(nb)
tg = {"RSA-2048": 1/((2*2048+3)*Dshor(2048)), "RSA-4096": 1/((2*4096+3)*Dshor(4096)), "ECC-256": 1/(2330*(448*8+4090)*256**3)}
for (nm,t),c in zip(tg.items(),[C[0],C[2],C[1]]):
    dd = np.array([dmin(p,t) for p in pp]); ax.semilogx(pp, dd, drawstyle="steps-post", color=c, lw=2, label=f"{nm}: $p_L\\leq{t:.1e}$")
    print(nm,"target %.2e"%t, "d(1e-3)=", dmin(1e-3,t), " qubits/logical =", 2*dmin(1e-3,t)**2-1)
ax.set_xlabel("physical error rate $p$"); ax.set_ylabel("minimal odd distance $d$"); ax.set_title("Required distance, $p_L\\leq 1/(N_{\\mathrm{logical}}D)$")
ax.axvline(1e-3, color="k", ls=":", lw=1); ax.legend(loc="upper left", fontsize=6.5)
ax2 = ax.twinx(); ax2.set_ylim(*[2*v**2-1 for v in ax.get_ylim()]); ax2.set_ylabel(r"qubits per logical qubit $2d^{2}-1$"); ax2.grid(False)
label(ax,"(c)")

# (d) memory-only footprint heat map
ax = fig.add_subplot(gs[1,1]); nbs = np.arange(512, 4097, 128); pgrid = np.logspace(-4, np.log10(5e-3), 60)
Z = np.zeros((len(nbs), len(pgrid)))
for i,nb in enumerate(nbs):
    Nl = 2*nb+3; t = 1/(Nl*Dshor(nb))
    for j,p in enumerate(pgrid): Z[i,j] = Nl*(2*dmin(p,t)**2-1)
cs = ax.contourf(pgrid, nbs, np.log10(Z), levels=np.arange(5.0,8.01,0.25), cmap="viridis")
ct = ax.contour(pgrid, nbs, np.log10(Z), levels=[6,7], colors="w", linewidths=1.5); ax.clabel(ct, fmt=lambda v: f"$10^{{{int(v)}}}$", fontsize=8)
ax.set_xscale("log"); ax.set_xlabel("physical error rate $p$"); ax.set_ylabel("modulus size $n_N$ (bits)")
cb = plt.colorbar(cs, ax=ax); cb.set_label(r"$\log_{10}\,[N_{\mathrm{logical}}(2d^{2}-1)]$")
ax.plot([1e-3],[2048],"r*",ms=11); ax.annotate("RSA-2048, $p=10^{-3}$\n(memory only, no factories)", (1e-3,2048),(1.2e-4,3350), color="w", fontsize=7, arrowprops=dict(arrowstyle="->",color="w"))
print("RSA-2048 @1e-3 footprint:", 4099*(2*dmin(1e-3,tg['RSA-2048'])**2-1))
ax.set_title("Memory-only qubit footprint"); ax.grid(False)
from matplotlib.ticker import FixedLocator, FixedFormatter
ax.xaxis.set_major_locator(FixedLocator([1e-4,1e-3])); ax.xaxis.set_major_formatter(FixedFormatter(["$10^{-4}$","$10^{-3}$"])); ax.minorticks_off()
label(ax,"(d)")

# (e) Knill-Laflamme classification (Steane, errors of weight <=2)
G,LX,LZ,n = steane
paulis=[(0,0)]
for q in range(n):
    for (xx,zz) in ((1,0),(1,1),(0,1)): paulis.append((xx<<q, zz<<q))
n1=len(paulis)
for q1 in range(n):
    for q2 in range(q1+1,n):
        for a in ((1,0),(1,1),(0,1)):
            for b in ((1,0),(1,1),(0,1)): paulis.append(((a[0]<<q1)|(b[0]<<q2), (a[1]<<q1)|(b[1]<<q2)))
M = len(paulis); K = np.zeros((M,M), dtype=np.int8)
for i,a in enumerate(paulis):
    for j,b in enumerate(paulis):
        q = (a[0]^b[0], a[1]^b[1])
        if any(sp(q,g) for g in G): K[i,j]=0           # detectable: P E P = 0
        elif sp(q,LX)==0 and sp(q,LZ)==0: K[i,j]=1     # in S: alpha_ab = 1
        else: K[i,j]=2                                  # logical operator: KL violated
ax = fig.add_subplot(gs[2,0])
from matplotlib.colors import ListedColormap
ax.imshow(K, cmap=ListedColormap(["#ffffff","#348ABD","#E24A33"]), interpolation="nearest"); ax.grid(False)
ax.axhline(n1-0.5,color="k",lw=0.8); ax.axvline(n1-0.5,color="k",lw=0.8)
v1 = int((K[:n1,:n1]==2).sum()); vall = int((K==2).sum())
print("KL violations: wt<=1 set:", v1, "; wt<=2 set:", vall, "of", M*M)
ax.set_xlabel(r"error $E_b$ (weight $\leq2$, 211 operators)"); ax.set_ylabel(r"error $E_a$")
ax.set_title(r"Knill–Laflamme test, Steane code")
from matplotlib.patches import Patch
ax.legend(handles=[Patch(fc="#ffffff",ec="k",label=r"$PE_a^{\dagger}E_bP=0$"),Patch(fc="#348ABD",label=r"$E_a^{\dagger}E_b\in\mathcal{S}$ ($\alpha=1$)"),Patch(fc="#E24A33",label="logical: condition violated")], loc="upper right", fontsize=6, bbox_to_anchor=(1.0,-0.16), ncol=1)
ax.text(n1+6, 9, f"weight$\\leq$1 block: {v1} violations", fontsize=7, va="center", bbox=dict(fc="white",ec="#bbb"))
label(ax,"(e)")

# (f) weight enumerators A_w, B_w
Gs=[g for g in G]
S=set()
for m in range(2**len(Gs)):
    x=z=0
    for j,g in enumerate(Gs):
        if (m>>j)&1: x^=g[0]; z^=g[1]
    S.add((x,z))
N=set()
for (x,z) in S:
    for lx in (0,1):
        for lz in (0,1):
            xx=x^(LX[0] if lx else 0)^(LZ[0] if lz else 0); zz=z^(LX[1] if lx else 0)^(LZ[1] if lz else 0); N.add((xx,zz))
wtf = lambda p: bin(p[0]|p[1]).count("1")
Aw=np.bincount([wtf(p) for p in S], minlength=8); Bw=np.bincount([wtf(p) for p in N], minlength=8)
dmin_code = min(wtf(p) for p in N-S)
# quantum MacWilliams check B(x,y)=A(x+3y,x-y)/|S|
for (xv,yv) in ((1.0,0.3),(0.7,1.1),(2.0,-0.4)):
    Ax=lambda X,Y: sum(Aw[w]*X**(7-w)*Y**w for w in range(8))
    assert abs(sum(Bw[w]*xv**(7-w)*yv**w for w in range(8)) - Ax(xv+3*yv, xv-yv)/len(S))<1e-9
print("|S|=",len(S),"|N|=",len(N),"A_w=",Aw.tolist(),"B_w=",Bw.tolist(),"d=",dmin_code, "(MacWilliams verified)")
ax = fig.add_subplot(gs[2,1]); w=np.arange(8)
ax.bar(w-0.2, Aw, 0.4, color=C[1], label=r"stabilizer group $\mathcal{S}$: $A_w$"); ax.bar(w+0.2, Bw, 0.4, color=C[0], label=r"normalizer $N(\mathcal{S})$: $B_w$")
ax.bar(w+0.2, Bw-Aw, 0.4, color="none", edgecolor="k", hatch="//", label=r"logical operators $B_w-A_w$")
for ww in w:
    if Bw[ww]>0: ax.text(ww+0.2, Bw[ww]+2, str(Bw[ww]), ha="center", fontsize=7)
ax.annotate(f"first logical operator at\nweight {dmin_code}  $\\Rightarrow d={dmin_code}$", (dmin_code+0.2, Bw[dmin_code]-Aw[dmin_code]), (0.2, 70), arrowprops=dict(arrowstyle="->",color="k"), fontsize=7.5)
ax.set_xlabel("Pauli weight $w$"); ax.set_ylabel("number of operators"); ax.set_title(r"Steane weight enumerators $A_w$, $B_w$"); ax.legend(loc="upper left", fontsize=6.5)
label(ax,"(f)")
save(fig,"fig10"); print("fig10 ok")
