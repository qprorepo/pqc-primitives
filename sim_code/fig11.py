from style import *
from matplotlib.patches import Arc, FancyArrowPatch
fig = plt.figure(figsize=(10, 12)); gs = fig.add_gridspec(3,2,hspace=0.42,wspace=0.32)
def Pj(j, M, N): th = np.arcsin(np.sqrt(M/N)); return np.sin((2*j+1)*th)**2

# (a) geometry of one Grover iteration, N=16
ax = fig.add_subplot(gs[0,0]); N=16; th=np.arcsin(1/np.sqrt(N))
t = np.linspace(0,np.pi/2*1.15,200); ax.plot(np.cos(t),np.sin(t),color="#aaaaaa",lw=1)
ax.axhline(0,color="k",lw=0.8); ax.axvline(0,color="k",lw=0.8)
cols=[C[3],C[1],C[2],C[5],C[0]]
for k in range(5):
    ang=(2*k+1)*th
    ax.add_patch(FancyArrowPatch((0,0),(np.cos(ang),np.sin(ang)),arrowstyle="-|>",mutation_scale=12,color=cols[k],lw=1.8))
    rr=1.13 if k>0 else 1.0; ax.text(rr*np.cos(ang)+(0.0 if k>0 else 0.02),rr*np.sin(ang)+(0.0 if k>0 else -0.13),f"$k={k}$, $P={np.sin(ang)**2:.3f}$",fontsize=6.5,ha="center" if k>0 else "left",va="center",color=cols[k])
ax.plot([0,1.25*np.cos(th)],[0,1.25*np.sin(th)],"k--",lw=0.8); ax.text(0.55,0.33,r"mirror of $\mathcal{D}$: $|\psi_0\rangle$",fontsize=6.5,rotation=14)
ax.plot([0,np.cos(-th)],[0,np.sin(-th)],":",color=C[0],lw=1.2); ax.text(0.72,-0.20,r"$\mathcal{O}|\psi_0\rangle$ (angle $-\theta$)",fontsize=6.5,color=C[0])
ax.add_patch(Arc((0,0),0.5,0.5,theta1=0,theta2=np.degrees(th),color="k")); ax.text(0.30,0.02,r"$\theta$",fontsize=8)
ax.set_aspect("equal"); ax.set_xlim(-0.75,1.5); ax.set_ylim(-0.35,1.4)
ax.set_xlabel(r"amplitude on $|w^{\perp}\rangle$"); ax.set_ylabel(r"amplitude on $|w\rangle$")
ax.set_title(r"Rotation picture, $N=16$: $\theta=\arcsin(1/4)$, each step $+2\theta$")
label(ax,"(a)")

# (b) noisy Grover (global depolarising per iteration) with density-matrix verification
n=10; N=2**n; j=np.arange(0,100)
ax = fig.add_subplot(gs[0,1])
def noisy(jv, lam, N, M=1): return (1-lam)**jv*Pj(jv,M,N) + (1-(1-lam)**jv)/N
# brute-force check, n=6
n6=6; N6=2**n6; w=5; psi=np.ones(N6)/np.sqrt(N6); O=np.eye(N6); O[w,w]=-1; Dm=2*np.outer(psi,psi)-np.eye(N6); G=Dm@O
for lam in (0.0,0.02,0.1):
    rho=np.outer(psi,psi); err=0
    for jj in range(1,12):
        rho=G@rho@G.T; rho=(1-lam)*rho+lam*np.eye(N6)/N6
        err=max(err,abs(rho[w,w]-noisy(jj,lam,N6)))
    print(f"density-matrix check lam={lam}: max err {err:.2e}")
for lam,c in zip([0,1e-3,3e-3,1e-2,3e-2],[C[3],C[1],C[2],C[5],C[0]]):
    y=noisy(j,lam,N); ax.plot(j,y,color=c,lw=1.8,label=r"$\lambda=%g$"%lam); i0=np.argmax(y[:40]); ax.plot(j[i0],y[i0],"o",color=c,mec="k",ms=5)
    print("lam",lam,"jopt",j[i0],"Pmax %.3f"%y[i0])
ax.axvline(np.pi/4*np.sqrt(N),color="k",ls=":",lw=1); ax.text(np.pi/4*np.sqrt(N)+1,0.55,r"$\frac{\pi}{4}\sqrt{N}=25$",fontsize=7.5)
ax.set_xlabel("Grover iterations $j$"); ax.set_ylabel("success probability"); ax.set_title(r"Depolarising noise per iteration, $N=2^{10}$"); ax.legend(loc="upper right",fontsize=7,title=r"$P_j=(1-\lambda)^jP^{\mathrm{id}}_j+\frac{1-(1-\lambda)^j}{N}$",title_fontsize=7)
label(ax,"(b)")

# (c) multiple marked items, iterations normalised by j* = pi/(4 theta)
ax = fig.add_subplot(gs[1,0]); N=1024
for M,c in zip([1,4,16,64,256],[C[3],C[1],C[2],C[5],C[0]]):
    th=np.arcsin(np.sqrt(M/N)); jstar=np.pi/(4*th); xx=np.linspace(0,2.0,600)
    ax.plot(xx,np.sin((2*xx*jstar+1)*th)**2,"-",color=c,lw=1.3,alpha=0.8,label=f"$M={M}$ ($j^{{\\star}}={int(np.floor(jstar))}$)")
    ji=np.arange(0,int(2*jstar)+1); ax.plot(ji/jstar,Pj(ji,M,N),"o",color=c,ms=3.5 if M<64 else 5,mec="k",mew=0.4)
ax.axvline(1,color="k",ls=":",lw=1); ax.set_xlim(0,2); ax.set_ylim(-0.02,1.05)
ax.set_xlabel(r"iterations in units of $\pi/(4\theta)$ (dots: integer $j$)"); ax.set_ylabel(r"$P=\sin^{2}((2j+1)\theta)$"); ax.set_title(r"Marked-item multiplicity, $N=1024$, $\theta=\arcsin\sqrt{M/N}$")
ax.legend(loc="lower center",fontsize=6.5,ncol=3)
print("M=256: P(j=1)=",Pj(1,256,1024))
label(ax,"(c)")

# (d) quantum counting distribution
def counting_dist(N,M,t):
    Q=2**t; phi=2*np.arcsin(np.sqrt(M/N)); k=np.arange(Q)
    def F(d):
        d=np.asarray(d,float); out=np.ones_like(d); m=np.abs(np.sin(np.pi*d))>1e-12
        out[m]=np.sin(np.pi*Q*d[m])**2/(Q**2*np.sin(np.pi*d[m])**2); return out
    P=0.5*F(phi/(2*np.pi)-k/Q)+0.5*F(1-phi/(2*np.pi)-k/Q)
    return k,P,N*np.sin(np.pi*k/Q)**2
ax = fig.add_subplot(gs[1,1]); N=256; M=22
for t,c in zip([3,4,7,8],[C[0],C[1],C[2],C[5]]):
    k,P,Mt=counting_dist(N,M,t); Mr=np.round(Mt,9); u,inv=np.unique(Mr,return_inverse=True); Pu=np.bincount(inv,weights=P); off=(t-5.5)*0.12; ax.vlines(u+off,0,Pu,color=c,lw=1.2); ax.plot(u+off,Pu,"o",ms=4,color=c,label=f"$t={t}$")
    print("t",t,"sumP",P.sum())
ax.axvline(M,color="k",ls="--",lw=1); ax.text(M+0.6,0.9,"true $M=22$",fontsize=7.5)
ax.set_xlim(0,45); ax.set_ylim(0,1.0); ax.set_xlabel(r"estimate $\tilde{M}=N\sin^{2}(\tilde{\varphi}/2)$"); ax.set_ylabel(r"$\Pr[\tilde{M}]$"); ax.set_title(r"Quantum counting, $N=256$, $M=22$"); ax.legend(loc="upper right")
label(ax,"(d)")

# (e) accuracy vs bound
ax = fig.add_subplot(gs[2,0]); ts=np.arange(3,13)
for M,c in zip([1,10,64],[C[1],C[0],C[2]]):
    q=[];b=[]
    for t in ts:
        k,P,Mt=counting_dist(N,M,t); e=np.abs(Mt-M); o=np.argsort(e); cum=np.cumsum(P[o]); q.append(e[o][np.searchsorted(cum,8/np.pi**2)])
        b.append(np.pi*2.0**(-t)*(2*np.sqrt(M*(N-M))+np.pi*N*2.0**(-t)))
    ax.semilogy(ts,np.maximum(q,1e-6),"-o",color=c,ms=4,label=f"$M={M}$: error at 81% prob.")
    ax.semilogy(ts,b,"--",color=c,lw=1.2)
    print("M",M,"bound holds:",all(np.array(q)<=np.array(b)+1e-9))
ax.plot([],[],"k--",label=r"bound $\pi2^{-t}(2\sqrt{M(N-M)}+\pi N2^{-t})$")
ax.set_xlabel("ancilla qubits $t$"); ax.set_ylabel(r"$|\tilde{M}-M|$"); ax.set_title(r"Counting error vs. bound ($N=256$)"); ax.legend(loc="upper right",fontsize=6.5)
label(ax,"(e)")

# (f) depth-limited Grover, Eq. (maxdepth)
ax = fig.add_subplot(gs[2,1])
for nb,c in zip([128,192,256],[C[1],C[2],C[0]]):
    jopt=np.log2(np.pi/4)+nb/2; x=np.linspace(0,jopt,300)
    tot = np.log2(np.pi**2/16)+nb-x; Pp = np.log2(np.pi**2/16)+nb-2*x
    ax.plot(x,tot,color=c,lw=2,label=f"$N=2^{{{nb}}}$: $\\log_2(\\#\\mathcal{{O}}\\text{{ calls}})$")
    ax.plot(x,np.maximum(Pp,0),"--",color=c,lw=1.5)
    ax.plot([jopt],[np.log2(np.pi/4)+nb/2],"o",color=c,mec="k",ms=6)
    ax.plot([0],[nb],"s",color=c,mec="k",ms=5)
ax.plot([],[],"k--",label=r"$\log_2P$ parallel instances")
ax.set_xlabel(r"$\log_2 j_{\max}$, with $j_{\max}=D_{\max}/d_{\mathcal{O}}$ oracle calls per run"); ax.set_ylabel(r"$\log_2$ of quantity")
ax.set_title(r"Depth-limited Grover, $G_{\mathrm{total}}/G_{\mathcal{O}}=\frac{\pi^{2}}{16}N/j_{\max}$")
ax.legend(loc="upper right",fontsize=6.5); ax.set_xlim(-3,134)
ax.text(2,20,"squares: classical $2^{n}$ (j=1)\ncircles: fully serial Grover, $P=1$",fontsize=7,bbox=dict(fc="white",ec="#bbb"))
label(ax,"(f)")
save(fig,"fig11"); print("fig11 ok")
