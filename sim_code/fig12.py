from style import *
from scipy.optimize import brentq
rng = np.random.default_rng(2026)
def h2(x):
    x=np.clip(x,1e-300,1-1e-16); return -x*np.log2(x)-(1-x)*np.log2(1-x)
fig = plt.figure(figsize=(10,12)); gs = fig.add_gridspec(3,2,hspace=0.42,wspace=0.32)

# (a) Monte-Carlo intercept-resend
ax = fig.add_subplot(gs[0,0]); nq=400000; fs=np.linspace(0,1,21); Qm=[]; Qe=[]; sift=[]
for f in fs:
    a=rng.integers(0,2,nq); b=rng.integers(0,2,nq); bp=rng.integers(0,2,nq)
    I=rng.random(nq)<f; e=rng.integers(0,2,nq); r1=rng.integers(0,2,nq); r2=rng.integers(0,2,nq)
    eb=np.where(e==b,a,r1)
    bob=np.where(I, np.where(bp==e,eb,r2), np.where(bp==b,a,r2))
    S=(b==bp); err=(bob!=a)[S]; Qm.append(err.mean()); Qe.append(np.sqrt(err.mean()*(1-err.mean())/S.sum())); sift.append(S.mean())
print("sifted fraction (mean)", np.mean(sift))
Qm=np.array(Qm); ax.errorbar(fs,Qm,yerr=3*np.array(Qe),fmt="o",color=C[1],ms=4,capsize=2,label=f"Monte Carlo, $n={nq:,}$ (3$\\sigma$)")
ax.plot(fs,fs/4,color=C[0],lw=2,label=r"theory $Q=f_{\mathrm{Eve}}/4$")
ax.axhline(0.11,color="k",ls="--",lw=1); ax.text(0.02,0.117,r"$Q=0.110$ ($r=0$)",fontsize=7.5)
ax.axvline(0.44,color="k",ls=":",lw=1); ax.text(0.455,0.015,"$f_{\\mathrm{Eve}}=0.44$",fontsize=7.5)
ax.annotate("full intercept–resend:\n$Q=25\\%$",(1.0,0.25),(0.55,0.22),fontsize=7.5,arrowprops=dict(arrowstyle="->"))
ax.set_xlabel(r"fraction of qubits intercepted $f_{\mathrm{Eve}}$"); ax.set_ylabel("sifted-key QBER $\\hat{Q}$"); ax.set_title("BB84 sifting and intercept–resend attack"); ax.legend(loc="upper left",fontsize=7,bbox_to_anchor=(0.0,0.85))
print("MC max dev from f/4 (sigma):", np.max(np.abs(Qm-fs/4)/np.maximum(Qe,1e-9)))
label(ax,"(a)")

# (b) secret-key fraction
ax = fig.add_subplot(gs[0,1]); Q=np.linspace(1e-4,0.2,800)
for fe,c in zip([1.0,1.1,1.2,1.5],[C[0],C[1],C[2],C[5]]):
    r=1-(1+fe)*h2(Q); ax.plot(Q,r,color=c,lw=2,label=f"$f_{{\\mathrm{{EC}}}}={fe}$")
    Qc=brentq(lambda q:1-(1+fe)*h2(q),1e-3,0.3); ax.plot([Qc],[0],"o",color=c,mec="k",ms=6); print("f",fe,"Q_c=%.4f"%Qc)
ax.axhline(0,color="k",lw=0.8); ax.set_ylim(-0.4,1.02); ax.set_xlim(0,0.2)
ax.fill_between(Q,-0.4,0,color=C[0],alpha=0.12); ax.text(0.125,-0.25,"no secret key",fontsize=8)
ax.set_xlabel("QBER $Q$"); ax.set_ylabel(r"$r=1-(1+f_{\mathrm{EC}})\,h_2(Q)$"); ax.set_title(r"Asymptotic key fraction, Eq. (bb84k)"); ax.legend(loc="upper right")
label(ax,"(b)")

# decoy-state GLLP model
aLoss=0.21; etaB=0.045; Y0=1.7e-6; ed=0.033; fec=1.22; e0=0.5
def gllp(L, mu):
    eta=10**(-aLoss*L/10)*etaB
    Qmu=Y0+1-np.exp(-eta*mu); Emu=(e0*Y0+ed*(1-np.exp(-eta*mu)))/Qmu
    Y1=Y0+eta-Y0*eta; e1=(e0*Y0+ed*eta)/Y1; Q1=Y1*mu*np.exp(-mu)
    R=0.5*(Q1*(1-h2(e1))-Qmu*fec*h2(Emu))
    return R,Qmu,Emu,e1,eta
Ls=np.linspace(0,200,801); mus=np.linspace(0.02,1.2,300)
Rg=np.array([[gllp(L,m)[0] for m in mus] for L in Ls]); Ropt=np.maximum(Rg.max(axis=1),0); muopt=mus[Rg.argmax(axis=1)]
Lmax=Ls[np.where(Ropt>0)[0][-1]]; print("max distance (decoy, optimal mu): %.1f km"%Lmax, " R(0)=%.3e"%Ropt[0], "R(50km)=%.3e"%Ropt[200])
# (c)
ax = fig.add_subplot(gs[1,0]); ok=Ropt>0
ax.semilogy(Ls[ok],Ropt[ok],color=C[0],lw=2,label=r"GLLP + decoy, optimised $\mu$")
for mfix,cc in ((0.1,C[1]),(1.0,C[2])):
    Rf=np.array([gllp(L,mfix)[0] for L in Ls]); ax.semilogy(Ls[Rf>0],Rf[Rf>0],color=cc,lw=1.6,ls="--",label=f"fixed $\\mu={mfix}$")
eta_tot=10**(-aLoss*Ls/10)*etaB; ax.semilogy(Ls,-np.log2(1-eta_tot),"k--",lw=1.2,label=r"PLOB bound $-\log_2(1-\eta)$")
ax.set_ylim(1e-9,1); ax.set_xlim(0,200); ax.set_xlabel("fibre length $L$ (km)"); ax.set_ylabel("secret bits per pulse")
ax.set_title("Decoy-state GLLP rate, Eq. (gllp)"); ax.legend(loc="upper right",fontsize=7)
ax.text(5,3e-9,f"GYS-type parameters: $\\alpha={aLoss}$ dB/km, $\\eta_B={etaB}$,\n$Y_0={Y0:g}$, $e_d={ed}$, $f={fec}$; reach $\\approx{Lmax:.0f}$ km",fontsize=6.5,bbox=dict(fc="white",ec="#bbb"))
label(ax,"(c)")

# (d)
ax = fig.add_subplot(gs[1,1]); Rr,Qmu,Emu,e1,eta=gllp(Ls,0.5)
ax.plot(Ls,Emu*100,color=C[0],lw=2,label=r"$E_\mu$ (overall QBER, $\mu=0.5$)"); ax.plot(Ls,e1*100,color=C[2],lw=2,ls="--",label=r"$e_1$ (single-photon error)")
ax.axhline(11,color="k",ls=":",lw=1); ax.text(3,11.8,"11% ($r=0$ for ideal BB84)",fontsize=7); ax.set_ylim(0,52); ax.set_xlabel("fibre length $L$ (km)"); ax.set_ylabel("error rate (%)")
ax2=ax.twinx(); ax2.semilogy(Ls,Qmu,color=C[1],lw=1.6,label=r"gain $Q_\mu$ (right)"); ax2.set_ylabel(r"gain $Q_\mu$"); ax2.grid(False); ax2.set_ylim(1e-7,1e2)
h1,l1=ax.get_legend_handles_labels(); h2_,l2=ax2.get_legend_handles_labels(); ax.legend(h1+h2_,l1+l2,loc="upper left",fontsize=7)
ax.set_title("Dark-count-limited error growth"); label(ax,"(d)")

# (e) finite key
ax = fig.add_subplot(gs[2,0]); Ns=np.logspace(3,9,200); eps_sec=1e-10; eps_pa=1e-10; ff=1.16
def finite_frac(Ns,Qh):
    k=0.1*Ns; n=0.9*Ns
    mu=np.sqrt((n+k)/(n*k)*(k+1)/k*np.log(1/eps_sec))
    l=n*(1-h2(Qh+mu))-ff*n*h2(Qh)-2*np.log2(1/eps_pa)
    return np.maximum(l,0)/Ns
for Qh,c in zip([0.01,0.02,0.04,0.06],[C[1],C[5],C[2],C[0]]):
    ax.semilogx(Ns,finite_frac(Ns,Qh),color=c,lw=1.8,label=f"$\\hat Q={Qh:.2f}$"); ax.axhline(0.9*(1-(1+ff)*h2(Qh)) if False else max(0.9*(1-h2(Qh)-ff*h2(Qh)),0),color=c,ls=":",lw=0.9)
ax.set_xlabel("sifted bits $N_s$"); ax.set_ylabel(r"final key fraction $\ell/N_s$"); ax.set_ylim(0,0.9); ax.set_title(r"Finite-key penalty, Eq. (finitekey)")
ax.legend(loc="lower right",fontsize=7,title=r"$\epsilon_{\mathrm{sec}}=\epsilon_{\mathrm{PA}}=10^{-10}$, $f=1.16$",title_fontsize=6.5)
print("N_s for positive key at Q=0.02:", Ns[np.where(finite_frac(Ns,0.02)>0)[0][0]], "; at 0.06:", Ns[np.where(finite_frac(Ns,0.06)>0)[0][0]] if (finite_frac(Ns,0.06)>0).any() else None)
label(ax,"(e)")

# (f) heat map
ax = fig.add_subplot(gs[2,1]); LL,MM=np.meshgrid(Ls,mus,indexing="ij"); Z=np.log10(np.maximum(Rg,1e-10))
cs=ax.contourf(Ls,mus,Z.T,levels=np.arange(-10,0.1,0.5),cmap="viridis"); cb=plt.colorbar(cs,ax=ax); cb.set_label(r"$\log_{10}R$ (bits/pulse)")
ax.plot(Ls[ok],muopt[ok],"w-",lw=2,label=r"optimal $\mu(L)$"); ax.set_xlabel("fibre length $L$ (km)"); ax.set_ylabel(r"mean photon number $\mu$"); ax.set_title(r"Key-rate landscape over $(L,\mu)$"); ax.legend(loc="upper right",fontsize=7); ax.grid(False)
print("optimal mu at 0,50,100,150 km:", [round(muopt[np.argmin(abs(Ls-x))],2) for x in (0,50,100,150)])
label(ax,"(f)")
save(fig,"fig12"); print("fig12 ok")
