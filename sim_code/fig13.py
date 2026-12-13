from style import *
from math import lgamma, log, log2, pi, e as E_
from scipy.constants import h as hPl, k as kB
def lbin(n,k): return (lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1))/log(2)
fig = plt.figure(figsize=(10,12)); gs = fig.add_subplot if False else fig.add_gridspec(3,2,hspace=0.42,wspace=0.42)

# (a) root Hermite factor, Eq. (rhf)
def delta(b): return (((pi*b)**(1/b))*b/(2*pi*E_))**(1/(2*(b-1)))
ax = fig.add_subplot(gs[0,0]); bs=np.arange(60,1001)
ax.plot(bs,[delta(b) for b in bs],color=C[0],lw=2,label=r"$\delta_\beta$ (left)")
ax.set_xlabel(r"BKZ block size $\beta$"); ax.set_ylabel(r"root-Hermite factor $\delta_\beta$",color=C[0]); ax.set_ylim(1.002,1.0125)
ax2=ax.twinx(); ax2.plot(bs,0.292*bs,color=C[1],lw=2,label=r"$0.292\beta$ classical"); ax2.plot(bs,0.265*bs,color=C[2],lw=2,ls="--",label=r"$0.265\beta$ quantum")
ax2.set_ylabel("core-SVP security (bits)"); ax2.grid(False)
for lam,nm in ((118,"Kyber-512"),(182,"Kyber-768"),(256,"Kyber-1024")):
    b=lam/0.292; ax2.plot([b],[lam],"k*",ms=9); ax2.annotate(nm,(b,lam),(b-330,lam+25),fontsize=7,arrowprops=dict(arrowstyle="-",lw=0.5))
h1,l1=ax.get_legend_handles_labels(); h2_,l2=ax2.get_legend_handles_labels(); ax.legend(h1+h2_,l1+l2,loc="upper center",fontsize=7)
ax.set_title(r"BKZ quality and core-SVP bits, Eqs. (rhf), (coresvp)")
print("delta(404)=%.5f delta(623)=%.5f delta(877)=%.5f"%(delta(404),delta(623),delta(877)))
label(ax,"(a)")

# (b) uSVP primal attack, Eq. (usvp)
def min_beta(n,q,sig):
    best=None
    for m in range(max(50,n//4), 2*n+1, max(1,n//64)):
        d=m+n+1
        # smallest beta with sigma*sqrt(beta) <= delta^(2beta-d-1) q^(m/d)
        lo,hi=60,min(d-1,3000)
        f=lambda b: sig*np.sqrt(b) <= delta(b)**(2*b-d-1)*q**(m/d)
        # scan
        for b in range(lo,hi):
            if f(b): 
                if best is None or b<best: best=b
                break
    return best
ax = fig.add_subplot(gs[0,1])
ns=np.arange(256,1537,128)
for q,sig,c,lab in ((3329,1.0,C[1],r"$q=3329,\ \sigma=1$"),(3329,1.5,C[0],r"$q=3329,\ \sigma=1.5$"),(8380417,2.0,C[2],r"$q=8380417,\ \sigma=2$")):
    bb=[min_beta(n,q,sig) for n in ns]; ax.plot(ns,bb,"-o",ms=3.5,color=c,lw=1.6,label=lab)
    print(lab,[ (n,b) for n,b in zip(ns,bb)])
b512=min_beta(512,3329,np.sqrt(1.5)); ax.plot([512],[b512],"kx",ms=8,mew=2); print("Kyber-512 with sigma=sqrt(1.5):",b512,"(published",round(118/0.292),")")
for n_,lam,nm in ((512,118,"K-512"),(768,182,"K-768"),(1024,256,"K-1024")):
    ax.plot([n_],[lam/0.292],"k*",ms=10); ax.text(n_+30,lam/0.292-45,nm,fontsize=7)
ax.set_xlabel("LWE dimension $n$ ($=256k$)"); ax.set_ylabel(r"minimal block size $\beta$"); ax.set_title(r"uSVP attack: required $\beta$, Eq. (usvp)"); ax.legend(loc="upper left",fontsize=7)
ax.text(0.97,0.05,"stars: published Kyber core-SVP (classical);\n$\\sigma=1$ model: $n=768,1024$ within 0.5%;\n$\\sigma=\\sqrt{1.5}$: $n=512$ gives 406 vs 404 (x)",transform=ax.transAxes,ha="right",fontsize=6.5)
label(ax,"(b)")

# (c) ISD, Eq. (isd) with an explicit per-iteration cost model
ax = fig.add_subplot(gs[1,0])
def lNLB(n,k,t,p): return lbin(n,t)-lbin(k,p)-lbin(n-k,t-p)
def lcost(n,k,t,p): return lNLB(n,k,t,p)+log2((n-k)**3 + 2.0**lbin(k,p))   # iterations x (Gauss elimination + C(k,p) checks)
for (n,k,t),c,nm in (((3488,2720,64),C[1],"$(3488,2720,64)$"),((6688,5024,128),C[0],"$(6688,5024,128)$")):
    ps=np.arange(0,9); y=np.array([lNLB(n,k,t,p) for p in ps]); yc=np.array([lcost(n,k,t,p) for p in ps])
    ax.plot(ps,y,"-o",color=c,ms=4,lw=1.6,label=nm+": iterations $N_{\\mathrm{LB}}(p)$")
    ax.plot(ps,yc,"--s",color=c,ms=3.5,lw=1.4,label=nm+": total cost (model)")
    ax.axhline(y[0]/2,color=c,ls=":",lw=1); ax.text(8.1,y[0]/2+3,f"Grover-ISD {y[0]/2:.1f}",fontsize=6.5,color=c,ha="right")
    print(nm,"Prange %.1f ; min total cost %.1f at p=%d ; quantum Prange %.1f"%(y[0],yc.min(),ps[yc.argmin()],y[0]/2))
ax.set_xlabel("errors allowed in information set, $p$"); ax.set_ylabel(r"$\log_2$ (count or bit operations)"); ax.set_title(r"Lee–Brickell ISD, Eq. (isd)"); ax.set_ylim(60,350); ax.legend(loc="upper right",fontsize=6)
ax.text(0.02,0.04,r"cost model: $N_{\mathrm{LB}}(p)\,[(n-k)^{3}+\binom{k}{p}]$",transform=ax.transAxes,fontsize=6.5,bbox=dict(fc="white",ec="#bbb"))
label(ax,"(c)")

# (d) Hilbert series degree of regularity over F2
def dreg_F2(n,m):
    # coefficients of (1+z)^n * (1+z^2)^{-m}  up to degree n
    from math import comb
    a=[comb(n,i) for i in range(n+1)]
    b=[0]*(n+1)
    for i in range(0,n//2+1): b[2*i]=(-1)**i*comb(m+i-1,i)
    c=[sum(a[j]*b[d-j] for j in range(d+1)) for d in range(n+1)]
    for d,v in enumerate(c):
        if v<=0: return d
    return n
ax = fig.add_subplot(gs[1,1]); omega=2.81
from math import comb
ns=np.arange(10,161,6)
for ratio,c in zip([1.0,1.25,1.5,2.0],[C[0],C[1],C[2],C[5]]):
    cost=[]
    for n in ns:
        m=int(round(ratio*n)); d=dreg_F2(n,m); cost.append(omega*log2(sum(comb(n,i) for i in range(d+1))))
    ax.plot(ns,cost,"-",color=c,lw=1.8,label=f"$m/n={ratio}$")
    print("m/n",ratio,"dreg(n=64)=",dreg_F2(64,int(round(ratio*64))), "cost(n=128)=%.1f"%cost[list(ns).index(124)] if 124 in ns else "")
ax.plot(ns,ns,"k--",lw=1.2,label=r"exhaustive $2^{n}$"); ax.plot(ns,ns/2,"k:",lw=1.2,label=r"Grover $2^{n/2}$")
ax.set_ylim(0,200); ax.set_xlabel("variables $n$ over $\\mathbb{F}_2$"); ax.set_ylabel(r"$\log_2$ (F4/F5 cost), $\omega=2.81$"); ax.set_title(r"Overdetermination and $d_{\mathrm{reg}}$, Eq. (hilbert)"); ax.legend(loc="upper left",fontsize=7)
label(ax,"(d)")

# (e) Mosca map
from scipy.stats import norm
ax = fig.add_subplot(gs[2,0]); x=np.linspace(0.5,30,200); y=np.linspace(0.5,20,200); X,Y=np.meshgrid(x,y)
def Pexp(med,s): return norm.cdf((np.log(X+Y)-np.log(med))/s)
Z=Pexp(15,0.45); cs=ax.contourf(X,Y,Z,levels=np.linspace(0,1,21),cmap="RdYlGn_r"); cb=plt.colorbar(cs,ax=ax); cb.set_label(r"$\Pr[z<x+y]$")
c1=ax.contour(X,Y,Z,levels=[0.01,0.1,0.5],colors="k",linewidths=1.3); ax.clabel(c1,fmt=lambda v:f"{v:.0%}",fontsize=7)
c2=ax.contour(X,Y,Pexp(25,0.45),levels=[0.1,0.5],colors="k",linewidths=1.0,linestyles="--")
ax.plot(x,15-x,"w-.",lw=1.4); ax.set_ylim(0.5,20); ax.set_xlim(0.5,30)
for (xx,yy,t) in ((2,3,"TLS session\nkeys"),(10,6,"firmware\nsignatures"),(25,8,"health /\nstate records")):
    ax.plot([xx],[yy],"o",color="w",mec="k",ms=6); ax.text(xx+0.8,yy+0.6,t,fontsize=6.5,color="k",bbox=dict(fc="white",alpha=0.7,ec="none",pad=1))
ax.set_ylim(0.5,20); ax.set_xlabel("data lifetime $x$ (years)"); ax.set_ylabel("migration time $y$ (years)"); ax.set_title(r"Mosca inequality $x+y>z$, Eq. (refresh)"); ax.grid(False)
ax.text(0.98,0.03,"solid: median $z$=15 y; dashed: 25 y;\nwhite: $x+y=15$; $\\sigma_{\\ln z}=0.45$ (scenario)",transform=ax.transAxes,fontsize=6,ha="right",bbox=dict(fc="white",alpha=0.8))
label(ax,"(e)")

# (f) Margolus-Levitin, Landauer, Carnot
ax = fig.add_subplot(gs[2,1]); dt=np.logspace(-9,-3,200)
ax.loglog(dt,hPl/(4*dt),color=C[0],lw=2.2,label=r"Margolus–Levitin $h/(4\Delta t)$, Eq. (ml)")
for T,c,nm in ((300,C[3],"300 K"),(4,C[2],"4 K"),(0.015,C[1],"15 mK")):
    ax.axhline(kB*T*np.log(2),color=c,ls="--",lw=1.2,label=f"Landauer $k_BT\\ln2$, {nm}")
carnot=(300-0.015)/0.015; ax.loglog(dt,carnot*hPl/(4*dt),color=C[5],lw=2,label=r"ML bound $\times$ Carnot factor (15 mK$\to$300 K)")
ax.loglog(dt,100*carnot*hPl/(4*dt),color=C[5],lw=1.2,ls=":",label=r"same, 1% of Carnot efficiency")
ax.plot([1e-6],[hPl/4e-6],"ko",ms=6); ax.annotate(r"$1.7\times10^{-28}$ J at $1\,\mu$s",(1e-6,hPl/4e-6),(2e-9,1e-29),fontsize=7,arrowprops=dict(arrowstyle="->"))
ax.set_xlabel(r"operation time $\Delta t$ (s)"); ax.set_ylabel("energy per operation (J)"); ax.set_title(r"Energy bounds, Eqs. (ml), (carnot)"); ax.legend(loc="upper right",fontsize=6)
print("ML 1us: %.2e  Landauer 15mK %.2e  Carnot factor %.0f"%(hPl/4e-6,kB*0.015*np.log(2),carnot))
label(ax,"(f)")
save(fig,"fig13"); print("fig13 ok")
