import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from sampler import *
import numpy as np, pandas as pd, matplotlib, math
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":10,"axes.grid":True,"grid.alpha":.3,"figure.dpi":160,"savefig.bbox":"tight"})
import os
HERE=os.path.dirname(os.path.abspath(__file__)); R=HERE+'/results/'; O=HERE+'/figures/'
c=pd.read_csv(R+'sampler_certification_k24.csv')
# Fig 6a: exact delta at nominal eps vs degree, with exact-ln control floor
fig,ax=plt.subplots(figsize=(5.8,3.7))
for eps in [0.1,0.5,1.0,2.0]:
    s=c[(c.eps==eps)&(c.degree!='exact_ln')].copy(); s['degree']=s.degree.astype(int)
    l,=ax.semilogy(s.degree,s.delta_at_eps,'o-',label=f"eps={eps}")
    fl=c[(c.eps==eps)&(c.degree=='exact_ln')].delta_at_eps.values[0]
    ax.axhline(fl,color=l.get_color(),ls=':',lw=1)
ax.set_xlabel("Polynomial degree d"); ax.set_ylabel(r"Exact $\delta$ of the implemented mechanism at nominal $\varepsilon$")
ax.legend(fontsize=8,ncol=2); ax.text(3.05,3e-7,"dotted: floor with exact ln (grid k=24)",fontsize=7.5)
fig.savefig(O+"figF_delta_exact_vs_degree.png"); plt.close()
# Fig 6b: log-ratio of implemented pmf to ideal rounded Laplace, eps=1
k=24; a=a_grid(k); b=1.0
fig,ax=plt.subplots(figsize=(5.8,3.7))
for d in [4,5,7]:
    p,Z=exact_pmf(zmag_from_a(a,k,d,b),k); pi=ideal_pmf(b,Z); idx=np.arange(-Z,Z+1)
    m=(idx>=0)&(pi>1e-9)
    ax.plot(idx[m],np.log(p[m]/pi[m]),label=f"d={d}",lw=1.2)
ax.set_xlabel("Noise value z (grid units)"); ax.set_ylabel(r"$\ln(\tilde P(z)/P_{ideal}(z))$"); ax.set_ylim(-1.0,1.0); ax.legend(fontsize=8)
ax.set_title(r"$\varepsilon=1$, $k=24$: tail buckets with few grid cells deviate most",fontsize=9)
fig.savefig(O+"figG_pmf_logratio_eps1.png"); plt.close()
# Fig 7: utility
u=pd.read_csv(R+'utility.csv')
fig,ax=plt.subplots(1,2,figsize=(9,3.5))
for a_,q in zip(ax,['count','sum(age)']):
    for m,mk in [('verifiable (emulated circuit, d=7)','o-'),('native continuous Laplace','x--'),('native rounded Laplace','s:')]:
        s=u[(u['query']==q)&(u.mechanism==m)]; a_.loglog(s.eps,s.MAE,mk,label=m)
    s=u[(u['query']==q)&(u.mechanism=='native continuous Laplace')]; a_.loglog(s.eps,s.theory_MAE,'k-',lw=.8,label='theory b = Δf/ε')
    a_.set_title(q); a_.set_xlabel(r"$\varepsilon$"); a_.set_ylabel("Mean absolute error (grid units)")
ax[0].legend(fontsize=7); fig.savefig(O+"figH_utility_mae.png"); plt.close()
# Fig 4: attacks
t=pd.read_csv(R+'attacks.csv'); t=t.iloc[1:10]
fig,ax=plt.subplots(figsize=(6.4,3.6)); ax.barh(t.attack,100*t.rejected/t.effective,color='tab:green'); ax.invert_yaxis()
ax.set_xlim(0,105); ax.set_xlabel("Rejected or slashed (%) of effective attempts"); fig.savefig(O+"figI_attack_rejection.png"); plt.close()
print("ok")
