import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from sampler import *
import pandas as pd, math, time

def eps_for_delta(p, delta0, lo=0.0, hi=20.0):
    for _ in range(60):
        mid = 0.5*(lo+hi)
        if hockey_stick(p, mid) <= delta0: hi = mid
        else: lo = mid
    return hi

def analyse(k, degs, epss, df=1.0):
    a = a_grid(k); rows=[]
    for eps in epss:
        b = df/eps
        zc = zmag_control(a, k, b); pc, Zc = exact_pmf(zc, k)
        for d in degs + ['exact_ln']:
            z = zc if d == 'exact_ln' else zmag_from_a(a, k, d, b)
            p, Z = exact_pmf(z, k)
            Zm = max(Z, int(10*b*math.log(2)*k)+5)
            pad = Zm - Z
            pp = np.concatenate([np.zeros(pad), p, np.zeros(pad)])
            pi = ideal_pmf(b, Zm)
            tv = 0.5*np.abs(pp - pi).sum() + 0.5*(1 - pi.sum())      # ideal mass beyond window counted
            ks = np.abs(np.cumsum(pp) - np.cumsum(pi)).max()
            win = pi >= 1e-4                                          # bulk window: ideal bucket mass >= 1e-4
            kappa_bulk = np.abs(np.log(pp[win]/pi[win])).max()
            rows.append(dict(k=k, eps=eps, degree=d, delta_at_eps=hockey_stick(pp, eps),
                             eps_at_delta1e6=eps_for_delta(pp, 1e-6), eps_at_delta1e9=eps_for_delta(pp, 1e-9),
                             TV=tv, KS=ks, kappa_bulk=kappa_bulk, Zmax=Z, mass=pp.sum()))
            print(k, eps, d, f"delta={rows[-1]['delta_at_eps']:.3e} eps@1e-6={rows[-1]['eps_at_delta1e6']:.6f} TV={tv:.2e} KS={ks:.2e} kappa_bulk={kappa_bulk:.2e}", flush=True)
    return pd.DataFrame(rows)

if __name__ == "__main__":
    t=time.time()
    import os; HERE=os.path.dirname(os.path.abspath(__file__)); R=HERE+'/results/'
    df = analyse(24, [3,4,5,6,7,8], [0.1,0.5,1.0,2.0])
    df.to_csv(R+'sampler_certification_k24.csv', index=False)
    df = analyse(25, [6,7,8], [0.1,1.0])
    df.to_csv(R+'sampler_certification_k25.csv', index=False)
    print("elapsed", time.time()-t)
