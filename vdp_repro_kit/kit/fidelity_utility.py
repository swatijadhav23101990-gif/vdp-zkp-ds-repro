import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from sampler import *
import numpy as np, pandas as pd, math, json
from scipy import stats
import os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=HERE+'/results/'
rng = np.random.default_rng(20261208)
k=24; d=7

def draw(n, eps, df=1.0, deg=d, kk=k):
    b = df/eps
    u = rng.integers(0, 2**kk, size=n, dtype=np.int64)
    s = 2*u + 1 - 2**kk
    a = 2**kk - np.abs(s)
    zm = zmag_from_a(a, kk, deg, b)
    return np.where(s > 0, zm, -zm), b

# ---------- sampling-based fidelity (10^7 draws) ----------
rows=[]
for eps in [0.5, 1.0]:
    z, b = draw(10_000_000, eps)
    Z = int(10*b*math.log(2)*k)+5
    pi = ideal_pmf(b, Z); idx = np.arange(-Z, Z+1)
    obs = np.bincount(z + Z, minlength=2*Z+1).astype(float)
    exp = pi * len(z)
    # pool bins with expected < 5 into tails
    keep = exp >= 5
    o = np.concatenate([[obs[~keep & (idx<0)].sum()], obs[keep], [obs[~keep & (idx>0)].sum()]])
    e = np.concatenate([[exp[~keep & (idx<0)].sum()], exp[keep], [exp[~keep & (idx>0)].sum()]])
    m = e > 0
    chi2 = ((o[m]-e[m])**2/e[m]).sum(); dof = m.sum()-1
    p = 1 - stats.chi2.cdf(chi2, dof)
    # tail comparison: empirical vs ideal tail probability at selected quantiles
    tails = {}
    for q in [1e-3, 1e-4, 1e-5, 1e-6]:
        t = int(np.ceil(-b*math.log(2*q)))                     # P(Z>=t) ~ q
        tails[q] = (float((z >= t).mean()), float(pi[idx >= t].sum()))
    rows.append(dict(eps=eps, n=len(z), chi2=chi2, dof=int(dof), p_value=p, tails=json.dumps(tails)))
    print(eps, f"chi2={chi2:.1f} dof={dof} p={p:.3f}", tails)
pd.DataFrame(rows).to_csv(OUT+'fidelity_sampling.csv', index=False)

# ---------- black-box DP audit (threshold test, Clopper-Pearson) ----------
def cp(k_, n, alpha, side):
    if side == 'lo': return 0.0 if k_ == 0 else stats.beta.ppf(alpha, k_, n-k_+1)
    return 1.0 if k_ == n else stats.beta.ppf(1-alpha, k_+1, n-k_)
aud=[]
for eps in [0.5, 1.0]:
    n = 10_000_000
    z0, b = draw(n, eps); z1, _ = draw(n, eps)                 # D: f=0 ; D': f=1 (neighbouring counts)
    best = 0.0
    for t in range(0, int(8*b)+2):
        c0 = int((z0 >= t).sum()); c1 = int((z1+1 >= t).sum())  # D' output = z+1
        # eps lower bound for event {Y>=t}: P(D')/P(D) >= e^eps
        p1_lo = cp(c1, n, 0.025, 'lo'); p0_hi = cp(c0, n, 0.025, 'hi')
        if p1_lo > 0 and p0_hi > 0: best = max(best, math.log(p1_lo/p0_hi))
    aud.append(dict(eps=eps, n_per_world=n, eps_lower_bound_95=best))
    print("audit", eps, best)
pd.DataFrame(aud).to_csv(OUT+'dp_audit.csv', index=False)

# ---------- utility on synthetic clinical-style table ----------
N = 100_000
age = np.clip(rng.normal(62, 16, N), 0, 100).round().astype(np.int64)
flag = (rng.random(N) < 0.31).astype(np.int64)
true_count = int(flag.sum()); true_sum = int(age.sum())
res=[]
R = 1_000_000
for qname, tv, df in [('count', true_count, 1.0), ('sum(age)', true_sum, 100.0)]:
    for eps in [0.1, 0.5, 1.0, 2.0]:
        zv, b = draw(R, eps, df=df)
        nat = rng.laplace(0, b, size=R)
        natr = np.round(nat)
        for name, err in [('verifiable (emulated circuit, d=7)', zv.astype(float)), ('native continuous Laplace', nat), ('native rounded Laplace', natr)]:
            res.append(dict(query=qname, eps=eps, mechanism=name, true=tv, theory_MAE=b,
                            MAE=float(np.abs(err).mean()), RMSE=float(np.sqrt((err**2).mean())),
                            rel_MAE=float(np.abs(err).mean()/tv)))
r = pd.DataFrame(res); r.to_csv(OUT+'utility.csv', index=False)
print(r[r.mechanism.str.startswith('verifiable')][['query','eps','theory_MAE','MAE','RMSE','rel_MAE']])
json.dump(dict(N=N, true_count=true_count, true_sum=true_sum), open(OUT+'utility_dataset_meta.json','w'))
