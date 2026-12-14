"""Analytical results: Table 6 (Remez error), Table 12 (trust recurrence), gas model (Sect. 3.3).  Writes CSVs to results/."""
import os, sys, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import sampler as S
HERE = os.path.dirname(os.path.abspath(__file__)); R = HERE + "/results/"

# ---- Table 6: minimax error of ln on [1/2, 1] (centred variable w = m - 3/4), degrees 1..9 (Fig. 5 shows 1..9)
rows = [dict(degree=d, max_error=S.remez_centered(d)[1]) for d in range(1, 10)]
pd.DataFrame(rows).to_csv(R + "remez_error.csv", index=False)
print("Table 6: " + "  ".join(f"d={r['degree']}: {r['max_error']:.2e}" for r in rows))

# ---- trust recurrence T(t+1) = clip(alpha T + (1-alpha) S, 0, 1);  S = 1 honest, 0 inactive, -C_slash fraud
ALPHA, TAU = 0.92, 0.65
step = lambda T, s: min(1.0, max(0.0, ALPHA * T + (1 - ALPHA) * s))
def rounds_below(s, T=1.0):
    n = 0
    while T >= TAU: T = step(T, s); n += 1
    return n                                           # number of rounds after which T < tau
def periodic_orbit(C, k, iters=5000):
    T = 1.0
    for _ in range(iters):
        for _ in range(k): T = step(T, 1.0)
        T = step(T, -C)
    return T                                           # trust right after the fraudulent round (the minimum of the cycle)
print("inactivity: T < tau after", rounds_below(0.0), "rounds; ln(.65)/ln(.92) =", round(math.log(TAU) / math.log(ALPHA), 2))
print("continuous fraud, C_slash = 0.15: T < tau after", rounds_below(-0.15), "rounds")
t12 = []
for C in (0.15, 0.30, 0.50, 1.00):
    k = next(k for k in range(0, 100) if periodic_orbit(C, k) >= TAU)
    t12.append(dict(C_slash=C, min_honest_rounds=k, max_fraud_rate=f"1 per {k + 1} rounds", trust_after_fraud=round(periodic_orbit(C, k), 3)))
pd.DataFrame(t12).to_csv(R + "table12_trust.csv", index=False); print(pd.DataFrame(t12).to_string(index=False))
# trajectories for Fig. 9
traj = []
for name, s in (("inactivity (S=0)", 0.0), ("continuous fraud C=0.15", -0.15), ("continuous fraud C=1.0", -1.0)):
    T = 1.0
    for n in range(0, 16): traj.append(dict(scenario=name, round=n, T=T)); T = step(T, s)
pd.DataFrame(traj).to_csv(R + "trust_trajectories.csv", index=False)
# fraud rate against slashing weight for Fig. 10
fr = []
for C in np.round(np.arange(0.05, 1.0001, 0.05), 2):
    k = next(k for k in range(0, 200) if periodic_orbit(C, k, 800) >= TAU); fr.append(dict(C_slash=C, rate=1 / (k + 1), k=k))
pd.DataFrame(fr).to_csv(R + "fraud_rate_vs_cslash.csv", index=False)

# ---- gas model: 45,000 + 4 x 34,000 pairing check, ~6,150 per public input (EC mul + add), 15-60 k contract overhead
gas = [dict(public_inputs=n, base=45000 + 4 * 34000, per_input=6150, low=181000 + 6150 * n + 15000, high=181000 + 6150 * n + 60000,
            marginal_with_calldata=6150 + 32 * 16) for n in range(1, 13)]
pd.DataFrame(gas).to_csv(R + "gas_model.csv", index=False)
g8 = gas[7]; print(f"gas, 8 public inputs: {g8['low']:,} to {g8['high']:,}; marginal per input incl. 32-byte calldata word: {g8['marginal_with_calldata']:,}")
