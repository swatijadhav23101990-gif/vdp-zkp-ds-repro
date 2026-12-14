"""Figures 5, 8, 9, 10 from the CSVs written by analysis.py (Figs 4, 6, 7 are produced by make_result_figs.py)."""
import os, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); R = HERE + "/results/"; O = HERE + "/figures/"
plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": .3, "figure.dpi": 160, "savefig.bbox": "tight"})
e = pd.read_csv(R + "remez_error.csv")
fig, ax = plt.subplots(figsize=(5.8, 3.7)); ax.semilogy(e.degree, e.max_error, "o-", label="Minimax error (Remez)")
ax.set_xlabel("Polynomial degree d"); ax.set_ylabel(r"$\max_{m\in[1/2,1]}|\ln m-P_d(m)|$"); ax.legend(); fig.savefig(O + "fig5_remez_error.png"); plt.close()
g = pd.read_csv(R + "gas_model.csv")
fig, ax = plt.subplots(figsize=(5.8, 3.7)); ax.fill_between(g.public_inputs, g.low / 1e3, g.high / 1e3, alpha=.3, label="15-60 k contract overhead")
ax.plot(g.public_inputs, g.low / 1e3, "-"); ax.axvline(8, ls=":", c="k"); ax.set_xlabel("Number of public inputs"); ax.set_ylabel("Verification gas (thousands)"); ax.legend(); fig.savefig(O + "fig8_gas_model.png"); plt.close()
t = pd.read_csv(R + "trust_trajectories.csv")
fig, ax = plt.subplots(figsize=(5.8, 3.7))
for n, s in t.groupby("scenario"): ax.plot(s["round"], s["T"], "o-", ms=3, label=n)
ax.axhline(0.65, c="k", ls="--", lw=1, label=r"$\tau$ = 0.65"); ax.set_xlabel("Round"); ax.set_ylabel("Trust T"); ax.legend(fontsize=8); fig.savefig(O + "fig9_trust_dynamics.png"); plt.close()
f = pd.read_csv(R + "fraud_rate_vs_cslash.csv")
fig, ax = plt.subplots(figsize=(5.8, 3.7)); ax.step(f.C_slash, f.rate, where="post"); ax.set_xlabel(r"Slashing weight $C_{slash}$"); ax.set_ylabel("Maximum sustainable fraud rate (per round)"); fig.savefig(O + "fig10_fraud_rate.png"); plt.close()
print("ok")
