"""Constraint counts (Sect. 3.3, Tables 9 and 10).  Prints the reconstruction's numbers next to the values reported in the paper."""
import os, sys, random, csv, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vdp_circuit as V
from vdp_circuit import *

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = {"pedersen_opening": 1290, "poseidon_commitment": 241, "poseidon_seed": 262, "poseidon_grid_hash": 214,
         "hash_decomposition": 254, "sampler_grid_sign": 1, "sampler_range_reduction": 71, "sampler_poly": 447,
         "sampler_clamp_scale": 236, "output_equation": 0}
PAPER_TOTAL = 3016
def instance(k=24, d=7, seed=5):
    rnd = random.Random(seed)
    priv = dict(y=12345, R=rnd.getrandbits(250), s_p=rnd.getrandbits(250), rho=rnd.getrandbits(250), beta=rnd.getrandbits(64), qid=1, eps=1.0, df=1)
    pub, _ = derive_public(priv, k, d); return build_query_circuit(priv, pub, k, d)

def per_record(builder, ns=(4, 8, 16), seed=3):
    rnd = random.Random(seed); tot = {}
    for n in ns:
        xs = [rnd.randrange(0, 101) for _ in range(n)]
        cs = builder(xs) if builder is not ingestion_batch else builder(xs, [rnd.getrandbits(250) for _ in xs])
        assert not cs.check(); tot[n] = cs.nonlinear()
    d1 = (tot[8] - tot[4]) / 4; d2 = (tot[16] - tot[8]) / 8
    return d1, d2

if __name__ == "__main__":
    out = {}
    cs = instance(); assert not cs.check()
    print("Table 9 - non-linear constraints by component (k = 24, degree 7)\n%-28s %9s %9s" % ("component", "rebuilt", "paper"))
    for tag, paper in PAPER.items():
        print("%-28s %9d %9d%s" % (tag, cs.counts[tag][0], paper, "" if cs.counts[tag][0] == paper else "   <-- differs"))
    tot = cs.nonlinear(); print("%-28s %9d %9d" % ("TOTAL non-linear", tot, PAPER_TOTAL)); print("linear constraints:", cs.linear(), "(paper: 33)")
    print("public inputs:", cs.n_pub)
    out["total_nonlinear"] = tot; out["by_component"] = {k: v[0] for k, v in cs.counts.items()}
    print("\nscaling with the polynomial degree (paper: 2888, 2952, 3016, 3080)")
    deg = {d: instance(24, d).nonlinear() for d in (5, 6, 7, 8)}; print(deg); print("increments:", [deg[d + 1] - deg[d] for d in (5, 6, 7)])
    print("scaling with the grid size (paper: 2992 / 3016 / 3034 for k = 16 / 24 / 30)")
    kk = {k: instance(k, 7).nonlinear() for k in (16, 24, 30)}; print(kk, "differences vs k=24:", {k: kk[k] - kk[24] for k in kk})
    out["degree"] = deg; out["grid"] = kk
    print("\nper-record cost of the alternatives (N = 4, 8, 16); paper: 255 / 469 / 1135")
    rec = {}
    for name, b in [("hash-chain aggregation", baseline_hash_chain), ("Merkle recomputation", baseline_merkle), ("ingestion proof (this work)", ingestion_batch)]:
        d1, d2 = per_record(b); rec[name] = d1; print("%-30s N=4->8: %.1f   N=8->16: %.1f" % (name, d1, d2))
    out["per_record"] = rec
    print("\nTable 10 - per-query constraints and break-even Q* (v' = (this work - Pedersen opening) + per-record * N)")
    rows = []
    for label, v in (("rebuilt", tot), ("paper-reported", PAPER_TOTAL)):
        base = v - cs.counts["pedersen_opening"][0]
        print(f"[{label}: v = {v}]\n{'N':>8} {'hash chain/q':>14} {'Merkle/q':>14} {'ingestion':>12} {'Q* hash':>8} {'Q* Merkle':>10}")
        for N in (10**3, 10**4, 10**5, 10**6):
            hc = base + rec["hash-chain aggregation"] * N; mk = base + rec["Merkle recomputation"] * N; I = rec["ingestion proof (this work)"] * N
            print(f"{N:>8} {hc:>14,.0f} {mk:>14,.0f} {I:>12,.3g} {I/(hc-v):>8.2f} {I/(mk-v):>10.2f}")
            rows.append(dict(version=label, N=N, v=v, hash_chain=hc, merkle=mk, ingestion=I, Q_hash=I/(hc-v), Q_merkle=I/(mk-v)))
        print("  smallest N with hash-chain costlier than this work:", next(n for n in range(1, 100) if base + rec["hash-chain aggregation"] * n > v),
              "; Merkle:", next(n for n in range(1, 100) if base + rec["Merkle recomputation"] * n > v))
    with open(HERE + "/results/table10_breakeven.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
    json.dump(out, open(HERE + "/results/constraint_counts.json", "w"), indent=1)
