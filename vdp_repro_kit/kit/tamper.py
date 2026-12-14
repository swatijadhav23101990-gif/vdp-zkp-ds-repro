"""Tamper tests on the explicit constraint system (Sect. 3.1). A dishonest witness is offered against the HONEST public inputs;
an instance is *effective* if the attack changes the output; every effective instance must leave >= 1 constraint unsatisfied."""
import os, sys, random, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vdp_circuit import *

HERE = os.path.dirname(os.path.abspath(__file__))
def run(start=0, stop=100, seed=20261209, eps=1.0, df=1):
    rows = {k: [0, 0] for k in ["honest", "omit noise", "tampered noise value", "wrong aggregate",
                                                      "smaller scale (b/10)", "different dataset", "seed substitution"]}
    for t in range(start, stop):
        rnd = random.Random(seed + t)      # per-instance seed so the run can be split into chunks
        priv = dict(y=rnd.randrange(1, 20001), R=rnd.getrandbits(250), s_p=rnd.getrandbits(250), rho=rnd.getrandbits(250),
                    beta=rnd.getrandbits(64), qid=t + 1, eps=eps, df=df)
        pub, eta = derive_public(priv)
        h = build_query_circuit(priv, pub); rows["honest"][0] += 1; rows["honest"][1] += (not h.check())
        # omit noise
        if eta != 0:
            c = build_query_circuit(priv, pub, tamper={"eta": 0}); rows["omit noise"][0] += 1; rows["omit noise"][1] += bool(c.check())
        # tampered noise value
        c = build_query_circuit(priv, pub, tamper={"eta": eta + rnd.choice([-3, -2, -1, 1, 2, 3])})
        rows["tampered noise value"][0] += 1; rows["tampered noise value"][1] += bool(c.check())
        # wrong aggregate
        p2 = dict(priv, y=priv["y"] + rnd.randrange(1, 50)); c = build_query_circuit(p2, pub)
        rows["wrong aggregate"][0] += 1; rows["wrong aggregate"][1] += bool(c.check())
        # ten-times smaller scale: effective only if it changes the output
        bq = (df << (2 * F)) // int(round(eps * ONE)); c = build_query_circuit(priv, pub, tamper={"bq": bq // 10})
        if c.eta_value != eta: rows["smaller scale (b/10)"][0] += 1; rows["smaller scale (b/10)"][1] += bool(c.check())
        # different dataset
        p3 = dict(priv, y=rnd.randrange(1, 20001), R=rnd.getrandbits(250)); c = build_query_circuit(p3, pub)
        rows["different dataset"][0] += 1; rows["different dataset"][1] += bool(c.check())
        # seed substitution
        p4 = dict(priv, s_p=rnd.getrandbits(250)); c = build_query_circuit(p4, pub)
        rows["seed substitution"][0] += 1; rows["seed substitution"][1] += bool(c.check())
    return rows

if __name__ == "__main__":
    import json
    start, stop = (int(a) for a in sys.argv[1:3]) if len(sys.argv) > 2 else (0, 100)
    part = HERE + "/results/_tamper_partial.json"
    acc = json.load(open(part)) if os.path.exists(part) and start > 0 else {}
    rows = run(start, stop)
    for k, (e, r) in rows.items():
        a = acc.get(k, [0, 0]); acc[k] = [a[0] + e, a[1] + r]
    json.dump(acc, open(part, "w"))
    print("instances", start, "to", stop - 1, "done")
    if stop >= 100:
        with open(HERE + "/results/tamper.csv", "w", newline="") as f:
            w = csv.writer(f); w.writerow(["attack", "effective_instances", "instances_rejected_or_satisfied(honest)"])
            for k, (e, r) in acc.items(): w.writerow([k, e, r]); print(f"{k:28s} {r:4d} / {e:4d}")
        os.remove(part)
