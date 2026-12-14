"""Gadget-vs-emulation consistency (Sect. 3.1): the R1CS sampler gadget must reproduce sampler.py bit for bit."""
import os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from r1cs import R1CS
from vdp_circuit import sampler_gadget, to_signed, ONE
import sampler as S

def run(k=24, d=7, n_random=378, seed=11):
    rnd = random.Random(seed)
    extremes = [0, 1, 2**(k-2), 2**(k-1) - 1, 2**(k-1), 3 * 2**(k-2), 2**k - 2, 2**k - 1]
    us = extremes + [rnd.randrange(2**k) for _ in range(n_random)]
    params = [(0.1, 1), (0.5, 1), (1.0, 1), (2.0, 1), (1.0, 100), (0.1, 100)]
    ok = bad_sat = 0; mism = []
    for i, u in enumerate(us):
        eps, df = params[i % len(params)]
        cs = R1CS(); eq = cs.public(int(round(eps * ONE))); dfw = cs.public(df)
        ub = []
        for j in range(k):
            b = cs.wire((u >> j) & 1); cs.enforce(b, b - 1, 0); ub.append(b)
        eta, bq = sampler_gadget(cs, ub, k, d, eps_q=eq, df=dfw)
        got = to_signed(cs.value(eta))
        s = 2 * u + 1 - 2**k; a = np.array([2**k - abs(s)], dtype=np.int64)
        zm = int(S.zmag_from_a(a, k, d, bq / ONE)[0]); want = zm if s > 0 else -zm
        sat = not cs.check()
        ok += (got == want); bad_sat += (not sat)
        if got != want: mism.append((u, eps, df, got, want))
    return len(us), ok, bad_sat, mism

if __name__ == "__main__":
    n, ok, bad, mism = run()
    print(f"sampler gadget vs bit-exact emulation: {ok}/{n} identical outputs, {bad} unsatisfied systems; extremes included")
    assert ok == n and bad == 0, mism[:3]
