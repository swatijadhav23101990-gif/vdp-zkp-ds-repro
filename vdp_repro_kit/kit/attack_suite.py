"""Constraint-level emulation of the protocol (NOT a Groth16 implementation).
Group: secp256k1 (stand-in for BabyJubJub), hash: SHA-256 (stand-in for Poseidon). The verifier recomputes the five
relation constraints from contract-supplied public inputs; Groth16 knowledge-soundness is assumed, not tested."""
import os, sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import hashlib, json, math, random
RNG = random.Random(20261208)      # fixed seed: the original draft used unseeded `secrets`, so its output varied between runs
class secrets:                      # drop-in replacement for the two functions used below
    randbelow = staticmethod(lambda n: RNG.randrange(n))
    randbits = staticmethod(lambda k: RNG.getrandbits(k))
import numpy as np, pandas as pd
from sampler import zmag_from_a
import os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=HERE+'/results/'

P  = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
N_ = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
G  = (0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
      0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8)

# ---------------- elliptic-curve group ----------------
def inv(x): return pow(x, -1, P)
def add(A, B):
    if A is None: return B
    if B is None: return A
    if A[0] == B[0] and (A[1] + B[1]) % P == 0: return None
    lam = (3*A[0]*A[0]*inv(2*A[1]) if A == B else (B[1]-A[1])*inv(B[0]-A[0])) % P
    x = (lam*lam - A[0] - B[0]) % P
    return (x, (lam*(A[0]-x) - A[1]) % P)
def mul(k, A):
    k %= N_; R = None
    while k:
        if k & 1: R = add(R, A)
        A = add(A, A); k >>= 1
    return R
assert mul(N_, G) is None
def hash_to_curve(tag):
    i = 0
    while True:
        x = int.from_bytes(hashlib.sha256(tag + i.to_bytes(4,'big')).digest(), 'big') % P
        y2 = (x**3 + 7) % P; y = pow(y2, (P+1)//4, P)
        if y*y % P == y2: return (x, y)
        i += 1
H_PT = hash_to_curve(b"VDP-ZKP-DS/H")          # log_G(H) unknown by construction
def ped(x, r): return add(mul(x, G), mul(r, H_PT))
def Hh(*parts):
    h = hashlib.sha256()
    for p_ in parts: h.update(str(p_).encode() + b'|')
    return int.from_bytes(h.digest(), 'big')

K = 24; DEG = 7
def sampler(u, b):
    s = 2*u + 1 - 2**K; a = np.array([2**K - abs(s)], dtype=np.int64)
    zm = int(zmag_from_a(a, K, DEG, b)[0]); return zm if s > 0 else -zm
def derive_noise(s_p, beta, qid, b):
    seed = Hh(s_p, beta, qid); u = Hh(seed) % (2**K); return sampler(u, b)

# ---------------- contract (public verifier) ----------------
class Contract:
    def __init__(self, xs, xmax, eps_total, permitted):
        self.xmax, self.eps_total, self.permitted, self.spent = xmax, eps_total, set(permitted), 0.0
        self.rs = [secrets.randbelow(N_) for _ in xs]
        self.Cagg = None
        for x, r in zip(xs, self.rs): self.Cagg = add(self.Cagg, ped(x, r))      # ingestion accumulator
        self.R = sum(self.rs) % N_
        self.y_sum = sum(xs)
        self.queries = {}; self.released = set(); self.bond = {}
        self.qcount = 0
    def reset(self, eps_total=None):
        self.spent = 0.0; self.queries = {}; self.released = set(); self.bond = {}; self.qcount = 0
        if eps_total is not None: self.eps_total = eps_total
        return self
    def register(self, eps, c_p):
        if eps not in self.permitted: return None, 'eps_not_permitted'
        if self.spent + eps > self.eps_total + 1e-12: return None, 'budget_exceeded'
        self.spent += eps                                         # charged at registration
        self.qcount += 1; qid = self.qcount
        self.queries[qid] = dict(eps=eps, c_p=c_p, beta=secrets.randbits(64), deadline_passed=False)
        self.bond[qid] = 1.0
        return qid, 'ok'
    def verify(self, qid, y_pub, w):
        """w = (y, R, s_p, rho): stands for the Groth16 witness. Public inputs come from contract storage."""
        if qid in self.released: return False, 'duplicate_qid'
        q = self.queries.get(qid)
        if q is None: return False, 'unknown_qid'
        y, R, s_p, rho = w
        if ped(y, R) != self.Cagg: return False, 'C_agg_mismatch'                # constraint 1
        if Hh(s_p, rho) != q['c_p']: return False, 'seed_commitment_mismatch'      # constraint 2
        b = self.xmax / q['eps']                                                   # contract-supplied delta_f, eps
        eta = derive_noise(s_p, q['beta'], qid, b)                                 # constraints 3-4
        if y_pub != y + eta: return False, 'noise_equation'                        # constraint 5
        self.released.add(qid); return True, 'accepted'
    def deadline(self, qid):
        if qid in self.released: return 'released'
        self.bond[qid] = 0.0; return 'slashed'

def honest(c, xs, eps):
    s_p, rho = secrets.randbelow(N_), secrets.randbelow(N_)
    qid, st = c.register(eps, Hh(s_p, rho)); assert st == 'ok'
    y = sum(xs); R = c.R; q = c.queries[qid]
    b = c.xmax / eps; eta = derive_noise(s_p, q['beta'], qid, b)
    return qid, (y, R, s_p, rho), y + eta, eta, b

if __name__ == "__main__":
    rng = np.random.default_rng(7); T = 120   # trials per attack (EC arithmetic in pure Python)
    xs = [int(v) for v in rng.integers(0, 101, size=200)]
    res = []
    BASE = Contract(xs, 100, 1e9, [0.5, 1.0, 2.0])
    OTHERS = [Contract([int(v) for v in rng.integers(0, 101, size=200)], 100, 1e9, [0.5,1.0,2.0]) for _ in range(4)]
    OTHER_XS = None
    def mk(): return BASE.reset(1e9)
    # honest
    acc = 0
    for t in range(T):
        c = mk(); eps = [0.5,1.0,2.0][t % 3]
        qid, w, yp, eta, b = honest(c, xs, eps); acc += c.verify(qid, yp, w)[0]
    res.append(dict(attack='honest release', trials=T, effective=T, rejected=T-acc, note='accepted = %d' % acc))
    def run(name, fn):
        eff = rej = 0; reasons = {}
        for t in range(T):
            c = mk(); eps = [0.5,1.0,2.0][t % 3]
            qid, w, yp, eta, b = honest(c, xs, eps)
            out = fn(c, qid, w, yp, eta, b, eps)
            if out is None: continue
            (yp2, w2) = out
            changed = (yp2 != yp) or (w2 != w)
            ok, why = c.verify(qid, yp2, w2)
            if changed:
                eff += 1; rej += (not ok); reasons[why] = reasons.get(why, 0) + 1
        res.append(dict(attack=name, trials=T, effective=eff, rejected=rej, note=json.dumps(reasons)))
    def a_omit(c, qid, w, yp, eta, b, eps): return (w[0], w)
    def a_tamper(c, qid, w, yp, eta, b, eps): return (yp + int(rng.choice([-3,-2,-1,1,2,3])) , w)
    def a_wrongagg(c, qid, w, yp, eta, b, eps):
        y2 = w[0] + int(rng.integers(1, 50)); return (y2 + eta, (y2, secrets.randbelow(N_), w[2], w[3]))
    def a_smallsens(c, qid, w, yp, eta, b, eps):
        eta2 = derive_noise(w[2], c.queries[qid]['beta'], qid, b/10); return (w[0] + eta2, w)
    def a_otherds(c, qid, w, yp, eta, b, eps):
        c2 = OTHERS[int(rng.integers(0, 4))]; y2 = c2.y_sum
        return (y2 + eta, (y2, c2.R, w[2], w[3]))
    def a_seed(c, qid, w, yp, eta, b, eps):
        s2 = secrets.randbelow(N_); eta2 = derive_noise(s2, c.queries[qid]['beta'], qid, b)
        return (w[0] + eta2, (w[0], w[1], s2, w[3]))
    for name, fn in [('omit noise (eta = 0)', a_omit), ('tampered noise value', a_tamper), ('wrong aggregate', a_wrongagg),
                     ('smaller sensitivity (delta_f / 10)', a_smallsens), ('different dataset', a_otherds), ('seed substitution', a_seed)]:
        run(name, fn)
    # omit noise needs the claimed output = y (no noise)
    res[[r['attack'] for r in res].index('omit noise (eta = 0)')] = None
    eff = rej = 0
    for t in range(T):
        c = mk(); eps = [0.5,1.0,2.0][t % 3]; qid, w, yp, eta, b = honest(c, xs, eps)
        yp2 = w[0]
        if yp2 != yp: eff += 1; rej += (not c.verify(qid, yp2, w)[0])
    res[[i for i, r in enumerate(res) if r is None][0]] = dict(attack='omit noise (eta = 0)', trials=T, effective=eff, rejected=rej, note='effective = output differs from honest output')
    # replay / duplicate qid
    rej = 0
    for t in range(T):
        c = mk(); qid, w, yp, eta, b = honest(c, xs, 1.0); assert c.verify(qid, yp, w)[0]; rej += (not c.verify(qid, yp, w)[0])
    res.append(dict(attack='replay of an accepted release (duplicate qid)', trials=T, effective=T, rejected=rej, note='re-randomised Groth16 proofs are not emulated; the duplicate-qid rule is what blocks them'))
    # budget overrun
    rej = 0
    for t in range(T):
        c = BASE.reset(3.0); c.register(2.0, 1); c.register(1.0, 1); _, st = c.register(0.5, 1); rej += (st == 'budget_exceeded')
    res.append(dict(attack='budget overrun (request beyond cap)', trials=T, effective=T, rejected=rej, note='charged at registration'))
    # abort after beacon
    sl = 0
    for t in range(T):
        c = mk(); eps = 1.0; qid, w, yp, eta, b = honest(c, xs, eps); sl += (c.deadline(qid) == 'slashed' and c.spent == eps)
    res.append(dict(attack='abort after beacon (no release by deadline)', trials=T, effective=T, rejected=sl, note='counted as slashed; budget stays spent'))
    # original-draft design: public seed
    rec = 0; errs_new = []; errs_old = []
    for t in range(T):
        c = mk(); eps = 1.0; qid, w, yp, eta, b = honest(c, xs, eps); q = c.queries[qid]
        # observer using only public data: guess noise by the ORIGINAL derivation seed = H(beta||qid)
        guess = sampler(Hh(Hh(q['beta'], qid)) % 2**K, b)
        errs_new.append(abs((yp - guess) - w[0]))
        # original design: noise really is derived from public data
        eta_old = guess; yp_old = w[0] + eta_old; errs_old.append(abs((yp_old - guess) - w[0]))
    res.append(dict(attack='observer recovery, ORIGINAL draft design (public seed)', trials=T, effective=T, rejected=int(sum(e == 0 for e in errs_old)), note='exact recovery of y_true in %d of %d trials' % (sum(e == 0 for e in errs_old), T)))
    res.append(dict(attack='observer recovery, PROPOSED design (secret s_p)', trials=T, effective=T, rejected=int(sum(e != 0 for e in errs_new)), note='mean abs error of best public guess = %.1f (Laplace scale b = 100)' % np.mean(errs_new)))
    df = pd.DataFrame(res); df.to_csv(OUT+'attacks.csv', index=False); print(df.to_string())
