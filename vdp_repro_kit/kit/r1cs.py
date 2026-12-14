"""Minimal R1CS builder with witness generation (BN254 scalar field).

Every gadget allocates wires *and* their values, so a built system is always accompanied by a witness; `check()` verifies
every constraint  <A,w> * <B,w> = <C,w>.  A constraint is counted as "linear" when A or B is a constant linear
combination, otherwise as "non-linear" (these are the counts reported as constraints in the paper).
This is a counting/testing tool, not a prover: no Groth16 setup or proof is produced.
"""
P = 21888242871839275222246405745257275088548364400416034343698204186575808495617   # BN254 scalar field

class LC:
    """linear combination  const + sum coef_i * wire_i  (wire 0 is the constant one)."""
    __slots__ = ("t",)
    def __init__(self, t=None): self.t = {k: v % P for k, v in (t or {}).items() if v % P}
    @staticmethod
    def const(c): return LC({0: c})
    def is_const(self): return all(k == 0 for k in self.t)
    def cval(self): return self.t.get(0, 0)
    def __add__(self, o):
        o = _lc(o); t = dict(self.t)
        for k, v in o.t.items(): t[k] = (t.get(k, 0) + v) % P
        return LC(t)
    __radd__ = __add__
    def __neg__(self): return LC({k: -v for k, v in self.t.items()})
    def __sub__(self, o): return self + (-_lc(o))
    def __rsub__(self, o): return _lc(o) - self
    def __mul__(self, c):                      # multiplication by a python constant only
        assert isinstance(c, int); return LC({k: v * c for k, v in self.t.items()})
    __rmul__ = __mul__

def _lc(x): return x if isinstance(x, LC) else LC.const(x)

class R1CS:
    def __init__(self):
        self.val = [1]                  # wire values; wire 0 = 1
        self.n_pub = 0
        self.cons = []                  # (A, B, C, tag)
        self.tag = "main"
        self.counts = {}                # tag -> [nonlinear, linear]
    # ---- wires ----
    def wire(self, value):
        self.val.append(value % P); return LC({len(self.val) - 1: 1})
    def public(self, value):
        assert len(self.val) - 1 == self.n_pub, "declare all public inputs first"
        self.n_pub += 1; return self.wire(value)
    def value(self, x):
        x = _lc(x); return sum(c * self.val[k] for k, c in x.t.items()) % P
    # ---- constraints ----
    def enforce(self, a, b, c):
        a, b, c = _lc(a), _lc(b), _lc(c)
        self.cons.append((a, b, c, self.tag))
        c_ = self.counts.setdefault(self.tag, [0, 0])
        c_[1 if (a.is_const() or b.is_const()) else 0] += 1
    def enforce_equal(self, a, b): self.enforce(_lc(a) - _lc(b), 1, 0)
    def mul(self, a, b):
        a, b = _lc(a), _lc(b)
        if a.is_const() or b.is_const():            # constant folding: no constraint
            return a * b.cval() if b.is_const() else b * a.cval()
        out = self.wire(self.value(a) * self.value(b)); self.enforce(a, b, out); return out
    # ---- bookkeeping ----
    def section(self, tag): self.tag = tag
    def nonlinear(self, tags=None): return sum(v[0] for k, v in self.counts.items() if tags is None or k in tags)
    def linear(self): return sum(v[1] for v in self.counts.values())
    def check(self, val=None):
        w = self.val if val is None else val
        bad = []
        for i, (a, b, c, tag) in enumerate(self.cons):
            ev = lambda x: sum(co * w[k] for k, co in x.t.items()) % P
            if ev(a) * ev(b) % P != ev(c): bad.append((i, tag))
        return bad

# ---------------- generic gadgets ----------------
def bits_of(cs, x, n, signed_offset=0):
    """decompose (x + signed_offset) into n boolean wires; returns list of LC bits (LSB first). n boolean + 1 linear."""
    v = (cs.value(x) + signed_offset) % P
    v &= (1 << n) - 1          # a dishonest value that does not fit simply leaves the sum constraint unsatisfied
    bs = []
    for i in range(n):
        b = cs.wire((v >> i) & 1); cs.enforce(b, b - 1, 0); bs.append(b)
    s = LC()
    for i, b in enumerate(bs): s = s + b * (1 << i)
    cs.enforce_equal(s, _lc(x) + signed_offset)
    return bs

def pack(bs):
    s = LC()
    for i, b in enumerate(bs): s = s + b * (1 << i)
    return s
