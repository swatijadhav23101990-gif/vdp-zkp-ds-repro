"""Gadgets and the query relation of VDP-ZKP-DS as an explicit R1CS (see r1cs.py).

RECONSTRUCTION NOTICE. The paper's original builder (r1cs.py / vdp_circuit.py) was not part of the files supplied with the
manuscript. This module is a re-implementation written from the paper's description (Sect. 2.4, 2.5, 3.3, Table 9). Gadgets
whose structure is fixed by the paper reproduce its counts exactly (Pedersen opening, hash-output decomposition, range
reduction, Horner evaluation, per-record baseline costs); the in-circuit derivation of the scale b and the final
fixed-point scaling are not specified in enough detail to be matched, so that block (`sampler_clamp_scale`) is this
reconstruction's own design and its count differs from Table 9. `python counts.py` prints both side by side.
Poseidon round constants are placeholders (hash-derived), as in the paper; the constraint structure is that of the x^5 S-box.
"""
import hashlib
from functools import lru_cache
from r1cs import R1CS, LC, P, bits_of, pack, _lc
import sampler as S

F = S.F; ONE = S.ONE; LN2Q = S.LN2Q
# ---------------------------------------------------------------- BabyJubJub (twisted Edwards, a=168700, d=168696)
A_E, D_E = 168700, 168696
L_SUB = 2736030358979909402780800718157159386076813972158567259200215660948447373041     # prime-order subgroup

def e_add(p1, p2):
    x1, y1 = p1; x2, y2 = p2
    t = D_E * x1 * x2 % P * y1 % P * y2 % P
    return ((x1*y2 + y1*x2) * pow(1 + t, -1, P) % P, (y1*y2 - A_E*x1*x2) * pow(1 - t, -1, P) % P)
def e_mul(k, pt):
    r = (0, 1)
    while k:
        if k & 1: r = e_add(r, pt)
        pt = e_add(pt, pt); k >>= 1
    return r
def _sqrt(n):                       # P = 1 mod 4: Tonelli-Shanks
    n %= P
    if n == 0: return 0
    q, s = P - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (P-1)//2, P) != P-1: z += 1
    m, c, t, r = s, pow(z, q, P), pow(n, q, P), pow(n, (q+1)//2, P)
    while t != 1:
        i, tt = 0, t
        while tt != 1: tt = tt*tt % P; i += 1
        b = pow(c, 1 << (m-i-1), P); m, c, t, r = i, b*b % P, t*b*b % P, r*b % P
    return r
def hash_to_point(tag):
    i = 0
    while True:
        y = int.from_bytes(hashlib.sha256(tag + i.to_bytes(4, 'big')).digest(), 'big') % P
        x2 = (1 - y*y) * pow(A_E - D_E*y*y, -1, P) % P
        if pow(x2, (P-1)//2, P) == 1:
            pt = e_mul(8, (_sqrt(x2), y))                   # clear the cofactor
            if pt != (0, 1): return pt
        i += 1
G_PT = hash_to_point(b"VDP-ZKP-DS/g"); H_PT = hash_to_point(b"VDP-ZKP-DS/h")
assert e_mul(L_SUB, G_PT) == (0, 1)

def pedersen(x, r): return e_add(e_mul(x, G_PT), e_mul(r, H_PT))

def edwards_add_gadget(cs, p1, p2):
    (x1, y1), (x2, y2) = p1, p2
    beta = cs.mul(x1, y2); gamma = cs.mul(y1, x2)
    delta = cs.mul(y1 - x1 * A_E, x2 + y2); tau = cs.mul(beta, gamma)
    inv1 = pow(1 + D_E * cs.value(tau), -1, P); inv2 = pow(1 - D_E * cs.value(tau), -1, P)
    x3 = cs.wire((cs.value(beta) + cs.value(gamma)) * inv1)
    y3 = cs.wire((cs.value(delta) + A_E * cs.value(beta) - cs.value(gamma)) * inv2)
    cs.enforce(tau * D_E + 1, x3, beta + gamma)                    # (1 + d tau) x3 = beta + gamma
    cs.enforce(1 - tau * D_E, y3, delta + beta * A_E - gamma)      # (1 - d tau) y3 = delta + a beta - gamma
    return (x3, y3)

@lru_cache(None)
def _table(base, j, n):
    bj = e_mul(1 << j, base)
    out = [(0, 1)]
    for m in range(1, 1 << n): out.append(e_add(out[-1], bj))
    return out

def fixed_base_mul_gadget(cs, bits, base, w=3):
    """scalar given as boolean wires (LSB first); windows of w=3 bits; selection is a multilinear polynomial in the bits
    whose coefficients are the (public) table points, so a full window costs 2^w - w - 1 = 4 products (1 for a 2-bit window)."""
    acc = None
    for j in range(0, len(bits), w):
        win = bits[j:j + w]; n = len(win)
        T = _table(base, j, n)
        # Moebius transform: coefficient of the monomial prod_{i in S} b_i
        mono = {(): LC.const(1)}
        for size in range(1, n + 1):
            for S_ in __import__('itertools').combinations(range(n), size):
                prev = mono[S_[:-1]]; mono[S_] = cs.mul(prev, win[S_[-1]]) if size > 1 else win[S_[0]]
        coord = []
        for c in (0, 1):
            tot = LC()
            for S_, mlc in mono.items():
                coef = 0
                for sub_mask in range(1 << len(S_)):
                    sub = tuple(S_[i] for i in range(len(S_)) if sub_mask >> i & 1)
                    m_idx = sum(1 << s for s in sub)
                    coef += (-1) ** (len(S_) - len(sub)) * T[m_idx][c]
                tot = tot + (mlc * (coef % P) if S_ else LC.const(coef))
            coord.append(tot)
        pt = (coord[0], coord[1])
        acc = pt if acc is None else edwards_add_gadget(cs, acc, pt)
    return acc

# ---------------------------------------------------------------- Poseidon (structure only; placeholder constants)
RF = 8; RP = {2: 56, 3: 57, 4: 56}
POSEIDON_EXTRA = 1      # one explicit output-binding constraint per hash, to match the paper's counts (see counts.py)
from functools import lru_cache
@lru_cache(None)
def _consts(t, n):
    return [int.from_bytes(hashlib.sha256(b"poseidon-placeholder|%d|%d" % (t, i)).digest(), 'big') % P for i in range(n)]
@lru_cache(None)
def _mds_c(t): return [[pow(i + t + j, -1, P) for j in range(t)] for i in range(t)]
def sbox(cs, x):
    x = _lc(x)
    if x.is_const(): return LC.const(pow(x.cval(), 5, P))          # constant folding (capacity lane in round 1)
    x2 = cs.mul(x, x); x4 = cs.mul(x2, x2); return cs.mul(x4, x)

def poseidon(cs, inputs):
    t = len(inputs) + 1; rp = RP[t]; nr = RF + rp
    rc = _consts(t, nr * t); M = _mds_c(t)
    state = [LC.const(0)] + [_lc(v) for v in inputs]
    for r in range(nr):
        state = [state[i] + rc[r * t + i] for i in range(t)]
        full = r < RF // 2 or r >= RF // 2 + rp
        state = [sbox(cs, state[i]) if (full or i == 0) else state[i] for i in range(t)]
        state = [sum((state[j] * M[i][j] for j in range(t)), LC()) for i in range(t)]
    out = state[0]
    if POSEIDON_EXTRA and not out.is_const():
        if not hasattr(cs, "one_wire"):                              # a witness wire pinned to 1 (linear constraint)
            o = cs.wire(1); cs.enforce_equal(o, 1); cs.one_wire = o
        w = cs.wire(cs.value(out)); cs.enforce(out, cs.one_wire, w); out = w
    return out
def poseidon_native(*vals):
    """plain-integer evaluation of the same permutation (used to compute public inputs quickly)."""
    t = len(vals) + 1; rp = RP[t]; nr = RF + rp; rc = _consts(t, nr * t); M = _mds_c(t)
    st = [0] + [v % P for v in vals]
    for r in range(nr):
        st = [(st[i] + rc[r * t + i]) % P for i in range(t)]
        full = r < RF // 2 or r >= RF // 2 + rp
        st = [pow(st[i], 5, P) if (full or i == 0) else st[i] for i in range(t)]
        st = [sum(st[j] * M[i][j] for j in range(t)) % P for i in range(t)]
    return st[0]

# ---------------------------------------------------------------- sampler gadget (bit-exact with sampler.py)
B_BITS = 15      # b = df/eps < 2^15
def to_signed(v): return v - P if v > P // 2 else v

def floor_div_gadget(cs, prod, shift, qbits, signed=False):
    """prod = q * 2^shift + r, 0 <= r < 2^shift, q range-checked; returns q."""
    pv = to_signed(cs.value(prod)); q = pv >> shift; r = pv - (q << shift)
    qw = cs.wire(q); rw = cs.wire(r)
    bits_of(cs, rw, shift); bits_of(cs, qw, qbits, signed_offset=(1 << (qbits - 1)) if signed else 0)
    cs.enforce_equal(prod, qw * (1 << shift) + rw)
    return qw

def sampler_gadget(cs, ubits, k, d, bq_witness=None, eps_q=None, df=None, bq_override=None):
    """ubits: k boolean LCs (LSB first).  eps_q, df: public LCs. Returns (eta LC, eta wire value). """
    cq = [int(v) for v in S.coeffs_q(d)[0]]
    # --- grid value and sign
    cs.section("sampler_grid_sign")
    u = pack(ubits); sign = ubits[k - 1]
    corr = cs.mul(sign, (1 << (k + 1)) - u * 4 - 2)
    a = u * 2 + 1 + corr
    # --- range reduction
    cs.section("sampler_range_reduction")
    abits = bits_of(cs, a, k)
    p = [None] * (k + 1); p[k] = LC()
    p[k - 1] = abits[k - 1]
    for i in range(k - 2, -1, -1):
        p[i] = p[i + 1] + abits[i] - cs.mul(p[i + 1], abits[i])
    e = [p[i] - p[i + 1] for i in range(k)]
    Lc = sum((e[i] * (i + 1) for i in range(k)), LC())
    mq = sum((cs.mul(e[i], a * (1 << (F - 1 - i))) for i in range(k)), LC())
    # --- polynomial in the centred variable w = m' - 3/4 (Horner, Q30 with floor)
    cs.section("sampler_poly")
    w = mq - (3 << (F - 2))
    acc = LC.const(cq[d] % P)
    for j in range(d - 1, -1, -1):
        prod = cs.mul(acc, w)
        q = floor_div_gadget(cs, prod, F, 33, signed=True)
        acc = q + cq[j]
    lnm = acc + (Lc - k) * LN2Q
    # --- sign clamp and scale (reconstruction's own design)
    cs.section("sampler_clamp_scale")
    x = -lnm
    xb = bits_of(cs, x, 36, signed_offset=1 << 35)                 # x in [-2^35, 2^35)
    v = cs.mul(xb[35], x)                                          # max(x, 0)
    # scale b = df/eps: bq * eps_q + r_b = df * 2^(2F), 0 <= r_b < eps_q
    ev, dv = cs.value(eps_q), cs.value(df)
    bq = (dv << (2 * F)) // ev if bq_override is None else bq_override
    rb = (dv << (2 * F)) - bq * ev
    bqw = cs.wire(bq); rbw = cs.wire(rb % P)
    bits_of(cs, bqw, F + B_BITS)
    prodb = cs.mul(bqw, eps_q)
    bits_of(cs, rbw, F + 3); bits_of(cs, eps_q - 1 - rbw, F + 3)   # r_b in [0, eps_q), eps < 8
    cs.enforce_equal(prodb + rbw, df * (1 << (2 * F)))
    bl_v = bq & 0x7fff; bh_v = bq >> 15
    blw = cs.wire(bl_v); bhw = cs.wire(bh_v)
    bits_of(cs, blw, 15); bits_of(cs, bhw, F + B_BITS - 15)
    cs.enforce_equal(bqw, bhw * (1 << 15) + blw)
    p1 = cs.mul(bhw, v); p2 = cs.mul(blw, v)
    q1 = floor_div_gadget(cs, p1, 15, F + B_BITS + 35 - 15 - 15 + 15 + 5)   # bh*v < 2^(30+35); q1 < 2^50 (+slack)
    q2 = floor_div_gadget(cs, p2, F, 20)                                   # bl*v < 2^50 -> q2 < 2^20
    eta_mag = q1 + q2
    z = floor_div_gadget(cs, eta_mag + (1 << (F - 1)), F, 22)               # round half up
    eta = cs.mul(z, sign * 2 - 1)
    return eta, bq

# ---------------------------------------------------------------- the query relation
K_DEFAULT, D_DEFAULT = 24, 7
Y_BITS, R_BITS = 48, 251

def derive_public(priv, k=K_DEFAULT, d=D_DEFAULT):
    """native evaluation of the relation: returns the 8 public inputs and bookkeeping."""
    y, R, s_p, rho, beta, qid, eps, df = (priv[n] for n in ("y", "R", "s_p", "rho", "beta", "qid", "eps", "df"))
    C = pedersen(y, R); c_p = poseidon_native(s_p, rho)
    seed = poseidon_native(s_p, beta, qid); h = poseidon_native(seed)
    u = h & ((1 << k) - 1)
    eps_q = int(round(eps * ONE)); bq = (df << (2 * F)) // eps_q
    import numpy as np
    s = 2 * u + 1 - 2 ** k; a = np.array([2 ** k - abs(s)], dtype=np.int64)
    zm = int(S.zmag_from_a(a, k, d, bq / ONE)[0]); eta = zm if s > 0 else -zm
    return dict(Cx=C[0], Cy=C[1], c_p=c_p, beta=beta, qid=qid, eps_q=eps_q, df=df, y_pub=(y + eta) % P), eta

def build_query_circuit(priv, pub, k=K_DEFAULT, d=D_DEFAULT, tamper=None):
    """Build the circuit with PUBLIC inputs `pub` (fixed) and private witness `priv` (possibly dishonest)."""
    cs = R1CS()
    Cx, Cy, c_p, beta, qid, eps_q, df, y_pub = (cs.public(pub[n]) for n in ("Cx", "Cy", "c_p", "beta", "qid", "eps_q", "df", "y_pub"))
    y, R, s_p, rho = priv["y"], priv["R"], priv["s_p"], priv["rho"]
    # 1. C_agg = Ped(y, R)
    cs.section("pedersen_opening")
    yw, Rw = cs.wire(y), cs.wire(R)
    ybits = bits_of(cs, yw, Y_BITS); Rbits = bits_of(cs, Rw, R_BITS)
    P1 = fixed_base_mul_gadget(cs, ybits, G_PT); P2 = fixed_base_mul_gadget(cs, Rbits, H_PT)
    Cc = edwards_add_gadget(cs, P1, P2)
    cs.enforce_equal(Cc[0], Cx); cs.enforce_equal(Cc[1], Cy)
    # 2. c_p = H(s_p, rho)
    cs.section("poseidon_commitment")
    sp, rh = cs.wire(s_p), cs.wire(rho)
    cs.enforce_equal(poseidon(cs, [sp, rh]), c_p)
    # 3. seed = H(s_p, beta, qid); u = low k bits of H(seed)
    cs.section("poseidon_seed")
    seed = poseidon(cs, [sp, beta, qid])
    cs.section("poseidon_grid_hash")
    h = poseidon(cs, [seed])
    cs.section("hash_decomposition")
    hb = bits_of(cs, h, 254)
    # 4. eta = Sampler_b(u)
    eta, bq = sampler_gadget(cs, hb[:k], k, d, eps_q=eps_q, df=df, bq_override=(tamper or {}).get("bq"))
    eta_idx = max(next(iter(eta.t)), 0) if len(eta.t) == 1 else None
    if tamper and "eta" in tamper:
        cs.val[next(iter(eta.t))] = tamper["eta"] % P
    # 5. y_pub = y + eta   (linear)
    cs.section("output_equation")
    cs.enforce_equal(yw + eta, y_pub)
    cs.eta_value = to_signed(cs.value(eta))
    return cs


# ---------------------------------------------------------------- baselines (per-record cost of the alternatives)
def range_check(cs, x, xmax=100, nbits=7):
    bits_of(cs, x, nbits); bits_of(cs, xmax - _lc(x), nbits)

def pedersen_open_record(cs, x, r, xbits=7):
    xb = bits_of(cs, x, xbits); rb = bits_of(cs, r, R_BITS)
    return edwards_add_gadget(cs, fixed_base_mul_gadget(cs, xb, G_PT), fixed_base_mul_gadget(cs, rb, H_PT))

def baseline_hash_chain(xs):
    cs = R1CS(); h = LC.const(0)
    for x in xs:
        xw = cs.wire(x); range_check(cs, xw); h = poseidon(cs, [h, xw])
    return cs

def baseline_merkle(xs):
    cs = R1CS(); layer = []
    for x in xs:
        xw = cs.wire(x); range_check(cs, xw); layer.append(poseidon(cs, [xw]))
    while len(layer) > 1:
        layer = [poseidon(cs, [layer[i], layer[i + 1]]) for i in range(0, len(layer), 2)]
    return cs

def ingestion_batch(xs, rs):
    cs = R1CS(); acc = None
    for x, r in zip(xs, rs):
        xw, rw = cs.wire(x), cs.wire(r); range_check(cs, xw)
        C = pedersen_open_record(cs, xw, rw)
        acc = C if acc is None else edwards_add_gadget(cs, acc, C)
    return cs
