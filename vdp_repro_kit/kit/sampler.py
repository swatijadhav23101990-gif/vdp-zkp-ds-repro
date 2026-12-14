"""Bit-exact integer emulation of the in-circuit Laplace sampler (Q?.30 fixed point, int64-safe).
Pipeline: odd grid value a in [1,2^k-1]  ->  range reduction a = m'*2^L, m' in [1/2,1)  ->  Horner polynomial P_d in the
centred variable w = m' - 3/4  ->  ln m = P_d(w) + (L-k) ln2  ->  eta = b*|ln m| (two-step floor product)  ->  round half up."""
import numpy as np, math

F = 30
ONE = 1 << F

def remez_centered(d, iters=80):
    f = lambda w: np.log(0.75 + w)
    a, b = -0.25, 0.25
    k = np.arange(d + 2)
    x = 0.5*(a+b) - 0.5*(b-a)*np.cos(np.pi*k/(d+1))
    xs = np.linspace(a, b, 400001)
    for _ in range(iters):
        A = np.vander(x, d+1, increasing=True)
        A = np.hstack([A, ((-1.0)**k)[:, None]])
        sol = np.linalg.solve(A, f(x)); c = sol[:-1]
        err = f(xs) - np.polyval(c[::-1], xs); ae = np.abs(err)
        idx = [0] + [i for i in range(1, len(xs)-1) if ae[i] >= ae[i-1] and ae[i] >= ae[i+1]] + [len(xs)-1]
        pts = []
        for i in idx:
            if not pts: pts.append(i); continue
            if np.sign(err[i]) == np.sign(err[pts[-1]]):
                if ae[i] > ae[pts[-1]]: pts[-1] = i
            else: pts.append(i)
        while len(pts) > d + 2:
            if ae[pts[0]] < ae[pts[-1]]: pts.pop(0)
            else: pts.pop()
        if len(pts) < d + 2: break
        x = xs[pts]
    err = np.abs(f(xs) - np.polyval(c[::-1], xs))
    return c, err.max()

_cache = {}
def coeffs_q(d):
    if d not in _cache:
        c, e = remez_centered(d)
        _cache[d] = (np.array([int(round(v*ONE)) for v in c], dtype=np.int64), e)
    return _cache[d]

LN2Q = int(round(math.log(2)*ONE))

def ln_abs_q(a, k, d):
    """|ln m| in Q30 for m = a/2^k, a odd int64 array (a>=1)."""
    cq, _ = coeffs_q(d)
    L = np.frexp(a.astype(np.float64))[1].astype(np.int64)        # bit length of a
    mq = np.left_shift(a, F - L)                                   # m' in Q30, in [2^29, 2^30)
    w = mq - (3 * ONE // 4)
    acc = np.full(a.shape, cq[d], dtype=np.int64)
    for j in range(d-1, -1, -1):
        acc = ((acc * w) >> F) + cq[j]
    lnm = acc + (L - k) * LN2Q
    return np.maximum(-lnm, 0)

def zmag_from_a(a, k, d, b):
    lq = ln_abs_q(a, k, d)
    bq = int(round(b * ONE)); bh, bl = bq >> 15, bq & 0x7fff
    eta = ((bh * lq) >> 15) + ((bl * lq) >> F)
    return (eta + (ONE >> 1)) >> F

def zmag_control(a, k, b):
    """Same grid and rounding but exact (float64) logarithm: isolates the polynomial/fixed-point effect."""
    m = a.astype(np.float64) / 2.0**k
    return np.floor(-b*np.log(m) + 0.5).astype(np.int64)

def exact_pmf(zmag, k):
    """exact output pmf over integers -Z..Z (index z+Z) from magnitudes of the 2^(k-1) odd a values (each appears with both signs)."""
    Z = int(zmag.max())
    cnt = np.bincount(zmag, minlength=Z+1).astype(np.float64)
    p = np.zeros(2*Z+1)
    p[Z] = 2*cnt[0] / 2.0**k
    p[Z+1:] = cnt[1:] / 2.0**k
    p[:Z] = (cnt[1:] / 2.0**k)[::-1]
    return p, Z

def ideal_pmf(b, Z):
    z = np.arange(0, Z+1)
    pos = np.zeros(Z+1)
    pos[0] = 1 - math.exp(-0.5/b)
    zz = z[1:].astype(np.float64)
    pos[1:] = 0.5*(np.exp(-(zz-0.5)/b) - np.exp(-(zz+0.5)/b))
    p = np.concatenate([pos[1:][::-1], pos])
    return p

def hockey_stick(p, eps):
    """exact delta(eps) of the shift-by-1 pair: sum_z max(0, p(z) - e^eps p(z-1)); p symmetric so both directions equal."""
    q = np.concatenate([[0.0], p[:-1]])          # p(z-1)
    d1 = np.maximum(0.0, p - math.exp(eps)*q).sum()
    q2 = np.concatenate([p[1:], [0.0]])           # p(z+1)
    d2 = np.maximum(0.0, p - math.exp(eps)*q2).sum()
    return max(d1, d2)

def a_grid(k):
    return np.arange(1, 2**k, 2, dtype=np.int64)
