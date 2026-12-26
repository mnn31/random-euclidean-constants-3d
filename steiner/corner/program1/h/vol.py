"""Volumes of unions of three balls, the Steiner length of three points and the two density factors.
Float helpers for mcf.py and pointcmp.py. Not a proof."""
import math
import numpy as np
OM = 4 * math.pi / 3
gx, gw = np.polynomial.legendre.leggauss(64)

def lens3(r1, r2, d):
    """volume of the intersection of two balls"""
    r1, r2, d = np.broadcast_arrays(r1, r2, d); out = np.zeros(d.shape)
    far = d >= r1 + r2; ins = d <= np.abs(r1 - r2); mid = ~far & ~ins
    out[ins] = OM * np.minimum(r1, r2)[ins] ** 3
    a, b, c = r1[mid], r2[mid], d[mid]
    out[mid] = math.pi * (a + b - c) ** 2 * (c * c + 2 * c * (a + b) - 3 * (a - b) ** 2) / (12 * c)
    return out
def lens2(a2, b2, w):
    """area of the intersection of two discs with squared radii a2, b2 (<= 0: empty) at centre distance w"""
    a2 = np.maximum(a2, 0); b2 = np.maximum(b2, 0); a = np.sqrt(a2); b = np.sqrt(b2)
    out = np.zeros(np.broadcast(a, w).shape); a, b, w, a2, b2 = np.broadcast_arrays(a, b, w, a2, b2)
    ins = w <= np.abs(a - b); far = w >= a + b; mid = ~ins & ~far
    out[ins] = math.pi * np.minimum(a2, b2)[ins]
    A, B, W_, A2, B2 = a[mid], b[mid], w[mid], a2[mid], b2[mid]
    c1 = np.clip((W_ * W_ + A2 - B2) / (2 * W_ * A), -1, 1); c2 = np.clip((W_ * W_ + B2 - A2) / (2 * W_ * B), -1, 1)
    k = np.sqrt(np.maximum((-W_ + A + B) * (W_ + A - B) * (W_ - A + B) * (W_ + A + B), 0))
    out[mid] = A2 * np.arccos(c1) + B2 * np.arccos(c2) - 0.5 * k
    return out
def triple(c1, r1, c2, r2, c3, r3):
    """volume of the intersection of three balls (centres n x 3, radii n), by Gauss-Legendre along the axis c1 c2"""
    e = c2 - c1; d12 = np.linalg.norm(e, axis=1); e = e / d12[:, None]
    s3 = ((c3 - c1) * e).sum(1); w3 = np.sqrt(np.maximum(((c3 - c1) ** 2).sum(1) - s3 * s3, 0))
    lo = np.maximum(np.maximum(-r1, d12 - r2), s3 - r3); hi = np.minimum(np.minimum(r1, d12 + r2), s3 + r3)
    ok = hi > lo; out = np.zeros(len(d12))
    if ok.any():
        lo, hi = lo[ok], hi[ok]; s = (lo + hi)[:, None] / 2 + (hi - lo)[:, None] / 2 * gx[None, :]
        a2 = np.minimum(r1[ok, None] ** 2 - s * s, r2[ok, None] ** 2 - (s - d12[ok, None]) ** 2); b2 = r3[ok, None] ** 2 - (s - s3[ok, None]) ** 2
        out[ok] = (lens2(a2, b2, w3[ok, None] * np.ones_like(s)) * gw[None, :]).sum(1) * (hi - lo) / 2
    return out
def union3(c1, r1, c2, r2, c3, r3, bonf=False):
    d12 = np.linalg.norm(c1 - c2, axis=1); d13 = np.linalg.norm(c1 - c3, axis=1); d23 = np.linalg.norm(c2 - c3, axis=1)
    two = OM * (r1 ** 3 + r2 ** 3) - lens3(r1, r2, d12)
    ex = OM * r3 ** 3 - lens3(r1, r3, d13) - lens3(r2, r3, d23)
    if bonf:                                                 # the bound of 6.5 without the triple term
        w = two + np.maximum(ex, 0)
        w = np.maximum(w, OM * (r1 ** 3 + r3 ** 3) - lens3(r1, r3, d13)); w = np.maximum(w, OM * (r2 ** 3 + r3 ** 3) - lens3(r2, r3, d23))
        return w
    return two + ex + triple(c1, r1, c2, r2, c3, r3)
def smt3(p, q, r):
    A2 = ((q - r) ** 2).sum(1); B2 = ((p - r) ** 2).sum(1); C2 = ((p - q) ** 2).sum(1)
    la, lb, lc = np.sqrt(A2), np.sqrt(B2), np.sqrt(C2)
    s16 = np.maximum(2 * (A2 * B2 + B2 * C2 + C2 * A2) - (A2 * A2 + B2 * B2 + C2 * C2), 0)
    simp = np.sqrt(np.maximum((A2 + B2 + C2) / 2 + math.sqrt(3) * np.sqrt(s16) / 2, 0))
    two = np.minimum(np.minimum(la + lb, la + lc), lb + lc)
    wide = (A2 >= B2 + C2 + lb * lc) | (B2 >= A2 + C2 + la * lc) | (C2 >= A2 + B2 + la * lb)
    return np.where(wide, two, simp)
def pw(W): return W ** (-10.0 / 3)
def pwc(W, X): return W ** (-10.0 / 3) - (W + X) ** (-10.0 / 3)

